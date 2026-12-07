#!/usr/bin/env python3
"""Fetch pinned RdRp-scan datasets, build data/manifest.json, and generate reproducible test cohorts."""
import argparse
import hashlib
import json
import os
import random
import ssl
import urllib.parse
import urllib.request
from collections import Counter

RDRP_SCAN_COMMIT = "06b514d79c77d34b240bfab74f04ed42d89808f8"
REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW_DIR = os.path.join(REPO_ROOT, "data", "raw")
COHORT_DIR = os.path.join(REPO_ROOT, "data", "cohorts")
MANIFEST_PATH = os.path.join(REPO_ROOT, "data", "manifest.json")

PINNED_FILES = [
    # Curated order/family/dark-matter 0.4-clustered ClustalO profiles
    "Profile_db_and_alignments/ALL_NCBI_Palmdb_RdRp.Birnaviridae.0.4.fasta.CLUSTALO",
    "Profile_db_and_alignments/ALL_NCBI_Palmdb_RdRp.Permutotetraviridae.0.4.fasta.CLUSTALO",
    "Profile_db_and_alignments/ALL_NCBI_Palmdb_RdRp.Insthoviricetes.0.4.fasta.CLUSTALO",
    "Profile_db_and_alignments/ALL_NCBI_Palmdb_RdRp.Amarillovirales.0.4.fasta.CLUSTALO",
    "Profile_db_and_alignments/ALL_NCBI_Palmdb_RdRp.Nidovirales_Cter_GDD.0.4.fasta.CLUSTALO",
    "Profile_db_and_alignments/ALL_NCBI_Palmdb_RdRp.Reovirales.0.4.fasta.CLUSTALO",
    "Profile_db_and_alignments/ALL_FINAL_RdRp_cores_0.3.clstr_134.Palmdb.0.4.fasta.CLUSTALO",
    "Profile_db_and_alignments/ALL_FINAL_RdRp_cores_0.3.clstr_197.Palmdb.0.4.fasta.CLUSTALO",
    "Profile_db_and_alignments/ALL_FINAL_RdRp_cores_0.3.clstr_295.Palmdb.0.4.fasta.CLUSTALO",
    "Profile_db_and_alignments/ALL_FINAL_RdRp_cores_0.3.clstr_297.Palmdb.0.4.fasta.CLUSTALO",
    "Profile_db_and_alignments/ALL_FINAL_RdRp_cores_0.3.clstr_378.Palmdb.0.4.fasta.CLUSTALO",
    # Whole-phylum ClustalO alignments spanning all 3 RNA genome classes (dsRNA, -ssRNA, +ssRNA)
    "Phylogenies/Duplornaviricota.CLUSTALO_0.4.fasta",
    "Phylogenies/Negarnaviricota.CLUSTALO_0.4.fasta",
    "Phylogenies/Kitrinoviricota.CLUSTALO_0.4.fasta",
    # Curated catalytic Motif A/B/C reference databases
    "Motif_db/Amarillovirales.RdRp_motifs.fasta",
    "Motif_db/Birnaviridae.RdRp_motifs.fasta",
    "Motif_db/Ellioviricetes.RdRp_motifs.fasta",
    "Motif_db/Ghabrivirales.RdRp_motifs.fasta",
    "Motif_db/Hepelivirales.RdRp_motifs.fasta",
    "Motif_db/Insthoviricetes.RdRp_motifs.fasta",
    "Motif_db/Martellivirales.RdRp_motifs.fasta",
    "Motif_db/Mindivirales.RdRp_motifs.fasta",
    "Motif_db/Monjiviricetes.RdRp_motifs.fasta",
    "Motif_db/Nidovirales.RdRp_motifs.fasta",
    "Motif_db/Reovirales.RdRp_motifs.fasta",
    "Motif_db/Tolivirales.RdRp_motifs.fasta",
    "Motif_db/Tymovirales.RdRp_motifs.fasta",
]


def read_fa(path: str):
    recs, h, ch = [], None, []
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if h is not None:
                    recs.append((h, "".join(ch)))
                h, ch = line[1:].strip(), []
            else:
                ch.append(line)
    if h is not None:
        recs.append((h, "".join(ch)))
    return recs


def write_fa(path: str, recs):
    with open(path, "w", encoding="utf-8") as f:
        for h, s in recs:
            f.write(f">{h}\n{s}\n")


def fetch_missing():
    os.makedirs(RAW_DIR, exist_ok=True)
    ctx = ssl.create_default_context(cafile=os.environ.get("SSL_CERT_FILE"))
    for rel in PINNED_FILES:
        dst = os.path.join(RAW_DIR, os.path.basename(rel))
        if os.path.exists(dst) and os.path.getsize(dst) > 0:
            continue
        url = (
            f"https://raw.githubusercontent.com/JustineCharon/RdRp-scan/"
            f"{RDRP_SCAN_COMMIT}/{urllib.parse.quote(rel)}"
        )
        print(f"Downloading {rel} ...", flush=True)
        with urllib.request.urlopen(url, context=ctx) as resp:
            data = resp.read()
        with open(dst, "wb") as f:
            f.write(data)


def audit_and_build_cohorts():
    os.makedirs(COHORT_DIR, exist_ok=True)
    manifest = {
        "source_repo": "https://github.com/JustineCharon/RdRp-scan",
        "pinned_commit": RDRP_SCAN_COMMIT,
        "files": [],
    }
    print(f"{'File':56s} {'N':>4s} {'Uniq':>4s} {'Dup':>3s} {'X%':>5s} {'TrimMed':>7s}")
    for rel in PINNED_FILES:
        bn = os.path.basename(rel)
        path = os.path.join(RAW_DIR, bn)
        raw_bytes = open(path, "rb").read()
        sha = hashlib.sha256(raw_bytes).hexdigest()
        recs = read_fa(path)
        ids = [h.split()[0] for h, _ in recs]
        uniq_ids = len(set(ids))
        n_dup = len(ids) - uniq_ids
        ungapped = [s.replace("-", "").replace(".", "").upper() for _, s in recs]
        tot_aa = sum(len(s) for s in ungapped)
        tot_x = sum(s.count("X") for s in ungapped)
        n_term_x = sum(1 for s in ungapped if s.startswith("X") or s.endswith("X"))
        trimmed = [s.strip("X") for s in ungapped]
        trim_lens = sorted(len(s) for s in trimmed if s)
        med_trim = trim_lens[len(trim_lens) // 2] if trim_lens else 0
        raw_lens = sorted(len(s) for s in ungapped if s)
        med_raw = raw_lens[len(raw_lens) // 2] if raw_lens else 0
        x_pct = 100.0 * tot_x / max(1, tot_aa)
        entry = {
            "source_path": rel,
            "filename": bn,
            "bytes": len(raw_bytes),
            "sha256": sha,
            "num_records": len(recs),
            "num_unique_ids": uniq_ids,
            "num_duplicate_ids": n_dup,
            "msa_cols": len(recs[0][1]) if recs else 0,
            "raw_ungapped_len_median": med_raw,
            "trimmed_len_min": min(trim_lens) if trim_lens else 0,
            "trimmed_len_median": med_trim,
            "trimmed_len_max": max(trim_lens) if trim_lens else 0,
            "seqs_with_terminal_x": n_term_x,
            "x_fraction_pct": round(x_pct, 2),
        }
        manifest["files"].append(entry)
        if not rel.startswith("Motif_db/"):
            print(f"{bn:56s} {len(recs):4d} {uniq_ids:4d} {n_dup:3d} {x_pct:4.1f}% {med_trim:5d}aa")

    with open(MANIFEST_PATH, "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2)

    # Deduplicated reference MSAs (retaining original terminal X so `--trim-terminal-x --eval-ref` tests natively!)
    cohort_files = {
        "birnaviridae": "ALL_NCBI_Palmdb_RdRp.Birnaviridae.0.4.fasta.CLUSTALO",
        "permutotetraviridae": "ALL_NCBI_Palmdb_RdRp.Permutotetraviridae.0.4.fasta.CLUSTALO",
        "insthoviricetes": "ALL_NCBI_Palmdb_RdRp.Insthoviricetes.0.4.fasta.CLUSTALO",
        "amarillovirales": "ALL_NCBI_Palmdb_RdRp.Amarillovirales.0.4.fasta.CLUSTALO",
        "nidovirales": "ALL_NCBI_Palmdb_RdRp.Nidovirales_Cter_GDD.0.4.fasta.CLUSTALO",
        "reovirales": "ALL_NCBI_Palmdb_RdRp.Reovirales.0.4.fasta.CLUSTALO",
        "dark_clstr134": "ALL_FINAL_RdRp_cores_0.3.clstr_134.Palmdb.0.4.fasta.CLUSTALO",
        "dark_clstr197": "ALL_FINAL_RdRp_cores_0.3.clstr_197.Palmdb.0.4.fasta.CLUSTALO",
        "dark_clstr295": "ALL_FINAL_RdRp_cores_0.3.clstr_295.Palmdb.0.4.fasta.CLUSTALO",
        "dark_clstr297": "ALL_FINAL_RdRp_cores_0.3.clstr_297.Palmdb.0.4.fasta.CLUSTALO",
        "dark_clstr378": "ALL_FINAL_RdRp_cores_0.3.clstr_378.Palmdb.0.4.fasta.CLUSTALO",
        "duplornaviricota": "Duplornaviricota.CLUSTALO_0.4.fasta",
        "negarnaviricota": "Negarnaviricota.CLUSTALO_0.4.fasta",
        "kitrinoviricota": "Kitrinoviricota.CLUSTALO_0.4.fasta",
    }

    dedup_ungapped = {}
    for name, fn in cohort_files.items():
        recs = read_fa(os.path.join(RAW_DIR, fn))
        seen = set()
        dedup_msa = []
        ungap_clean = []
        for h, s in recs:
            sid = h.split()[0]
            if sid in seen:
                continue
            seen.add(sid)
            su = s.upper()
            u = su.replace("-", "").replace(".", "").strip("X")
            if not u:
                continue
            dedup_msa.append((sid, su))
            ungap_clean.append((sid, u))
        write_fa(os.path.join(COHORT_DIR, f"{name}.dedup_msa.fasta"), dedup_msa)
        dedup_ungapped[name] = ungap_clean

    # 1. Mixed 5-group blind pool (133 unique sequences, clean X-trimmed)
    mixed = []
    for g in ("birnaviridae", "permutotetraviridae", "insthoviricetes", "amarillovirales", "nidovirales"):
        for sid, u in dedup_ungapped[g]:
            mixed.append((f"{g}|{sid}", u))
    write_fa(os.path.join(COHORT_DIR, "mixed_5groups_blind.fasta"), mixed)

    # 2. Dark-matter 5-cluster blind pool (277 unique sequences, clean X-trimmed)
    dark_pool = []
    for g in ("dark_clstr134", "dark_clstr197", "dark_clstr295", "dark_clstr297", "dark_clstr378"):
        short = g.replace("dark_", "")
        for sid, u in dedup_ungapped[g]:
            dark_pool.append((f"{short}|{sid}", u))
    write_fa(os.path.join(COHORT_DIR, "dark_5clusters_blind.fasta"), dark_pool)

    # 3. Decoy specificity calibration pool (42 real RdRps + 15 reversed + 15 shuffled composition-matched decoys)
    rng = random.Random(20261207)
    decoy_pool = []
    real_for_decoy = []
    for g in ("birnaviridae", "permutotetraviridae", "insthoviricetes"):
        for sid, u in dedup_ungapped[g]:
            decoy_pool.append((f"{g}|{sid}", u))
            real_for_decoy.append((g, sid, u))
    # Pick 15 diverse sequences across the 3 groups for reversed and shuffled controls
    chosen = rng.sample(real_for_decoy, 15)
    for idx, (g, sid, u) in enumerate(chosen):
        decoy_pool.append((f"DECOY_REV|{g}_{idx:02d}", u[::-1]))
        chars = list(u)
        rng.shuffle(chars)
        decoy_pool.append((f"DECOY_SHUF|{g}_{idx:02d}", "".join(chars)))
    write_fa(os.path.join(COHORT_DIR, "decoy_calibration_pool.fasta"), decoy_pool)
    print(
        f"\nBuilt cohorts: mixed_5groups_blind ({len(mixed)} seqs), "
        f"dark_5clusters_blind ({len(dark_pool)} seqs), "
        f"decoy_calibration_pool ({len(decoy_pool)} seqs)."
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest-only", action="store_true", help="Skip downloading if raw files exist")
    args = ap.parse_args()
    if not args.manifest_only:
        fetch_missing()
    audit_and_build_cohorts()
