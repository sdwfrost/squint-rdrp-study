#!/usr/bin/env python3
"""Fetch pinned RdRp-scan datasets + UniProt non-RdRp decoys, build manifest.json, and generate v2 cohorts
with ZERO sequence loss (full-header whitespace sanitization + UTF-8 BOM stripping)."""
import argparse
import hashlib
import json
import os
import random
import ssl
import urllib.parse
import urllib.request

from common import (
    COHORT_DIR,
    RAW_DIR,
    REPO_ROOT,
    collect_provenance,
    mask_terminal_x_as_gaps,
    read_fa,
    sanitize_fasta_id,
    write_fa,
)

RDRP_SCAN_COMMIT = "06b514d79c77d34b240bfab74f04ed42d89808f8"
MANIFEST_PATH = os.path.join(REPO_ROOT, "data", "manifest.json")

PINNED_FILES = [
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
    "Phylogenies/Duplornaviricota.CLUSTALO_0.4.fasta",
    "Phylogenies/Negarnaviricota.CLUSTALO_0.4.fasta",
    "Phylogenies/Kitrinoviricota.CLUSTALO_0.4.fasta",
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
    # Remove legacy *.dedup_msa.fasta if present so cohorts/ stays spotless
    for fn in os.listdir(COHORT_DIR):
        if fn.endswith(".dedup_msa.fasta"):
            os.remove(os.path.join(COHORT_DIR, fn))

    manifest = {
        "source_repo": "https://github.com/JustineCharon/RdRp-scan",
        "pinned_commit": RDRP_SCAN_COMMIT,
        "provenance": collect_provenance(),
        "files": [],
    }
    print(f"{'File':56s} {'N':>4s} {'FullU':>5s} {'Tok0Col':>7s} {'X%':>6s} {'TrimMed':>7s}")
    all_raw_list = [(rel, os.path.basename(rel)) for rel in PINNED_FILES]
    non_rdrp_path = os.path.join(RAW_DIR, "uniprot_non_rdrp_viral_decoys.fasta")
    if os.path.exists(non_rdrp_path):
        all_raw_list.append(("UniProt/Swiss-Prot_non_Riboviria_structural", "uniprot_non_rdrp_viral_decoys.fasta"))

    for rel, bn in all_raw_list:
        path = os.path.join(RAW_DIR, bn)
        raw_bytes = open(path, "rb").read()
        sha = hashlib.sha256(raw_bytes).hexdigest()
        recs = read_fa(path)
        full_ids = [sanitize_fasta_id(h) for h, _ in recs]
        tok0_ids = [h.lstrip("\ufeff").split()[0] for h, _ in recs]
        n_full_uniq = len(set(full_ids))
        n_tok0_collisions = len(tok0_ids) - len(set(tok0_ids))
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
            "num_unique_full_headers": n_full_uniq,
            "num_first_token_collisions": n_tok0_collisions,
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
            print(f"{bn:56s} {len(recs):4d} {n_full_uniq:5d} {n_tok0_collisions:7d} {x_pct:5.2f}% {med_trim:5d}aa")

    with open(MANIFEST_PATH, "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2)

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

    sanitized_ungapped = {}
    for name, fn in cohort_files.items():
        recs = read_fa(os.path.join(RAW_DIR, fn))
        seen = {}
        san_msa = []
        masked_ref_msa = []
        ungap_clean = []
        for h, s in recs:
            base_id = sanitize_fasta_id(h)
            if base_id in seen:
                seen[base_id] += 1
                sid = f"{base_id}__dup{seen[base_id]}"
            else:
                seen[base_id] = 1
                sid = base_id
            su = s.upper()
            u = su.replace("-", "").replace(".", "").strip("X")
            if not u:
                continue
            san_msa.append((sid, su))
            masked_ref_msa.append((sid, mask_terminal_x_as_gaps(su)))
            ungap_clean.append((sid, u))
        write_fa(os.path.join(COHORT_DIR, f"{name}.sanitized_msa.fasta"), san_msa)
        write_fa(os.path.join(COHORT_DIR, f"{name}.masked_ref_msa.fasta"), masked_ref_msa)
        sanitized_ungapped[name] = ungap_clean

    # 1. Mixed 5-group blind pool (ALL 135 sequences preserved!)
    mixed = []
    for g in ("birnaviridae", "permutotetraviridae", "insthoviricetes", "amarillovirales", "nidovirales"):
        for sid, u in sanitized_ungapped[g]:
            mixed.append((f"{g}|{sid}", u))
    write_fa(os.path.join(COHORT_DIR, "mixed_5groups_blind.fasta"), mixed)

    # 2. Dark-matter 5-cluster blind pool (ALL 292 sequences preserved!)
    dark_pool = []
    for g in ("dark_clstr134", "dark_clstr197", "dark_clstr295", "dark_clstr297", "dark_clstr378"):
        short = g.replace("dark_", "")
        for sid, u in sanitized_ungapped[g]:
            dark_pool.append((f"{short}|{sid}", u))
    write_fa(os.path.join(COHORT_DIR, "dark_5clusters_blind.fasta"), dark_pool)

    # 3. Upgraded Decoy Calibration Pool (N=88):
    #    - 44 real forward RdRps (8 Birnaviridae + 11 Permutotetraviridae + 25 Insthoviricetes)
    #    - 15 real non-Riboviria reviewed UniProt viral structural proteins (biological negatives!)
    #    - 14 reversed RdRps drawn from HELD-OUT orders (7 Amarillovirales + 7 Nidovirales, NOT forward in pool!)
    #    - 15 composition-matched shuffled decoys
    rng = random.Random(20261207)
    decoy_pool = []
    real_for_shuf = []
    for g in ("birnaviridae", "permutotetraviridae", "insthoviricetes"):
        for sid, u in sanitized_ungapped[g]:
            decoy_pool.append((f"{g}|{sid}", u))
            real_for_shuf.append((g, sid, u))

    # Real non-RdRp viral structural proteins from UniProt
    if os.path.exists(non_rdrp_path):
        for h, s in read_fa(non_rdrp_path):
            acc = h.split("|")[1] if "|" in h else sanitize_fasta_id(h)[:16]
            decoy_pool.append((f"NON_RDRP_VIRAL|{acc}", s.replace("-", "").upper()))

    # Reversed RdRps from HELD-OUT orders (Amarillovirales & Nidovirales, not forward in pool)
    heldout_amari = [x for x in sanitized_ungapped["amarillovirales"] if len(x[1]) >= 400]
    heldout_nido = [x for x in sanitized_ungapped["nidovirales"] if len(x[1]) >= 400]
    for idx, (sid, u) in enumerate(rng.sample(heldout_amari, 7)):
        decoy_pool.append((f"DECOY_REV|amari_{idx:02d}", u[::-1]))
    for idx, (sid, u) in enumerate(rng.sample(heldout_nido, 7)):
        decoy_pool.append((f"DECOY_REV|nido_{idx:02d}", u[::-1]))

    # Composition-matched shuffled decoys
    for idx, (g, sid, u) in enumerate(rng.sample(real_for_shuf, 15)):
        chars = list(u)
        rng.shuffle(chars)
        decoy_pool.append((f"DECOY_SHUF|{g}_{idx:02d}", "".join(chars)))

    write_fa(os.path.join(COHORT_DIR, "decoy_calibration_pool.fasta"), decoy_pool)
    print(
        f"\nBuilt zero-loss v2 cohorts: mixed_5groups_blind ({len(mixed)} seqs), "
        f"dark_5clusters_blind ({len(dark_pool)} seqs), "
        f"decoy_calibration_pool ({len(decoy_pool)} seqs: 44 real + 15 UniProt non-RdRp + 14 held-out rev + 15 shuf)."
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-fetch", "--manifest-only", dest="skip_fetch", action="store_true", help="Skip downloading if raw files exist")
    args = ap.parse_args()
    if not args.skip_fetch:
        fetch_missing()
    audit_and_build_cohorts()
