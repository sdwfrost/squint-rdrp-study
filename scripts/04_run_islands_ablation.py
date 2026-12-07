#!/usr/bin/env python3
"""Run systematic `squint islands` ablation: default vs `--drop-private` across gap thresholds + Motif A/B/C recovery."""
import csv
import glob
import json
import os
import shutil
import subprocess
from collections import Counter, defaultdict

from common import (
    COHORT_DIR,
    ISLANDS_DIR,
    TABLES_DIR,
    WORK_DIR,
    find_squint_bin,
    load_motif_db,
    match_seq_to_motif_acc,
    read_fa,
)

SQUINT = find_squint_bin()
os.makedirs(TABLES_DIR, exist_ok=True)
os.makedirs(ISLANDS_DIR, exist_ok=True)

MOTIF_MAP = {
    "birnaviridae": ["Birnaviridae.RdRp_motifs.fasta"],
    "insthoviricetes": ["Insthoviricetes.RdRp_motifs.fasta"],
    "amarillovirales": ["Amarillovirales.RdRp_motifs.fasta"],
    "nidovirales": ["Nidovirales.RdRp_motifs.fasta"],
    "reovirales": ["Reovirales.RdRp_motifs.fasta"],
    "duplornaviricota": ["Ghabrivirales.RdRp_motifs.fasta", "Mindivirales.RdRp_motifs.fasta", "Reovirales.RdRp_motifs.fasta"],
    "negarnaviricota": ["Ellioviricetes.RdRp_motifs.fasta", "Monjiviricetes.RdRp_motifs.fasta", "Insthoviricetes.RdRp_motifs.fasta"],
    "kitrinoviricota": [
        "Amarillovirales.RdRp_motifs.fasta",
        "Hepelivirales.RdRp_motifs.fasta",
        "Martellivirales.RdRp_motifs.fasta",
        "Tolivirales.RdRp_motifs.fasta",
        "Tymovirales.RdRp_motifs.fasta",
    ],
}


def eval_islands(name: str, hnex: str, scale: str, drop_priv: bool, max_gap: int, motifs: dict, in_by_sid: dict, seq_to_macc: dict):
    tag = f"{name}_{scale}_{'dp' if drop_priv else 'def'}_g{max_gap}"
    tsv_p = os.path.join(WORK_DIR, f"isl_{tag}.tsv")
    dir_p = os.path.join(WORK_DIR, f"isl_dir_{tag}")
    if os.path.exists(dir_p):
        shutil.rmtree(dir_p)
    cmd = [
        SQUINT, "islands", hnex,
        "--scale", scale,
        "--max-gap-cols", str(max_gap),
        "--min-cols", "10",
        "--min-taxa", "3",
        "-o", tsv_p,
        "--out-dir", dir_p,
    ]
    if drop_priv:
        cmd.append("--drop-private")
    subprocess.run(cmd, capture_output=True, text=True, check=True)

    rows = [l.split("\t") for l in open(tsv_p).read().splitlines() if l.strip()]
    body = rows[1:]
    n_isl = len(body)
    lens = [int(r[6]) for r in body]
    aln_lens = [int(r[7]) for r in body]
    pcores = [float(r[9]) for r in body]

    isl_seqs = defaultdict(list)
    total_chars, total_gaps = 0, 0
    for fp in sorted(glob.glob(os.path.join(dir_p, "island_*.fa"))):
        for h, s in read_fa(fp):
            sid = h.split()[0].split("/")[0]
            su = s.upper()
            total_chars += len(su)
            total_gaps += su.count("-")
            isl_seqs[sid].append(su.replace("-", ""))

    in_hits, isl_hits = Counter(), Counter()
    for sid, macc in seq_to_macc.items():
        raw_s = in_by_sid[sid]
        concat = "|".join(isl_seqs.get(sid, []))
        for mt in ("Amotif", "Bmotif", "Cmotif"):
            ms = motifs[macc].get(mt, "")
            if len(ms) >= 3 and ms in raw_s:
                in_hits[mt] += 1
                if ms in concat:
                    isl_hits[mt] += 1

    rec = {
        "cohort": name,
        "scale": scale,
        "drop_private": drop_priv,
        "max_gap_cols": max_gap,
        "num_islands": n_isl,
        "max_island_aa": max(lens) if lens else 0,
        "total_island_aa": sum(lens),
        "total_alignable_aa": sum(aln_lens),
        "mean_p_core": round(sum(pcores) / max(1, len(pcores)), 4) if pcores else 0.0,
        "gap_pct": round(100.0 * total_gaps / max(1, total_chars), 2),
        "motif_A_hits": isl_hits["Amotif"],
        "motif_A_total": in_hits["Amotif"],
        "motif_A_pct": round(100.0 * isl_hits["Amotif"] / max(1, in_hits["Amotif"]), 1),
        "motif_B_hits": isl_hits["Bmotif"],
        "motif_B_total": in_hits["Bmotif"],
        "motif_B_pct": round(100.0 * isl_hits["Bmotif"] / max(1, in_hits["Bmotif"]), 1),
        "motif_C_hits": isl_hits["Cmotif"],
        "motif_C_total": in_hits["Cmotif"],
        "motif_C_pct": round(100.0 * isl_hits["Cmotif"] / max(1, in_hits["Cmotif"]), 1),
    }
    return rec, tsv_p, dir_p


def main():
    ablation_rows = []
    gap_grid = [0, 2, 5, 10, 15, 25]
    print("=== SQUINT ISLANDS ABLATION: DEFAULT vs --drop-private ===", flush=True)
    for name, mfiles in MOTIF_MAP.items():
        hnex = os.path.join(WORK_DIR, f"{name}.hnex")
        if not os.path.exists(hnex):
            continue
        motifs = load_motif_db(mfiles)
        in_fa = os.path.join(COHORT_DIR, f"{name}.dedup_msa.fasta")
        in_by_sid = {h.split()[0]: s.replace("-", "").replace(".", "").upper().strip("X") for h, s in read_fa(in_fa)}
        seq_to_macc = {}
        for sid in in_by_sid:
            macc = match_seq_to_motif_acc(sid, motifs)
            if macc:
                seq_to_macc[sid] = macc
        print(f"\n  [{name}] matched_motif_seqs={len(seq_to_macc)} / {len(in_by_sid)}", flush=True)
        for drop_priv in (False, True):
            for g in gap_grid:
                rec, tsv_p, dir_p = eval_islands(name, hnex, "global-core", drop_priv, g, motifs, in_by_sid, seq_to_macc)
                ablation_rows.append(rec)
                if g in (2, 15):
                    lbl = "drop-priv" if drop_priv else "default  "
                    print(
                        f"    {lbl} g={g:2d}: {rec['num_islands']:3d} isl max={rec['max_island_aa']:3d}aa tot={rec['total_island_aa']:4d}aa "
                        f"gap={rec['gap_pct']:4.1f}% | A={rec['motif_A_pct']:4.0f}% B={rec['motif_B_pct']:4.0f}% C={rec['motif_C_pct']:4.0f}%",
                        flush=True,
                    )
                # Export showcase islands for selected cohorts into results/islands/
                if drop_priv and g == 15 and name in ("birnaviridae", "insthoviricetes", "amarillovirales"):
                    dst_tsv = os.path.join(ISLANDS_DIR, f"{name}.global_core.drop_private.g15.tsv")
                    shutil.copy2(tsv_p, dst_tsv)
                    # Also export BED manifest
                    dst_bed = os.path.join(ISLANDS_DIR, f"{name}.global_core.drop_private.g15.bed")
                    subprocess.run(
                        [SQUINT, "islands", hnex, "--scale", "global-core", "--drop-private", "--max-gap-cols", "15", "--min-cols", "10", "--min-taxa", "3", "--format", "bed", "-o", dst_bed],
                        capture_output=True, text=True, check=True,
                    )
                    # Copy top 3 longest island FASTAs
                    rows = [l.split("\t") for l in open(tsv_p).read().splitlines() if l.strip()][1:]
                    top3 = sorted(rows, key=lambda r: int(r[6]), reverse=True)[:3]
                    sub_dir = os.path.join(ISLANDS_DIR, name)
                    os.makedirs(sub_dir, exist_ok=True)
                    for r in top3:
                        iid = int(r[0])
                        matches = glob.glob(os.path.join(dir_p, f"island_{iid:03d}_*.fa"))
                        for mp in matches:
                            shutil.copy2(mp, os.path.join(sub_dir, os.path.basename(mp)))

    with open(os.path.join(TABLES_DIR, "04_islands_ablation.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(ablation_rows[0].keys()))
        w.writeheader()
        w.writerows(ablation_rows)
    with open(os.path.join(TABLES_DIR, "04_islands_ablation.json"), "w") as f:
        json.dump(ablation_rows, f, indent=2)
    print("\nSaved islands ablation tables and showcase island FASTA/TSV/BED files.", flush=True)


if __name__ == "__main__":
    main()
