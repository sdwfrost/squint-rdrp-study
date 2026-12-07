#!/usr/bin/env python3
"""Demonstrate hierarchical storage (.hnex / .hdb SQLite), compression ratios, round-trip integrity, and indexed subsetting."""
import csv
import json
import os
import shutil
import subprocess
import time

from common import (
    ARCHIVES_DIR,
    TABLES_DIR,
    WORK_DIR,
    find_squint_bin,
    parse_hnex_trees,
    read_fa,
)

SQUINT = find_squint_bin()
os.makedirs(TABLES_DIR, exist_ok=True)
os.makedirs(ARCHIVES_DIR, exist_ok=True)


def run_cmd(cmd):
    t0 = time.perf_counter()
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    return time.perf_counter() - t0, res.stdout, res.stderr


def main():
    cohorts = [
        "birnaviridae",
        "permutotetraviridae",
        "insthoviricetes",
        "dark_clstr295",
        "amarillovirales",
        "nidovirales",
        "reovirales",
        "mixed_5groups_blind",
        "duplornaviricota",
        "negarnaviricota",
        "dark_5clusters_blind",
        "kitrinoviricota",
    ]
    rows = []
    print("=== HIERARCHICAL ARCHIVE STORAGE (.hnex / .hdb) vs FLAT SPARSE FASTA ===", flush=True)
    for name in cohorts:
        hnex = os.path.join(WORK_DIR, f"{name}.hnex")
        if not os.path.exists(hnex):
            continue
        hdb = os.path.join(WORK_DIR, f"{name}.hdb")
        flat_fa = os.path.join(WORK_DIR, f"{name}.flat.fa")
        if os.path.exists(hdb):
            os.remove(hdb)
        dt_hdb, _, _ = run_cmd([SQUINT, "convert", hnex, "-o", hdb])
        dt_fa, _, _ = run_cmd([SQUINT, "convert", hnex, "-o", flat_fa])
        _, insp_hnex, _ = run_cmd([SQUINT, "inspect", hnex])
        _, insp_hdb, _ = run_cmd([SQUINT, "inspect", hdb])

        sz_hnex = os.path.getsize(hnex)
        sz_hdb = os.path.getsize(hdb)
        sz_fa = os.path.getsize(flat_fa)
        ledger = json.load(open(os.path.join(WORK_DIR, f"{name}.ledger.json")))
        n_seqs = ledger["num_sequences"]
        tot_cols = sum(c["num_columns"] for c in ledger["components"])
        # Verify lossless inspect parity between .hnex and .hdb (ignoring path header line)
        roundtrip_ok = (insp_hnex.splitlines()[1:] == insp_hdb.splitlines()[1:])

        row = {
            "cohort": name,
            "num_sequences": n_seqs,
            "total_cols": tot_cols,
            "flat_fasta_bytes": sz_fa,
            "hnex_bytes": sz_hnex,
            "hdb_bytes": sz_hdb,
            "hnex_vs_fasta_ratio": round(sz_fa / max(1, sz_hnex), 2),
            "hdb_vs_fasta_ratio": round(sz_fa / max(1, sz_hdb), 2),
            "convert_to_hdb_ms": round(dt_hdb * 1000.0, 1),
            "roundtrip_inspect_exact": roundtrip_ok,
        }
        rows.append(row)
        print(
            f"  {name:22s} N={n_seqs:3d} cols={tot_cols:6d} | "
            f"FASTA={sz_fa/1024:7.1f}KB  .hnex={sz_hnex/1024:6.1f}KB ({row['hnex_vs_fasta_ratio']:5.1f}x)  "
            f".hdb={sz_hdb/1024:6.1f}KB ({row['hdb_vs_fasta_ratio']:5.1f}x) | exact={roundtrip_ok}",
            flush=True,
        )

    # Copy compact .hdb examples to results/archives/
    for rep in ("birnaviridae", "insthoviricetes"):
        src = os.path.join(WORK_DIR, f"{rep}.hdb")
        if os.path.exists(src):
            shutil.copy2(src, os.path.join(ARCHIVES_DIR, f"{rep}.hdb"))

    # Demonstrate indexed subsetting operations on .hdb archives
    subset_demos = []
    # 1. Global-core scale projection on insthoviricetes.hdb
    inst_hdb = os.path.join(WORK_DIR, "insthoviricetes.hdb")
    out_gc = os.path.join(WORK_DIR, "insthoviricetes.global_core.fa")
    dt_gc, _, _ = run_cmd([SQUINT, "subset", inst_hdb, "--scale", "global-core", "-o", out_gc])
    gc_recs = read_fa(out_gc)
    subset_demos.append({
        "demo": "insthoviricetes_global_core",
        "command": "squint subset insthoviricetes.hdb --scale global-core -o out.fa",
        "query_ms": round(dt_gc * 1000.0, 2),
        "num_seqs_returned": len(gc_recs),
        "cols_returned": len(gc_recs[0][1]) if gc_recs else 0,
    })

    # 2. Clade subsetting directly from mixed_5groups_blind.hdb (extracting the 41-seq Amarillovirales clade from Comp #3)
    mix_hnex = os.path.join(WORK_DIR, "mixed_5groups_blind.hnex")
    mix_hdb = os.path.join(WORK_DIR, "mixed_5groups_blind.hdb")
    trees = parse_hnex_trees(mix_hnex)
    if 3 in trees:
        root_id, nodes, _ = trees[3]
        r_child_label = nodes[nodes[root_id]["right"]]["label"]
        out_cl = os.path.join(WORK_DIR, "mixed_comp3_clade.fa")
        dt_cl, _, _ = run_cmd([
            SQUINT, "subset", mix_hdb, "--component", "3", "--clade", r_child_label, "-o", out_cl
        ])
        cl_recs = read_fa(out_cl)
        subset_demos.append({
            "demo": "mixed_5groups_comp3_clade",
            "command": f"squint subset mixed_5groups_blind.hdb --component 3 --clade {r_child_label} -o out.fa",
            "query_ms": round(dt_cl * 1000.0, 2),
            "num_seqs_returned": len(cl_recs),
            "cols_returned": len(cl_recs[0][1]) if cl_recs else 0,
        })

    # 3. Spatial region query around Motif C (catalytic ADN/GDD) on birnaviridae.hdb
    birna_hdb = os.path.join(WORK_DIR, "birnaviridae.hdb")
    birna_recs = read_fa(os.path.join(WORK_DIR, "birnaviridae.flat.fa"))
    if birna_recs:
        ref_seq_name = birna_recs[0][0].split()[0]
        out_reg = os.path.join(WORK_DIR, "birnaviridae_region_250_350.fa")
        dt_reg, _, _ = run_cmd([
            SQUINT, "subset", birna_hdb, "--region", f"{ref_seq_name}:250-350", "-o", out_reg
        ])
        reg_recs = read_fa(out_reg)
        subset_demos.append({
            "demo": "birnaviridae_spatial_region",
            "command": f"squint subset birnaviridae.hdb --region {ref_seq_name}:250-350 -o out.fa",
            "query_ms": round(dt_reg * 1000.0, 2),
            "num_seqs_returned": len(reg_recs),
            "cols_returned": len(reg_recs[0][1]) if reg_recs else 0,
        })

    print("\n=== INDEXED .hdb SUBSETTING DEMOS ===", flush=True)
    for d in subset_demos:
        print(f"  {d['demo']:30s}: {d['query_ms']:6.1f} ms -> {d['num_seqs_returned']} seqs x {d['cols_returned']} cols", flush=True)

    with open(os.path.join(TABLES_DIR, "02_storage_compression.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    with open(os.path.join(TABLES_DIR, "02_storage_and_subset.json"), "w") as f:
        json.dump({"compression": rows, "subset_demos": subset_demos}, f, indent=2)


if __name__ == "__main__":
    main()
