#!/usr/bin/env python3
"""Demonstrate hierarchical storage (.hnex / .hdb SQLite), true content-level lossless
round-trip verification, compression ratios (in exact MiB and MB), CLI flag checks,
and indexed subsetting with repeated timing and clade-composition verification."""
import csv
import hashlib
import json
import os
import shutil
import statistics
import subprocess
import time
from collections import Counter

from common import (
    ARCHIVES_DIR,
    COHORT_DIR,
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


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def canonical_fasta_digest(path: str) -> str:
    """Order- and wrap-independent SHA-256 over (id, uppercase_seq) records."""
    recs = sorted((h.strip(), s.strip().upper()) for h, s in read_fa(path))
    h = hashlib.sha256()
    for sid, seq in recs:
        h.update(sid.encode("utf-8"))
        h.update(b"\t")
        h.update(seq.encode("utf-8"))
        h.update(b"\n")
    return h.hexdigest()


def timed_median_ms(cmd, repeats: int = 3):
    times = []
    out = ""
    for _ in range(repeats):
        dt, stdout, _ = run_cmd(cmd)
        times.append(dt * 1000.0)
        out = stdout
    return round(statistics.median(times), 2), [round(t, 2) for t in times], out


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
        from_hdb_fa = os.path.join(WORK_DIR, f"{name}.from_hdb.fa")
        if os.path.exists(hdb):
            os.remove(hdb)

        dt_hdb, _, _ = run_cmd([SQUINT, "convert", hnex, "-o", hdb])
        dt_fa, _, _ = run_cmd([SQUINT, "convert", hnex, "-o", flat_fa])
        _, _, _ = run_cmd([SQUINT, "convert", hdb, "-o", from_hdb_fa])
        _, insp_hnex, _ = run_cmd([SQUINT, "inspect", hnex])
        _, insp_hdb, _ = run_cmd([SQUINT, "inspect", hdb])

        sz_hnex = os.path.getsize(hnex)
        sz_hdb = os.path.getsize(hdb)
        sz_fa = os.path.getsize(flat_fa)
        ledger = json.load(open(os.path.join(WORK_DIR, f"{name}.ledger.json")))
        n_seqs = ledger["num_sequences"]
        tot_cols = sum(c["num_columns"] for c in ledger["components"])

        # True content-level lossless check + inspect parity
        inspect_ok = (insp_hnex.splitlines()[1:] == insp_hdb.splitlines()[1:])
        raw_sha_ok = (sha256_file(flat_fa) == sha256_file(from_hdb_fa))
        canon_sha_ok = (canonical_fasta_digest(flat_fa) == canonical_fasta_digest(from_hdb_fa))
        roundtrip_ok = inspect_ok and canon_sha_ok

        row = {
            "cohort": name,
            "num_sequences": n_seqs,
            "total_cols": tot_cols,
            "flat_fasta_bytes": sz_fa,
            "flat_fasta_MiB": round(sz_fa / (1024 * 1024), 4),
            "flat_fasta_MB": round(sz_fa / 1e6, 4),
            "hnex_bytes": sz_hnex,
            "hnex_KiB": round(sz_hnex / 1024.0, 1),
            "hdb_bytes": sz_hdb,
            "hdb_KiB": round(sz_hdb / 1024.0, 1),
            "hnex_vs_fasta_ratio": round(sz_fa / max(1, sz_hnex), 2),
            "hdb_vs_fasta_ratio": round(sz_fa / max(1, sz_hdb), 2),
            "convert_to_hdb_ms": round(dt_hdb * 1000.0, 1),
            "inspect_parity": inspect_ok,
            "fasta_raw_sha256_equal": raw_sha_ok,
            "fasta_canonical_sha256_equal": canon_sha_ok,
            "roundtrip_lossless": roundtrip_ok,
        }
        rows.append(row)
        print(
            f"  {name:22s} N={n_seqs:3d} cols={tot_cols:6d} | "
            f"FASTA={sz_fa/1048576:6.2f} MiB ({sz_fa/1e6:6.2f} MB)  "
            f".hnex={sz_hnex/1024:6.1f} KiB ({row['hnex_vs_fasta_ratio']:5.1f}x)  "
            f".hdb={sz_hdb/1024:6.1f} KiB ({row['hdb_vs_fasta_ratio']:5.1f}x) | "
            f"lossless={roundtrip_ok} (raw_sha={raw_sha_ok})",
            flush=True,
        )

    # Copy compact .hdb examples to results/archives/
    for rep in ("birnaviridae", "insthoviricetes"):
        src = os.path.join(WORK_DIR, f"{rep}.hdb")
        if os.path.exists(src):
            shutil.copy2(src, os.path.join(ARCHIVES_DIR, f"{rep}.hdb"))

    # Direct CLI capability verification (direct --hdb output + direct .hdb input to islands & ancestors)
    cli_checks = {}
    birna_in = os.path.join(WORK_DIR, "birnaviridae.raw_for_hdb.fa")
    with open(birna_in, "w") as bf:
        for h, s in read_fa(os.path.join(COHORT_DIR, "birnaviridae.sanitized_msa.fasta")):
            bf.write(f">{h.split()[0]}\n{s.replace('-', '').replace('.', '').upper()}\n")
    direct_hdb = os.path.join(WORK_DIR, "birnaviridae.direct_cli.hdb")
    if os.path.exists(direct_hdb):
        os.remove(direct_hdb)
    _, _, _ = run_cmd([SQUINT, birna_in, "--mode", "protein", "--trim-terminal-x", "-T", "4", "--hdb", direct_hdb])
    cli_checks["direct_hdb_output_ok"] = os.path.exists(direct_hdb) and os.path.getsize(direct_hdb) > 0

    isl_from_hdb = os.path.join(WORK_DIR, "birnaviridae.islands_from_hdb.tsv")
    _, _, _ = run_cmd([SQUINT, "islands", direct_hdb, "--scale", "global-core", "--drop-private", "-o", isl_from_hdb])
    cli_checks["islands_reads_hdb_ok"] = os.path.exists(isl_from_hdb) and os.path.getsize(isl_from_hdb) > 0

    anc_from_hdb = os.path.join(WORK_DIR, "birnaviridae.anc_from_hdb.fa")
    _, _, _ = run_cmd([SQUINT, "ancestors", direct_hdb, "--no-opt-bl", "-o", anc_from_hdb, "-T", "4"])
    cli_checks["ancestors_reads_hdb_ok"] = os.path.exists(anc_from_hdb) and len(read_fa(anc_from_hdb)) > 0
    print(f"\n=== DIRECT .hdb CLI CHECKS ===\n  {cli_checks}", flush=True)

    # Indexed subsetting operations on .hdb archives (3 repeated runs, median latency)
    subset_demos = []
    # 1. Global-core scale projection on insthoviricetes.hdb
    inst_hdb = os.path.join(WORK_DIR, "insthoviricetes.hdb")
    out_gc = os.path.join(WORK_DIR, "insthoviricetes.global_core.fa")
    cmd_gc = [SQUINT, "subset", inst_hdb, "--scale", "global-core", "-o", out_gc]
    med_gc, runs_gc, _ = timed_median_ms(cmd_gc, repeats=3)
    gc_recs = read_fa(out_gc)
    subset_demos.append({
        "demo": "insthoviricetes_global_core",
        "command": "squint subset insthoviricetes.hdb --scale global-core -o out.fa",
        "query_ms": med_gc,
        "runs_ms": runs_gc,
        "num_seqs_returned": len(gc_recs),
        "cols_returned": len(gc_recs[0][1]) if gc_recs else 0,
        "clade_composition": {"insthoviricetes": len(gc_recs)},
    })

    # 2. Clade subsetting directly from mixed_5groups_blind.hdb
    # Dynamically identify the merged component containing amarillovirales + nidovirales
    mix_hnex = os.path.join(WORK_DIR, "mixed_5groups_blind.hnex")
    mix_hdb = os.path.join(WORK_DIR, "mixed_5groups_blind.hdb")
    mix_ledger = json.load(open(os.path.join(WORK_DIR, "mixed_5groups_blind.ledger.json")))
    trees = parse_hnex_trees(mix_hnex)
    merged_cid = None
    for comp in mix_ledger["components"]:
        groups = Counter(s.split("|", 1)[0] for s in comp["sequence_ids"])
        if len(groups) > 1:
            merged_cid = comp["component_id"]
            break
    if merged_cid is not None and merged_cid in trees:
        root_id, nodes, _ = trees[merged_cid]
        # Inspect BOTH root children and choose the predominantly Amarillovirales child
        best_child = None
        for side_key in ("left", "right"):
            ch_label = nodes[nodes[root_id][side_key]]["label"]
            out_tmp = os.path.join(WORK_DIR, f"mixed_comp{merged_cid}_{side_key}.fa")
            cmd_cl = [SQUINT, "subset", mix_hdb, "--component", str(merged_cid), "--clade", ch_label, "-o", out_tmp]
            med_cl, runs_cl, _ = timed_median_ms(cmd_cl, repeats=3)
            cl_recs = read_fa(out_tmp)
            comp_counts = dict(Counter(h.split()[0].split("|", 1)[0] for h, _ in cl_recs))
            cand = {
                "demo": f"mixed_5groups_comp{merged_cid}_{side_key}_clade",
                "command": f"squint subset mixed_5groups_blind.hdb --component {merged_cid} --clade {ch_label} -o out.fa",
                "component_id": merged_cid,
                "clade_label": ch_label,
                "query_ms": med_cl,
                "runs_ms": runs_cl,
                "num_seqs_returned": len(cl_recs),
                "cols_returned": len(cl_recs[0][1]) if cl_recs else 0,
                "clade_composition": comp_counts,
            }
            if best_child is None or comp_counts.get("amarillovirales", 0) > best_child["clade_composition"].get("amarillovirales", 0):
                best_child = cand
            subset_demos.append(cand)

    # 3. Spatial region query around Motif C on birnaviridae.hdb
    birna_hdb = os.path.join(WORK_DIR, "birnaviridae.hdb")
    birna_recs = read_fa(os.path.join(WORK_DIR, "birnaviridae.flat.fa"))
    if birna_recs:
        ref_seq_name = birna_recs[0][0].split()[0]
        out_reg = os.path.join(WORK_DIR, "birnaviridae_region_250_350.fa")
        cmd_reg = [SQUINT, "subset", birna_hdb, "--region", f"{ref_seq_name}:250-350", "-o", out_reg]
        med_reg, runs_reg, _ = timed_median_ms(cmd_reg, repeats=3)
        reg_recs = read_fa(out_reg)
        subset_demos.append({
            "demo": "birnaviridae_spatial_region",
            "command": f"squint subset birnaviridae.hdb --region {ref_seq_name}:250-350 -o out.fa",
            "query_ms": med_reg,
            "runs_ms": runs_reg,
            "num_seqs_returned": len(reg_recs),
            "cols_returned": len(reg_recs[0][1]) if reg_recs else 0,
            "clade_composition": {"birnaviridae": len(reg_recs)},
        })

    print("\n=== INDEXED .hdb SUBSETTING DEMOS (median of 3 runs) ===", flush=True)
    for d in subset_demos:
        print(
            f"  {d['demo']:36s}: {d['query_ms']:6.1f} ms -> {d['num_seqs_returned']} seqs x {d['cols_returned']} cols | {d['clade_composition']}",
            flush=True,
        )

    with open(os.path.join(TABLES_DIR, "02_storage_compression.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    with open(os.path.join(TABLES_DIR, "02_storage_and_subset.json"), "w") as f:
        json.dump(
            {"compression": rows, "cli_checks": cli_checks, "subset_demos": subset_demos},
            f,
            indent=2,
        )


if __name__ == "__main__":
    main()
