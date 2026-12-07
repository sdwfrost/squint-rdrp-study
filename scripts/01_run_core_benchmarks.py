#!/usr/bin/env python3
"""Run SQUINT core benchmarks: raw vs --trim-terminal-x, 3 whole Riboviria phyla, blind pools & decoy calibration."""
import csv
import json
import os
import shutil
import subprocess
import time
from collections import Counter

from common import (
    ARCHIVES_DIR,
    COHORT_DIR,
    TABLES_DIR,
    WORK_DIR,
    find_squint_bin,
    parse_eval_ref_line,
)

SQUINT = find_squint_bin()
THREADS = os.environ.get("SQUINT_THREADS", "8")
os.makedirs(WORK_DIR, exist_ok=True)
os.makedirs(TABLES_DIR, exist_ok=True)
os.makedirs(ARCHIVES_DIR, exist_ok=True)


def run_squint(name: str, fasta_path: str, trim_x: bool = True, eval_ref: bool = False):
    hnex = os.path.join(WORK_DIR, f"{name}.hnex")
    jout = os.path.join(WORK_DIR, f"{name}.ledger.json")
    cmd = [SQUINT, fasta_path, "--mode", "protein", "-T", THREADS, "--hnex", hnex, "-j", jout]
    if trim_x:
        cmd.append("--trim-terminal-x")
    if eval_ref:
        cmd.append("--eval-ref")
    t0 = time.perf_counter()
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    dt = time.perf_counter() - t0
    with open(os.path.join(WORK_DIR, f"{name}.stderr.log"), "w") as f:
        f.write(res.stderr)
    ledger = json.load(open(jout))
    ref_metrics = parse_eval_ref_line(res.stderr)
    trim_info = {"trimmed_seqs": 0, "trimmed_x": 0}
    for line in res.stderr.splitlines():
        if "[Trim Terminal X]" in line:
            toks = line.split()
            for idx, tok in enumerate(toks):
                if tok == "Stripped" and idx + 1 < len(toks):
                    trim_info["trimmed_x"] = int(toks[idx + 1])
                if tok == "across" and idx + 1 < len(toks):
                    trim_info["trimmed_seqs"] = int(toks[idx + 1].split("/")[0])
    return dt, ledger, ref_metrics, trim_info, hnex, jout


def summarize_ledger(name: str, variant: str, dt: float, ledger: dict, ref_metrics, trim_info):
    comps = ledger["components"]
    tot_cols = sum(c["num_columns"] for c in comps)
    tot_gf = sum(c["num_global_fine_cols"] for c in comps)
    tot_cl = sum(c["num_clade_local_cols"] for c in comps)
    tot_pr = sum(c["num_lineage_private_cols"] for c in comps)
    tot_hb = sum(len(c["horizon_bubbles"]) for c in comps)
    mean_p = (
        sum(c["mean_core_posterior"] * len(c["sequence_ids"]) for c in comps)
        / max(1, ledger["num_sequences"])
    )
    l0 = ledger["raw_null_cohort_nats"]
    lprov = ledger["provenance_cohort_nats"]
    gain = ledger["net_cohort_gain_nats"]
    return {
        "cohort": name,
        "variant": variant,
        "num_sequences": ledger["num_sequences"],
        "runtime_s": round(dt, 3),
        "trimmed_seqs": trim_info["trimmed_seqs"],
        "trimmed_x_chars": trim_info["trimmed_x"],
        "num_components": ledger["num_homology_components"],
        "total_cols": tot_cols,
        "global_fine_cols": tot_gf,
        "clade_local_cols": tot_cl,
        "private_cols": tot_pr,
        "horizon_bubbles": tot_hb,
        "mean_core_posterior": round(mean_p, 4),
        "raw_null_nats": round(l0, 1),
        "provenance_nats": round(lprov, 1),
        "net_gain_nats": round(gain, 1),
        "compression_pct": round(100.0 * gain / max(1e-9, l0), 2),
        "pair_precision": round(ref_metrics["pair_precision"], 4) if ref_metrics else None,
        "pair_recall": round(ref_metrics["pair_recall"], 4) if ref_metrics else None,
        "pair_f1": round(ref_metrics["pair_f1"], 4) if ref_metrics else None,
        "exact_col_tc": round(ref_metrics["exact_col_tc"], 4) if ref_metrics else None,
    }


def taxon_label(cohort: str, sid: str) -> str:
    if cohort in ("mixed_5groups_blind", "dark_5clusters_blind", "decoy_calibration_pool"):
        return sid.split("|", 1)[0]
    # Phylum headers: Phylum_OrderOrClass_...
    parts = sid.split("_")
    return parts[1] if len(parts) > 1 else sid


def main():
    ablation_rows = []
    curated = [
        "birnaviridae",
        "permutotetraviridae",
        "insthoviricetes",
        "dark_clstr295",
        "amarillovirales",
        "nidovirales",
        "reovirales",
    ]

    print("=== 1. CURATED COHORTS: RAW vs --trim-terminal-x ABLATION ===", flush=True)
    for name in curated:
        fa = os.path.join(COHORT_DIR, f"{name}.dedup_msa.fasta")
        for variant, trim_x in [("raw_padded", False), ("trim_terminal_x", True)]:
            tag = f"{name}_{variant}"
            dt, ledger, ref_m, tinfo, hnex, _ = run_squint(tag, fa, trim_x=trim_x, eval_ref=True)
            row = summarize_ledger(name, variant, dt, ledger, ref_m, tinfo)
            ablation_rows.append(row)
            f1_s = f"{row['pair_f1']:.4f}" if row["pair_f1"] is not None else "n/a(multi)"
            pr_s = f"{row['pair_precision']:.4f}" if row["pair_precision"] is not None else "n/a"
            print(
                f"  {name:20s} [{variant:15s}] {dt:5.2f}s | comps={row['num_components']} | "
                f"cols={row['total_cols']:5d} GF={row['global_fine_cols']:4d} | Prec={pr_s} F1={f1_s}",
                flush=True,
            )
            if variant == "trim_terminal_x":
                # Keep canonical symlink/copy for downstream scripts
                shutil.copy2(hnex, os.path.join(WORK_DIR, f"{name}.hnex"))
                shutil.copy2(
                    os.path.join(WORK_DIR, f"{tag}.ledger.json"),
                    os.path.join(WORK_DIR, f"{name}.ledger.json"),
                )

    # Also run raw_padded vs trim_terminal_x on Duplornaviricota for whole-phylum X-padding ablation
    print("\n=== 2. THREE WHOLE RIBOVIRIA PHYLA (dsRNA, -ssRNA, +ssRNA) ===", flush=True)
    phyla_summary = []
    phyla_comp_rows = []
    for phylum, genome_class in [
        ("duplornaviricota", "dsRNA"),
        ("negarnaviricota", "-ssRNA"),
        ("kitrinoviricota", "+ssRNA"),
    ]:
        fa = os.path.join(COHORT_DIR, f"{phylum}.dedup_msa.fasta")
        dt, ledger, ref_m, tinfo, hnex, _ = run_squint(phylum, fa, trim_x=True, eval_ref=False)
        row = summarize_ledger(phylum, "trim_terminal_x", dt, ledger, ref_m, tinfo)
        row["genome_class"] = genome_class
        tot, pure = 0, 0
        for c in ledger["components"]:
            ids = c["sequence_ids"]
            cnt = Counter(taxon_label(phylum, s) for s in ids)
            maj_lbl, maj_n = cnt.most_common(1)[0]
            tot += len(ids)
            pure += maj_n
            gf = c["num_global_fine_cols"]
            cl = c["num_clade_local_cols"]
            phyla_comp_rows.append({
                "cohort": phylum,
                "comp_id": c["component_id"],
                "num_seqs": len(ids),
                "global_fine_cols": gf,
                "clade_local_cols": cl,
                "private_cols": c["num_lineage_private_cols"],
                "cl_gf_ratio": round(cl / max(1, gf), 2) if gf > 0 else 0.0,
                "mean_core_posterior": round(c["mean_core_posterior"], 4),
                "horizon_bubbles": len(c["horizon_bubbles"]),
                "majority_taxon": maj_lbl,
                "majority_count": maj_n,
                "purity_pct": round(100.0 * maj_n / len(ids), 1),
                "composition_json": json.dumps(dict(cnt)),
            })
        row["purity_pct"] = round(100.0 * pure / max(1, tot), 2)
        phyla_summary.append(row)
        print(
            f"  {phylum:18s} ({genome_class:6s}, N={row['num_sequences']:3d}) {dt:6.2f}s | "
            f"comps={row['num_components']:2d} | purity={row['purity_pct']:5.1f}% | "
            f"saved={row['compression_pct']:4.1f}% | HB={row['horizon_bubbles']}",
            flush=True,
        )

    print("\n=== 3. BLIND POOLS & DECOY SPECIFICITY CALIBRATION ===", flush=True)
    pool_summary = []
    for pool in ("mixed_5groups_blind", "dark_5clusters_blind", "decoy_calibration_pool"):
        fa = os.path.join(COHORT_DIR, f"{pool}.fasta")
        dt, ledger, ref_m, tinfo, hnex, _ = run_squint(pool, fa, trim_x=True, eval_ref=False)
        row = summarize_ledger(pool, "trim_terminal_x", dt, ledger, ref_m, tinfo)
        tot, pure = 0, 0
        decoy_false_merges = 0
        decoy_total = 0
        for c in ledger["components"]:
            ids = c["sequence_ids"]
            cnt = Counter(taxon_label(pool, s) for s in ids)
            maj_lbl, maj_n = cnt.most_common(1)[0]
            tot += len(ids)
            pure += maj_n
            if pool == "decoy_calibration_pool":
                for s in ids:
                    if s.startswith("DECOY_"):
                        decoy_total += 1
                        if len(ids) > 1:
                            decoy_false_merges += 1
            gf = c["num_global_fine_cols"]
            cl = c["num_clade_local_cols"]
            phyla_comp_rows.append({
                "cohort": pool,
                "comp_id": c["component_id"],
                "num_seqs": len(ids),
                "global_fine_cols": gf,
                "clade_local_cols": cl,
                "private_cols": c["num_lineage_private_cols"],
                "cl_gf_ratio": round(cl / max(1, gf), 2) if gf > 0 else 0.0,
                "mean_core_posterior": round(c["mean_core_posterior"], 4),
                "horizon_bubbles": len(c["horizon_bubbles"]),
                "majority_taxon": maj_lbl,
                "majority_count": maj_n,
                "purity_pct": round(100.0 * maj_n / len(ids), 1),
                "composition_json": json.dumps(dict(cnt)),
            })
        row["purity_pct"] = round(100.0 * pure / max(1, tot), 2)
        if pool == "decoy_calibration_pool":
            row["decoy_total"] = decoy_total
            row["decoy_false_merges"] = decoy_false_merges
            row["decoy_specificity_pct"] = round(100.0 * (decoy_total - decoy_false_merges) / max(1, decoy_total), 2)
        pool_summary.append(row)
        extra = (
            f" | decoy_specificity={row['decoy_specificity_pct']:.1f}% ({decoy_total - decoy_false_merges}/{decoy_total} isolated)"
            if pool == "decoy_calibration_pool"
            else ""
        )
        print(
            f"  {pool:24s} (N={row['num_sequences']:3d}) {dt:5.2f}s | comps={row['num_components']:2d} | "
            f"purity={row['purity_pct']:5.1f}%{extra}",
            flush=True,
        )

    # Save CSVs & JSON
    def write_csv(path, rows):
        if not rows:
            return
        keys = list(rows[0].keys())
        for r in rows[1:]:
            for k in r:
                if k not in keys:
                    keys.append(k)
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            w.writerows(rows)

    write_csv(os.path.join(TABLES_DIR, "01_trimx_ablation.csv"), ablation_rows)
    write_csv(os.path.join(TABLES_DIR, "01_phyla_and_pools_summary.csv"), phyla_summary + pool_summary)
    write_csv(os.path.join(TABLES_DIR, "01_component_breakdown.csv"), phyla_comp_rows)

    with open(os.path.join(TABLES_DIR, "01_core_benchmarks.json"), "w") as f:
        json.dump(
            {
                "ablation": ablation_rows,
                "phyla": phyla_summary,
                "pools": pool_summary,
                "components": phyla_comp_rows,
            },
            f,
            indent=2,
        )

    # Copy compact representative .hnex archives into results/archives/
    for rep in ("birnaviridae", "permutotetraviridae", "insthoviricetes", "duplornaviricota", "mixed_5groups_blind"):
        shutil.copy2(os.path.join(WORK_DIR, f"{rep}.hnex"), os.path.join(ARCHIVES_DIR, f"{rep}.hnex"))
    print("\nSaved core benchmark tables and representative .hnex archives.", flush=True)


if __name__ == "__main__":
    main()
