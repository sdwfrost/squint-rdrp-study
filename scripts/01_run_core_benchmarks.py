#!/usr/bin/env python3
"""v2 Core Benchmarks:
  1. Controlled common-reference ablation (SQUINT raw vs --trim-terminal-x vs MAFFT --auto vs MAFFT L-INS-i)
  2. All 3 complete Orthornavirae phyla (856 seqs, zero dropped) with ARI/NMI/V-measure/Completeness/Purity
  3. Blind multi-group pools & upgraded 88-sequence decoy calibration (with UniProt non-RdRp viral proteins)
"""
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
    clustering_metrics,
    collect_provenance,
    eval_msa_against_masked_ref,
    find_mafft_bin,
    find_squint_bin,
    read_fa,
    write_fa,
)

SQUINT = find_squint_bin()
MAFFT = find_mafft_bin()
THREADS = os.environ.get("SQUINT_THREADS", "8")
os.makedirs(WORK_DIR, exist_ok=True)
os.makedirs(TABLES_DIR, exist_ok=True)
os.makedirs(ARCHIVES_DIR, exist_ok=True)

NEGARNA_SUBPHYLUM = {
    "Ellioviricetes": "Polyploviricotina",
    "Insthoviricetes": "Polyploviricotina",
    "Monjiviricetes": "Haploviricotina",
    "Milneviricetes": "Haploviricotina",
    "Chunqiuviricetes": "Haploviricotina",
    "Yunchangviricetes": "Haploviricotina",
}


def run_squint(name: str, fasta_path: str, trim_x: bool = True):
    hnex = os.path.join(WORK_DIR, f"{name}.hnex")
    jout = os.path.join(WORK_DIR, f"{name}.ledger.json")
    cmd = [SQUINT, fasta_path, "--mode", "protein", "-T", THREADS, "--hnex", hnex, "-j", jout]
    if trim_x:
        cmd.append("--trim-terminal-x")
    t0 = time.perf_counter()
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    dt = time.perf_counter() - t0
    with open(os.path.join(WORK_DIR, f"{name}.stderr.log"), "w") as f:
        f.write(res.stderr)
    ledger = json.load(open(jout))
    trim_info = {"trimmed_seqs": 0, "trimmed_x": 0}
    for line in res.stderr.splitlines():
        if "[Trim Terminal X]" in line:
            toks = line.split()
            for idx, tok in enumerate(toks):
                if tok == "Stripped" and idx + 1 < len(toks):
                    trim_info["trimmed_x"] = int(toks[idx + 1])
                if tok == "across" and idx + 1 < len(toks):
                    trim_info["trimmed_seqs"] = int(toks[idx + 1].split("/")[0])
    return dt, ledger, trim_info, hnex, jout


def run_mafft(name: str, unaligned_fa: str, mode: str = "auto"):
    out_fa = os.path.join(WORK_DIR, f"{name}.mafft_{mode}.fa")
    if mode == "linsi":
        cmd = [MAFFT, "--localpair", "--maxiterate", "1000", "--thread", THREADS, "--quiet", unaligned_fa]
    else:
        cmd = [MAFFT, "--auto", "--thread", THREADS, "--quiet", unaligned_fa]
    t0 = time.perf_counter()
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    dt = time.perf_counter() - t0
    with open(out_fa, "w", encoding="utf-8") as f:
        f.write(res.stdout)
    recs = read_fa(out_fa)
    aln_dict = {h.split()[0]: s.upper() for h, s in recs}
    n_cols = len(recs[0][1]) if recs else 0
    return dt, aln_dict, n_cols, out_fa


def ledger_to_single_msa(ledger: dict):
    """Return dict[sid] -> aligned_seq if single component; else None."""
    if len(ledger["components"]) != 1:
        return None
    return {pair[0]: pair[1].upper() for pair in ledger["components"][0]["aligned_fasta"]}


def taxon_label(cohort: str, sid: str) -> str:
    if cohort in ("mixed_5groups_blind", "dark_5clusters_blind", "decoy_calibration_pool"):
        return sid.split("|", 1)[0]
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

    print("=== 1. CONTROLLED COMMON-REFERENCE BENCHMARK: SQUINT (RAW & TRIM-X) vs MAFFT (--auto & L-INS-i) ===", flush=True)
    for name in curated:
        san_fa = os.path.join(COHORT_DIR, f"{name}.sanitized_msa.fasta")
        ref_fa = os.path.join(COHORT_DIR, f"{name}.masked_ref_msa.fasta")
        ref_recs = read_fa(ref_fa)
        ref_dict = {h: s.upper() for h, s in ref_recs}
        # Prepare clean unaligned input for MAFFT (exact same terminal-X-trimmed residues as SQUINT --trim-terminal-x!)
        unaligned_fa = os.path.join(WORK_DIR, f"{name}.trimmed_unaligned.fa")
        write_fa(unaligned_fa, [(h, s.replace("-", "").replace(".", "")) for h, s in ref_recs])

        # (a) SQUINT raw_padded vs trim_terminal_x (both scored against IDENTICAL ref_dict!)
        for variant, trim_x in [("squint_raw_padded", False), ("squint_trim_x", True)]:
            tag = f"{name}_{variant}"
            dt, ledger, tinfo, hnex, jout = run_squint(tag, san_fa, trim_x=trim_x)
            pred_msa = ledger_to_single_msa(ledger)
            ev = eval_msa_against_masked_ref(ref_dict, pred_msa, strip_pred_terminal_x=(not trim_x)) if pred_msa else None
            comps = ledger["components"]
            row = {
                "cohort": name,
                "method": variant,
                "num_sequences": ledger["num_sequences"],
                "runtime_s": round(dt, 3),
                "trimmed_x_chars": tinfo["trimmed_x"],
                "num_components": ledger["num_homology_components"],
                "total_cols": sum(c["num_columns"] for c in comps),
                "global_fine_cols": sum(c["num_global_fine_cols"] for c in comps),
                "clade_local_cols": sum(c["num_clade_local_cols"] for c in comps),
                "private_cols": sum(c["num_lineage_private_cols"] for c in comps),
                "horizon_bubbles": sum(len(c["horizon_bubbles"]) for c in comps),
                "mean_core_posterior": round(
                    sum(c["mean_core_posterior"] * len(c["sequence_ids"]) for c in comps) / max(1, ledger["num_sequences"]), 4
                ),
                "net_gain_nats": round(ledger["net_cohort_gain_nats"], 1),
                "compression_pct": round(100.0 * ledger["net_cohort_gain_nats"] / max(1e-9, ledger["raw_null_cohort_nats"]), 2),
                "pair_precision": ev["pair_precision"] if ev else None,
                "pair_recall": ev["pair_recall"] if ev else None,
                "pair_f1": ev["pair_f1"] if ev else None,
                "exact_col_tc": ev["exact_col_tc"] if ev else None,
            }
            ablation_rows.append(row)
            if trim_x:
                shutil.copy2(hnex, os.path.join(WORK_DIR, f"{name}.hnex"))
                shutil.copy2(jout, os.path.join(WORK_DIR, f"{name}.ledger.json"))
            ev_s = f"Prec={ev['pair_precision']:.3f} Rec={ev['pair_recall']:.3f} F1={ev['pair_f1']:.3f} TC={ev['exact_col_tc']:.3f}" if ev else f"({row['num_components']} comps)"
            print(f"  {name:20s} [{variant:17s}] {dt:5.2f}s | cols={row['total_cols']:5d} | {ev_s}", flush=True)

        # (b) MAFFT --auto and MAFFT L-INS-i on identical trimmed unaligned sequences
        for mmode in ("auto", "linsi"):
            dt_m, m_dict, m_cols, _ = run_mafft(name, unaligned_fa, mode=mmode)
            ev_m = eval_msa_against_masked_ref(ref_dict, m_dict, strip_pred_terminal_x=False)
            row_m = {
                "cohort": name,
                "method": f"mafft_{mmode}",
                "num_sequences": len(ref_recs),
                "runtime_s": round(dt_m, 3),
                "trimmed_x_chars": 0,
                "num_components": 1,
                "total_cols": m_cols,
                "global_fine_cols": None,
                "clade_local_cols": None,
                "private_cols": None,
                "horizon_bubbles": None,
                "mean_core_posterior": None,
                "net_gain_nats": None,
                "compression_pct": None,
                "pair_precision": ev_m["pair_precision"],
                "pair_recall": ev_m["pair_recall"],
                "pair_f1": ev_m["pair_f1"],
                "exact_col_tc": ev_m["exact_col_tc"],
            }
            ablation_rows.append(row_m)
            print(
                f"  {name:20s} [mafft_{mmode:11s}] {dt_m:5.2f}s | cols={m_cols:5d} | "
                f"Prec={ev_m['pair_precision']:.3f} Rec={ev_m['pair_recall']:.3f} F1={ev_m['pair_f1']:.3f} TC={ev_m['exact_col_tc']:.3f}",
                flush=True,
            )

    print("\n=== 2. THREE COMPLETE ORTHORNAVIRAE PHYLA (856 SEQS, ZERO DROPPED) ===", flush=True)
    phyla_summary = []
    comp_rows = []
    for phylum, genome_class in [
        ("duplornaviricota", "dsRNA"),
        ("negarnaviricota", "-ssRNA"),
        ("kitrinoviricota", "+ssRNA"),
    ]:
        fa = os.path.join(COHORT_DIR, f"{phylum}.sanitized_msa.fasta")
        dt, ledger, tinfo, hnex, jout = run_squint(phylum, fa, trim_x=True)
        comps = ledger["components"]
        true_lbls, pred_lbls = [], []
        sub_true_lbls = []
        for c in comps:
            cid = c["component_id"]
            ids = c["sequence_ids"]
            cnt = Counter(taxon_label(phylum, s) for s in ids)
            maj_lbl, maj_n = cnt.most_common(1)[0]
            gf = c["num_global_fine_cols"]
            cl = c["num_clade_local_cols"]
            for s in ids:
                tl = taxon_label(phylum, s)
                true_lbls.append(tl)
                pred_lbls.append(cid)
                if phylum == "negarnaviricota":
                    sub_true_lbls.append(NEGARNA_SUBPHYLUM.get(tl, tl))
            comp_rows.append({
                "cohort": phylum,
                "comp_id": cid,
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
        cm = clustering_metrics(true_lbls, pred_lbls)
        max_cl_gf = max((r["cl_gf_ratio"] for r in comp_rows if r["cohort"] == phylum and r["global_fine_cols"] > 0), default=0.0)
        tot_hb = sum(len(c["horizon_bubbles"]) for c in comps)
        row = {
            "cohort": phylum,
            "genome_class": genome_class,
            "num_sequences": ledger["num_sequences"],
            "runtime_s": round(dt, 3),
            "num_components": ledger["num_homology_components"],
            "singletons": sum(1 for c in comps if len(c["sequence_ids"]) == 1),
            "total_cols": sum(c["num_columns"] for c in comps),
            "global_fine_cols": sum(c["num_global_fine_cols"] for c in comps),
            "clade_local_cols": sum(c["num_clade_local_cols"] for c in comps),
            "horizon_bubbles": tot_hb,
            "compression_pct": round(100.0 * ledger["net_cohort_gain_nats"] / max(1e-9, ledger["raw_null_cohort_nats"]), 2),
            "max_cl_gf_ratio": max_cl_gf,
            **cm,
        }
        if phylum == "negarnaviricota":
            sub_cm = clustering_metrics(sub_true_lbls, pred_lbls)
            row["subphylum_purity_pct"] = sub_cm["purity_pct"]
            row["subphylum_ari"] = sub_cm["ari"]
            row["subphylum_nmi"] = sub_cm["nmi"]
            row["subphylum_v_measure"] = sub_cm["v_measure"]
        phyla_summary.append(row)
        sub_s = f" | subphylum: pur={row['subphylum_purity_pct']:.1f}% ARI={row['subphylum_ari']:.3f}" if phylum == "negarnaviricota" else ""
        print(
            f"  {phylum:18s} ({genome_class:6s}, N={row['num_sequences']:3d}) {dt:6.2f}s | comps={row['num_components']:2d} | "
            f"Pur={row['purity_pct']:5.1f}% ARI={row['ari']:+.3f} NMI={row['nmi']:.3f} V={row['v_measure']:.3f} | "
            f"HB={tot_hb:4d} maxCL/GF={max_cl_gf:.1f}x{sub_s}",
            flush=True,
        )

    print("\n=== 3. BLIND POOLS & UPGRADED 88-SEQ DECOY CALIBRATION (SQUINT vs MAFFT) ===", flush=True)
    pool_summary = []
    for pool in ("mixed_5groups_blind", "dark_5clusters_blind", "decoy_calibration_pool"):
        fa = os.path.join(COHORT_DIR, f"{pool}.fasta")
        dt, ledger, tinfo, hnex, jout = run_squint(pool, fa, trim_x=True)
        comps = ledger["components"]
        true_lbls, pred_lbls = [], []
        decoy_stats = {
            "non_rdrp_total": 0, "non_rdrp_merged_with_rdrp": 0,
            "rev_total": 0, "rev_merged_with_rdrp": 0,
            "shuf_total": 0, "shuf_merged_with_rdrp": 0, "shuf_singletons": 0,
        }
        for c in comps:
            cid = c["component_id"]
            ids = c["sequence_ids"]
            cnt = Counter(taxon_label(pool, s) for s in ids)
            maj_lbl, maj_n = cnt.most_common(1)[0]
            gf = c["num_global_fine_cols"]
            cl = c["num_clade_local_cols"]
            has_real_rdrp = any(
                not (s.startswith("DECOY_") or s.startswith("NON_RDRP_")) for s in ids
            )
            for s in ids:
                true_lbls.append(taxon_label(pool, s))
                pred_lbls.append(cid)
                if pool == "decoy_calibration_pool":
                    if s.startswith("NON_RDRP_"):
                        decoy_stats["non_rdrp_total"] += 1
                        if has_real_rdrp:
                            decoy_stats["non_rdrp_merged_with_rdrp"] += 1
                    elif s.startswith("DECOY_REV"):
                        decoy_stats["rev_total"] += 1
                        if has_real_rdrp:
                            decoy_stats["rev_merged_with_rdrp"] += 1
                    elif s.startswith("DECOY_SHUF"):
                        decoy_stats["shuf_total"] += 1
                        if has_real_rdrp:
                            decoy_stats["shuf_merged_with_rdrp"] += 1
                        if len(ids) == 1:
                            decoy_stats["shuf_singletons"] += 1
            comp_rows.append({
                "cohort": pool,
                "comp_id": cid,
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
        cm = clustering_metrics(true_lbls, pred_lbls)
        max_cl_gf = max((r["cl_gf_ratio"] for r in comp_rows if r["cohort"] == pool and r["global_fine_cols"] > 0), default=0.0)
        tot_hb = sum(len(c["horizon_bubbles"]) for c in comps)
        row = {
            "cohort": pool,
            "genome_class": "mixed",
            "num_sequences": ledger["num_sequences"],
            "runtime_s": round(dt, 3),
            "num_components": ledger["num_homology_components"],
            "singletons": sum(1 for c in comps if len(c["sequence_ids"]) == 1),
            "total_cols": sum(c["num_columns"] for c in comps),
            "global_fine_cols": sum(c["num_global_fine_cols"] for c in comps),
            "clade_local_cols": sum(c["num_clade_local_cols"] for c in comps),
            "horizon_bubbles": tot_hb,
            "compression_pct": round(100.0 * ledger["net_cohort_gain_nats"] / max(1e-9, ledger["raw_null_cohort_nats"]), 2),
            "max_cl_gf_ratio": max_cl_gf,
            **cm,
        }
        if pool == "decoy_calibration_pool":
            tot_neg = decoy_stats["non_rdrp_total"] + decoy_stats["rev_total"] + decoy_stats["shuf_total"]
            tot_fp = decoy_stats["non_rdrp_merged_with_rdrp"] + decoy_stats["rev_merged_with_rdrp"] + decoy_stats["shuf_merged_with_rdrp"]
            row.update(decoy_stats)
            row["total_decoys"] = tot_neg
            row["real_vs_decoy_false_merges"] = tot_fp
            row["real_vs_decoy_specificity_pct"] = round(100.0 * (tot_neg - tot_fp) / max(1, tot_neg), 2)
            row["shuf_singleton_pct"] = round(100.0 * decoy_stats["shuf_singletons"] / max(1, decoy_stats["shuf_total"]), 2)
            # Also run MAFFT --auto on decoy_calibration_pool to illustrate force-alignment failure
            dt_md, _, m_cols_d, _ = run_mafft(pool, fa, mode="auto")
            row["mafft_force_aligned_cols"] = m_cols_d
            row["mafft_runtime_s"] = round(dt_md, 3)
            print(
                f"  {pool:24s} (N={row['num_sequences']:3d}) {dt:5.2f}s | comps={row['num_components']:2d} | "
                f"Real-vs-Decoy FP={tot_fp}/{tot_neg} (spec={row['real_vs_decoy_specificity_pct']:.1f}%) | "
                f"NonRdRp FP={decoy_stats['non_rdrp_merged_with_rdrp']}/{decoy_stats['non_rdrp_total']} | "
                f"Shuf sing={decoy_stats['shuf_singletons']}/{decoy_stats['shuf_total']} | "
                f"MAFFT force-aligned all 88 seqs into 1 MSA ({m_cols_d} cols, {dt_md:.2f}s)",
                flush=True,
            )
        else:
            print(
                f"  {pool:24s} (N={row['num_sequences']:3d}) {dt:5.2f}s | comps={row['num_components']:2d} | "
                f"Pur={row['purity_pct']:5.1f}% ARI={row['ari']:+.3f} NMI={row['nmi']:.3f} V={row['v_measure']:.3f} | "
                f"HB={tot_hb} maxCL/GF={max_cl_gf:.1f}x",
                flush=True,
            )
        pool_summary.append(row)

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

    write_csv(os.path.join(TABLES_DIR, "01_controlled_aligner_benchmark.csv"), ablation_rows)
    write_csv(os.path.join(TABLES_DIR, "01_phyla_and_pools_summary.csv"), phyla_summary + pool_summary)
    write_csv(os.path.join(TABLES_DIR, "01_component_breakdown.csv"), comp_rows)
    with open(os.path.join(TABLES_DIR, "01_core_benchmarks.json"), "w") as f:
        json.dump(
            {
                "provenance": collect_provenance(),
                "aligner_benchmark": ablation_rows,
                "phyla": phyla_summary,
                "pools": pool_summary,
                "components": comp_rows,
            },
            f,
            indent=2,
        )

    for rep in ("birnaviridae", "permutotetraviridae", "insthoviricetes", "duplornaviricota", "mixed_5groups_blind"):
        shutil.copy2(os.path.join(WORK_DIR, f"{rep}.hnex"), os.path.join(ARCHIVES_DIR, f"{rep}.hnex"))
    print("\nSaved v2 core, MAFFT, phylum, and decoy benchmark tables.", flush=True)


if __name__ == "__main__":
    main()
