#!/usr/bin/env python3
"""Benchmark SQUINT PR #8 speed & accuracy overhaul (4-lane NEON SIMD transducer,
parallel speculative refinement, biophysical profile-to-profile MDL corridor rescue,
mechanistic SymLogOdds WSP DP, and Bayes/MEA intra-component sensitivity presets
--sensitivity / --horizon / --no-profile-rescue) across all 6 RdRp-scan cohorts and
the 88-sequence decoy calibration pool, compared against MAFFT L-INS-i.

Outputs:
  - results/tables/05b_sensitivity_pareto.json
  - results/tables/tableS8_sensitivity_pareto.csv
  - results/tables/tableS8_sensitivity_by_cohort.csv
"""
import csv
import json
import os
import subprocess
import sys
import tempfile
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (
    COHORT_DIR,
    REPO_ROOT,
    TABLES_DIR,
    WORK_DIR,
    col_entropy_bits,
    eval_msa_against_masked_ref,
    read_fa,
    write_fa,
)

COHORTS = [
    "birnaviridae",
    "permutotetraviridae",
    "insthoviricetes",
    "dark_clstr295",
    "amarillovirales",
    "nidovirales",
]

MODES = [
    ("baseline_no_rescue", "Baseline (h=0.50, no rescue)", ["--sensitivity", "strict", "--no-profile-rescue"]),
    ("strict_default", "Strict default (h=0.50, rescue=1)", ["--sensitivity", "strict"]),
    ("balanced", "Balanced (h=0.35, rescue=1)", ["--sensitivity", "balanced"]),
    ("sensitive", "Sensitive (h=0.25, rescue=1)", ["--sensitivity", "sensitive"]),
    ("max_f1_no_rescue", "Max-F1 ablation (h=0.15, no rescue)", ["--sensitivity", "max-f1", "--no-profile-rescue"]),
    ("max_f1", "Max-F1 (h=0.15, rescue=2)", ["--sensitivity", "max-f1"]),
    ("horizon_005", "Horizon 0.05 (h=0.05, rescue=2)", ["--horizon", "0.05"]),
]


def find_pr8_squint_bin() -> str:
    env_bin = os.environ.get("SQUINT_PR8_BIN") or os.environ.get("SQUINT_PR7_BIN") or os.environ.get("SQUINT_BIN")
    cands = [
        env_bin,
        os.path.join(REPO_ROOT, "..", "lab", "code", "squint", "target", "release", "squint"),
    ]
    for c in cands:
        if c and os.path.isfile(c):
            return os.path.abspath(c)
    raise FileNotFoundError(
        "Could not locate SQUINT PR #8 binary with --sensitivity support. "
        "Build pr/8-speed-accuracy-overhaul or set SQUINT_PR8_BIN."
    )


def pairs_with_entropy(msa: dict) -> dict:
    ids = sorted(msa.keys())
    L = len(next(iter(msa.values())))
    pos = {sid: 0 for sid in ids}
    out = {}
    for c in range(L):
        col = [msa[sid][c] for sid in ids]
        h = col_entropy_bits(col, miller_madow=True)
        pres = []
        for sid, ch in zip(ids, col):
            if ch not in ("-", "."):
                pos[sid] += 1
                pres.append((sid, pos[sid]))
        for i in range(len(pres)):
            s1, p1 = pres[i]
            for j in range(i + 1, len(pres)):
                s2, p2 = pres[j]
                out[(s1, p1, s2, p2)] = h
    return out


def eval_decoy_pool(bin_path: str, cli_flags: list, threads: str, td: str) -> dict:
    dec_in = os.path.join(COHORT_DIR, "decoy_calibration_pool.fasta")
    dec_json = os.path.join(td, "decoy.json")
    t0 = time.perf_counter()
    subprocess.run(
        [bin_path, dec_in, "--mode", "protein", "--trim-terminal-x", "-T", threads, "-j", dec_json]
        + cli_flags,
        capture_output=True,
        text=True,
        check=True,
    )
    dt = time.perf_counter() - t0
    dj = json.load(open(dec_json))
    fp_real_dec = 0
    shuf_sing = 0
    for comp in dj["components"]:
        ids = comp["sequence_ids"]
        has_real = any(not s.startswith(("NON_RDRP_VIRAL|", "DECOY_REV|", "DECOY_SHUF|")) for s in ids)
        for s in ids:
            if s.startswith(("NON_RDRP_VIRAL|", "DECOY_REV|", "DECOY_SHUF|")) and has_real:
                fp_real_dec += 1
            if s.startswith("DECOY_SHUF|") and len(ids) == 1:
                shuf_sing += 1
    return {
        "num_components": dj["num_homology_components"],
        "real_decoy_fp": fp_real_dec,
        "decoy_total": 44,
        "shuf_singletons": shuf_sing,
        "shuf_total": 15,
        "runtime_s": round(dt, 3),
    }


def main():
    bin_path = find_pr8_squint_bin()
    threads = os.environ.get("SQUINT_THREADS", "8")
    os.makedirs(TABLES_DIR, exist_ok=True)
    print(f"Using SQUINT PR #8 binary: {bin_path} (threads={threads})", flush=True)

    # Load MAFFT L-INS-i runtimes from 01_core_benchmarks.json (recorded on the same 8-thread host)
    mafft_rt = {}
    core_json_path = os.path.join(TABLES_DIR, "01_core_benchmarks.json")
    if os.path.isfile(core_json_path):
        core_j = json.load(open(core_json_path))
        for r in core_j.get("aligner_benchmark", []):
            if r.get("method") == "mafft_linsi":
                mafft_rt[r["cohort"]] = float(r.get("runtime_s", 0.0))

    # Warm binary page cache so the first mode isn't penalized by cold executable load
    subprocess.run([bin_path, "--version"], capture_output=True)

    # Preload masked ClustalO references and MAFFT L-INS-i MSAs
    refs, mafs = {}, {}
    pr_cache, pm_cache, cons_cache, cons_hi_cache, dis_cache = {}, {}, {}, {}, {}
    for coh in COHORTS:
        ref_path = os.path.join(COHORT_DIR, f"{coh}.masked_ref_msa.fasta")
        maf_path = os.path.join(WORK_DIR, f"{coh}.mafft_linsi.fa")
        refs[coh] = {h.split()[0]: s.upper() for h, s in read_fa(ref_path)}
        mafs[coh] = {h.split()[0]: s.upper() for h, s in read_fa(maf_path)}
        pr = pairs_with_entropy(refs[coh])
        pm = set(pairs_with_entropy(mafs[coh]).keys())
        pr_cache[coh] = pr
        pm_cache[coh] = pm
        cons_cache[coh] = {k for k in pr if k in pm}
        cons_hi_cache[coh] = {k for k in cons_cache[coh] if pr[k] < 1.5}
        dis_cache[coh] = {k for k in pr if k not in pm}

    by_cohort_rows = []
    summary_rows = []

    with tempfile.TemporaryDirectory(prefix="sq_pareto_") as td:
        in_fas = {}
        for coh in COHORTS:
            san_path = os.path.join(COHORT_DIR, f"{coh}.sanitized_msa.fasta")
            in_fa = os.path.join(td, f"{coh}.in.fa")
            write_fa(
                in_fa,
                [(h.split()[0], s.replace("-", "").replace(".", "").upper()) for h, s in read_fa(san_path)],
            )
            in_fas[coh] = in_fa

        for mode_id, mode_label, flags in MODES:
            precs, ums, recs, f1s, tcs, chs, cas, diss, dts = [], [], [], [], [], [], [], [], []
            for coh in COHORTS:
                out_json = os.path.join(td, f"{mode_id}_{coh}.json")
                t0 = time.perf_counter()
                subprocess.run(
                    [bin_path, in_fas[coh], "--mode", "protein", "--trim-terminal-x", "-T", threads, "-j", out_json]
                    + flags,
                    capture_output=True,
                    text=True,
                    check=True,
                )
                dt = time.perf_counter() - t0
                j = json.load(open(out_json))
                assert j["num_homology_components"] == 1, f"{mode_id} split {coh} into {j['num_homology_components']}"
                cand = {p[0]: p[1].upper() for p in j["components"][0]["aligned_fasta"]}
                ev = eval_msa_against_masked_ref(refs[coh], cand)
                ps = set(pairs_with_entropy(cand).keys())
                pr_keys = set(pr_cache[coh].keys())
                um = len(ps & (pr_keys | pm_cache[coh])) / max(1, len(ps))
                ch = len(ps & cons_hi_cache[coh]) / max(1, len(cons_hi_cache[coh]))
                ca = len(ps & cons_cache[coh]) / max(1, len(cons_cache[coh]))
                di = len(ps & dis_cache[coh]) / max(1, len(dis_cache[coh]))

                by_cohort_rows.append(
                    {
                        "mode_id": mode_id,
                        "mode_label": mode_label,
                        "cohort": coh,
                        "num_columns": j["components"][0]["num_columns"],
                        "num_global_fine_cols": j["components"][0]["num_global_fine_cols"],
                        "pair_precision": round(ev["pair_precision"], 6),
                        "prec_union_mafft": round(um, 6),
                        "pair_recall": round(ev["pair_recall"], 6),
                        "pair_f1": round(ev["pair_f1"], 6),
                        "exact_col_tc": round(ev["exact_col_tc"], 6),
                        "cons_h15_recall": round(ch, 6),
                        "cons_all_recall": round(ca, 6),
                        "disagree_recall": round(di, 6),
                        "runtime_s": round(dt, 3),
                    }
                )
                precs.append(ev["pair_precision"])
                ums.append(um)
                recs.append(ev["pair_recall"])
                f1s.append(ev["pair_f1"])
                tcs.append(ev["exact_col_tc"])
                chs.append(ch)
                cas.append(ca)
                diss.append(di)
                dts.append(dt)

            dec = eval_decoy_pool(bin_path, flags, threads, td)
            n = len(COHORTS)
            row = {
                "mode_id": mode_id,
                "mode_label": mode_label,
                "cli_flags": " ".join(flags),
                "mean_precision": round(sum(precs) / n, 6),
                "mean_prec_union_mafft": round(sum(ums) / n, 6),
                "mean_recall": round(sum(recs) / n, 6),
                "mean_pair_f1": round(sum(f1s) / n, 6),
                "mean_tc": round(sum(tcs) / n, 6),
                "mean_cons_h15_recall": round(sum(chs) / n, 6),
                "mean_cons_all_recall": round(sum(cas) / n, 6),
                "mean_disagree_recall": round(sum(diss) / n, 6),
                "total_cohort_runtime_s": round(sum(dts), 3),
                "decoy_components": dec["num_components"],
                "decoy_real_fp": dec["real_decoy_fp"],
                "decoy_shuf_singletons": dec["shuf_singletons"],
                "decoy_runtime_s": dec["runtime_s"],
            }
            summary_rows.append(row)
            print(
                f"  {mode_id:20s} | Prec={row['mean_precision']:.3f} (uM={row['mean_prec_union_mafft']:.3f}) "
                f"Rec={row['mean_recall']:.3f} F1={row['mean_pair_f1']:.3f} TC={row['mean_tc']:.3f} | "
                f"ConsH={row['mean_cons_h15_recall']:.3f} ConsA={row['mean_cons_all_recall']:.3f} Dis={row['mean_disagree_recall']:.3f} | "
                f"DecoyFP={row['decoy_real_fp']}/44 Shuf={row['decoy_shuf_singletons']}/15 | t={row['total_cohort_runtime_s']:.1f}s",
                flush=True,
            )

    # Add MAFFT L-INS-i reference row (note: by definition M \cap (C \ M) = \emptyset,
    # so MAFFT's recall on ClustalO-only disagreeing pairs C \ M is identically 0.0)
    m_precs, m_recs, m_f1s, m_tcs, m_dts = [], [], [], [], []
    for coh in COHORTS:
        ev = eval_msa_against_masked_ref(refs[coh], mafs[coh])
        m_dt = round(mafft_rt.get(coh, 0.0), 3)
        by_cohort_rows.append(
            {
                "mode_id": "mafft_linsi",
                "mode_label": "MAFFT L-INS-i (reference)",
                "cohort": coh,
                "num_columns": len(next(iter(mafs[coh].values()))),
                "num_global_fine_cols": len(next(iter(mafs[coh].values()))),
                "pair_precision": round(ev["pair_precision"], 6),
                "prec_union_mafft": 1.0,
                "pair_recall": round(ev["pair_recall"], 6),
                "pair_f1": round(ev["pair_f1"], 6),
                "exact_col_tc": round(ev["exact_col_tc"], 6),
                "cons_h15_recall": 1.0,
                "cons_all_recall": 1.0,
                "disagree_recall": 0.0,
                "runtime_s": m_dt,
            }
        )
        m_precs.append(ev["pair_precision"])
        m_recs.append(ev["pair_recall"])
        m_f1s.append(ev["pair_f1"])
        m_tcs.append(ev["exact_col_tc"])
        m_dts.append(m_dt)
    n = len(COHORTS)
    summary_rows.append(
        {
            "mode_id": "mafft_linsi",
            "mode_label": "MAFFT L-INS-i (reference)",
            "cli_flags": "mafft --localpair --maxiterate 1000",
            "mean_precision": round(sum(m_precs) / n, 6),
            "mean_prec_union_mafft": 1.0,
            "mean_recall": round(sum(m_recs) / n, 6),
            "mean_pair_f1": round(sum(m_f1s) / n, 6),
            "mean_tc": round(sum(m_tcs) / n, 6),
            "mean_cons_h15_recall": 1.0,
            "mean_cons_all_recall": 1.0,
            "mean_disagree_recall": 0.0,
            "total_cohort_runtime_s": round(sum(m_dts), 3),
            "decoy_components": 1,
            "decoy_real_fp": 44,
            "decoy_shuf_singletons": 0,
            "decoy_runtime_s": 0.0,
        }
    )

    # Save CSVs & JSON
    sum_csv = os.path.join(TABLES_DIR, "tableS8_sensitivity_pareto.csv")
    with open(sum_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()))
        w.writeheader()
        w.writerows(summary_rows)

    coh_csv = os.path.join(TABLES_DIR, "tableS8_sensitivity_by_cohort.csv")
    with open(coh_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(by_cohort_rows[0].keys()))
        w.writeheader()
        w.writerows(by_cohort_rows)

    out_json = os.path.join(TABLES_DIR, "05b_sensitivity_pareto.json")
    with open(out_json, "w") as f:
        json.dump(
            {
                "squint_pr8_bin": os.path.basename(bin_path),
                "cohorts": COHORTS,
                "summary": summary_rows,
                "by_cohort": by_cohort_rows,
            },
            f,
            indent=2,
        )
    print(f"Wrote {out_json}, {sum_csv}, and {coh_csv}", flush=True)


if __name__ == "__main__":
    main()
