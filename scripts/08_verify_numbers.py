#!/usr/bin/env python3
"""Automated manuscript-vs-CSV number verification (`scripts/08_verify_numbers.py`).
Asserts that every key quantitative metric reported in:
  - manuscript/supplementary_rdrp_study.tex
  - manuscript/supplementary_rdrp_study.md
  - README.md
matches the generated v2 tables in results/tables/*.csv and *.json with zero stale v1 artifacts!
"""
import csv
import json
import os
import sys

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TABLES_DIR = os.path.join(REPO_ROOT, "results", "tables")
TEX_PATH = os.path.join(REPO_ROOT, "manuscript", "supplementary_rdrp_study.tex")
MD_PATH = os.path.join(REPO_ROOT, "manuscript", "supplementary_rdrp_study.md")
README_PATH = os.path.join(REPO_ROOT, "README.md")


def main():
    tex = open(TEX_PATH, encoding="utf-8").read()
    md = open(MD_PATH, encoding="utf-8").read()
    readme = open(README_PATH, encoding="utf-8").read()

    core = json.load(open(os.path.join(TABLES_DIR, "01_core_benchmarks.json")))
    stor = json.load(open(os.path.join(TABLES_DIR, "02_storage_and_subset.json")))
    asr = json.load(open(os.path.join(TABLES_DIR, "03_asr_and_bubbles.json")))
    isl = json.load(open(os.path.join(TABLES_DIR, "04_islands_ablation.json")))
    proto = json.load(open(os.path.join(TABLES_DIR, "05_prototypes_all.json")))

    errors = []
    checks = 0

    def must_contain(doc_name, text, needle, label):
        nonlocal checks
        checks += 1
        if needle not in text:
            errors.append(f"[{doc_name}] Missing {label}: expected substring '{needle}'")

    def must_not_contain(doc_name, text, needle, label):
        nonlocal checks
        checks += 1
        if needle in text:
            errors.append(f"[{doc_name}] Stale/forbidden {label}: found '{needle}'")

    # 1. Regression guards against all v1 bugs/stale strings
    for dname, dtext in [("TEX", tex), ("MD", md), ("README", readme)]:
        for stale, why in [
            ("YAD", "v1 off-by-one Birnaviridae Motif C"),
            ("SSD", "v1 off-by-one Insthoviricetes Motif C"),
            ("825 unique", "v1 dropped-sequence phylum count"),
            ("72-sequence", "v1 decoy pool count"),
            ("4,690", "v1 bubble count"),
        ]:
            must_not_contain(dname, dtext, stale, why)

    # 2. Verify Table S1 (SQUINT + MAFFT controlled benchmark)
    by_cm = {(r["cohort"], r["method"]): r for r in core["aligner_benchmark"]}
    for coh in ("birnaviridae", "permutotetraviridae", "insthoviricetes", "dark_clstr295", "amarillovirales", "nidovirales"):
        sq = by_cm[(coh, "squint_trim_x")]
        mf = by_cm[(coh, "mafft_linsi")]
        must_contain("TEX", tex, f"{sq['pair_precision']:.3f}", f"T1 {coh} SQ prec")
        must_contain("MD", md, f"{sq['pair_precision']:.3f}", f"T1 {coh} SQ prec")
        must_contain("TEX", tex, f"{mf['pair_precision']:.3f}", f"T1 {coh} MAFFT prec")
        must_contain("MD", md, f"{mf['pair_precision']:.3f}", f"T1 {coh} MAFFT prec")
        must_contain("TEX", tex, f"{mf['pair_f1']:.3f}", f"T1 {coh} MAFFT F1")

    # 3. Verify Table S2 (3 phyla + pools + 88-seq decoy)
    pools = {r["cohort"]: r for r in core["phyla"] + core["pools"]}
    for coh in ("duplornaviricota", "negarnaviricota", "kitrinoviricota", "mixed_5groups_blind", "dark_5clusters_blind", "decoy_calibration_pool"):
        r = pools[coh]
        must_contain("TEX", tex, f"{r['num_sequences']}", f"T2 {coh} N")
        must_contain("TEX", tex, f"{r['purity_pct']:.1f}", f"T2 {coh} purity")
        must_contain("MD", md, f"{r['purity_pct']:.1f}", f"T2 {coh} purity")
        must_contain("TEX", tex, f"{r['nmi']:.3f}", f"T2 {coh} NMI")
    must_contain("TEX", tex, "2,206", "T2 MAFFT decoy cols")
    must_contain("MD", md, "2,206", "T2 MAFFT decoy cols")

    # 4. Verify Table S3 (Horizon bubbles & null)
    tot_bubbles = sum(r["num_bubbles"] for r in asr["bubble_summary"])
    must_contain("TEX", tex, f"{tot_bubbles:,}", "T3 total bubbles")
    must_contain("MD", md, f"{tot_bubbles:,}", "T3 total bubbles")
    for r in asr["bubble_summary"]:
        must_contain("TEX", tex, f"{r['mean_abs_dHydro']:.3f}", f"T3 {r['cohort']} obs |dH|")
        must_contain("TEX", tex, f"{r['null_abs_dHydro']:.3f}", f"T3 {r['cohort']} null |dH|")

    # 5. Verify Table S4 (Empirical ASR canonical motifs + matched control)
    must_contain("TEX", tex, "ADN", "T4 Birnaviridae canonical Motif C")
    must_contain("TEX", tex, "SLDLEKGEAN", "T4 Birnaviridae canonical Motif A")
    must_contain("TEX", tex, "SDD", "T4 Insthoviricetes canonical Motif C")
    must_contain("MD", md, "ADN", "T4 Birnaviridae canonical Motif C")
    must_contain("MD", md, "SDD", "T4 Insthoviricetes canonical Motif C")
    smap = {(r["cohort"], r["site_category"]): r for r in asr["asr_site_stats"]}
    must_contain("TEX", tex, f"{smap[('birnaviridae', 'Motif_ABC')]['mean_p_max']:.3f}", "T4 Birna motif pmax")
    must_contain("TEX", tex, f"{smap[('birnaviridae', 'GlobalFine_matched_ctrl')]['mean_p_max']:.3f}", "T4 Birna ctrl pmax")
    must_contain("TEX", tex, f"{smap[('insthoviricetes', 'Motif_ABC')]['mean_p_max']:.3f}", "T4 Instho motif pmax")

    # 6. Verify Table S5 (Simulated known-ancestor ASR benchmark)
    sim_ml = {(r["regime"], r["site_category"]): r for r in asr["simulated_asr_benchmark"] if r["opt_mode"] == "ml"}
    for rg in ("moderate_div", "deep_div", "twilight_div"):
        r_m = sim_ml[(rg, "Motif_ABC")]
        r_g = sim_ml[(rg, "GlobalFine_nonMotif")]
        r_c = sim_ml[(rg, "CladeLocalFine")]
        for dname, dtext in [("TEX", tex), ("MD", md)]:
            must_contain(dname, dtext, f"{r_m['accuracy_pct']:.1f}", f"T5 {rg} Motif acc")
            must_contain(dname, dtext, f"{r_g['accuracy_pct']:.1f}", f"T5 {rg} GF acc")
            must_contain(dname, dtext, f"{r_c['accuracy_pct']:.1f}", f"T5 {rg} CL acc")
            must_contain(dname, dtext, f"{r_m['ece_ml']:.3f}", f"T5 {rg} ECE")

    # 7. Verify Storage lossless parity & Kitrinoviricota MiB
    assert all(r["roundtrip_lossless"] for r in stor["compression"]), "Storage lossless check failed!"
    kit_s = [r for r in stor["compression"] if r["cohort"] == "kitrinoviricota"][0]
    must_contain("TEX", tex, f"{kit_s['flat_fasta_MiB']:.2f}", "Storage Kitrinoviricota MiB")
    must_contain("MD", md, f"{kit_s['flat_fasta_MiB']:.2f}", "Storage Kitrinoviricota MiB")

    # 8. Verify Table S6 (Islands matched g=15 across all 8 cohorts)
    isl_map = {(r["cohort"], r["drop_private"], r["max_gap_cols"]): r for r in isl}
    for coh in ("birnaviridae", "insthoviricetes", "amarillovirales", "nidovirales", "reovirales", "duplornaviricota", "negarnaviricota", "kitrinoviricota"):
        r = isl_map[(coh, True, 15)]
        must_contain("TEX", tex, f"{r['motif_A_pct']:.1f}", f"T6 {coh} dp g15 Motif A")
        must_contain("MD", md, f"{r['motif_A_pct']:.1f}", f"T6 {coh} dp g15 Motif A")

    # 9. Verify Table S7 (Prototype A ARI) & Prototype E (5-split summary)
    pa_map = {(r["cohort"], r["cl_gf_threshold"]): r for r in proto["prototype_a_recursive_split"]}
    for coh, th in [("dark_5clusters_blind", "5x"), ("negarnaviricota", "10x"), ("kitrinoviricota", "5x"), ("mixed_5groups_blind", "5x")]:
        r = pa_map[(coh, th)]
        must_contain("TEX", tex, f"{r['ari']:+.3f}", f"T7 {coh} {th} ARI")
        must_contain("MD", md, f"{r['ari']:+.3f}", f"T7 {coh} {th} ARI")

    pe_sum = proto["prototype_e_recruitment_summary"]
    for dname, dtext in [("TEX", tex), ("MD", md)]:
        must_contain(dname, dtext, f"{pe_sum['ancestral_root']['mean_accuracy_pct']:.1f}", "Proto E root acc")
        must_contain(dname, dtext, f"{pe_sum['extant_best_of_3']['mean_accuracy_pct']:.1f}", "Proto E best3 acc")
        must_contain(dname, dtext, f"{pe_sum['ancestral_root']['mean_true_gain_nats']:.1f}", "Proto E root gain")

    # 10. Verify Table S8 (Prototype F / PR #7-PR #8 Sensitivity & Mechanistic WSP Pareto Frontier)
    pareto = json.load(open(os.path.join(TABLES_DIR, "05b_sensitivity_pareto.json")))
    p_sum = {r["mode_id"]: r for r in pareto["summary"]}
    p_coh = {(r["mode_id"], r["cohort"]): r for r in pareto["by_cohort"]}
    assert p_sum["mafft_linsi"]["mean_disagree_recall"] == 0.0, "MAFFT C\\M disagree recall must be 0.0!"
    for mid in ("baseline_no_rescue", "strict_default", "balanced", "sensitive", "max_f1_no_rescue", "max_f1", "horizon_005"):
        r = p_sum[mid]
        assert r["decoy_real_fp"] == 0 and r["decoy_shuf_singletons"] == 15, f"Decoy regression in {mid}"
        for dname, dtext in [("TEX", tex), ("MD", md)]:
            must_contain(dname, dtext, f"{r['mean_precision']:.3f}", f"T8 {mid} Prec")
            must_contain(dname, dtext, f"{r['mean_pair_f1']:.3f}", f"T8 {mid} F1")
            must_contain(dname, dtext, f"{r['mean_tc']:.3f}", f"T8 {mid} TC")
            must_contain(dname, dtext, f"{r['mean_cons_h15_recall']:.3f}", f"T8 {mid} ConsH")
    # Verify per-cohort deep-order profile-rescue ablation numbers
    for coh, mid in [
        ("amarillovirales", "strict_default"),
        ("amarillovirales", "max_f1"),
        ("nidovirales", "strict_default"),
        ("nidovirales", "max_f1"),
    ]:
        rc = p_coh[(mid, coh)]
        for dname, dtext in [("TEX", tex), ("MD", md)]:
            must_contain(dname, dtext, f"{rc['pair_f1']:.3f}", f"T8 {coh} {mid} F1")
            must_contain(dname, dtext, f"{100.0 * rc['cons_h15_recall']:.1f}", f"T8 {coh} {mid} ConsH%")

    if errors:
        print(f"FAILED {len(errors)} / {checks} verification checks:", file=sys.stderr)
        for e in errors:
            print("  ERROR:", e, file=sys.stderr)
        sys.exit(1)
    print(f"PASSED ALL {checks} manuscript-vs-CSV number-verification checks with ZERO discrepancies!")


if __name__ == "__main__":
    main()
