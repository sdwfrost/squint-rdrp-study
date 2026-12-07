#!/usr/bin/env python3
"""Evaluate 5 prospective SQUINT feature additions on RdRp-scan data (v2):
  (A) Recursive MDL clade-splitting (pure `CL/GF > tau` rule; Purity, ARI, NMI, V-measure)
  (B) Core supermatrix quality vs ClustalO & MAFFT L-INS-i (Miller-Madow entropy + top-K matched-column control)
  (C) 2-cut circular-permutation MDL probe (including k=55% + 11-cut shuffled rotation null)
  (D) Pre-flight whitespace-header collision & terminal-X sanitization audit
  (E) Ancestral-root MDL recruitment (`squint recruit`: true tree root vs median-length extant vs best-of-3 extant
      across 5 stratified splits + real UniProt non-RdRp viral decoys + paired Wilcoxon test)

Run via:
  uv run --offline --with numpy --with scipy python3 scripts/05_prototype_new_features.py
"""
import csv
import glob
import json
import os
import random
import subprocess
from collections import Counter

import numpy as np
from scipy.stats import wilcoxon

from common import (
    COHORT_DIR,
    RAW_DIR,
    REPO_ROOT,
    TABLES_DIR,
    WORK_DIR,
    clustering_metrics,
    col_entropy_bits,
    find_squint_bin,
    get_tree_leaves,
    parse_hnex_trees,
    read_fa,
    write_fa,
)

SQUINT = find_squint_bin()
THREADS = os.environ.get("SQUINT_THREADS", "8")
PROTO_DIR = os.path.join(WORK_DIR, "prototypes_v2")
os.makedirs(PROTO_DIR, exist_ok=True)
os.makedirs(TABLES_DIR, exist_ok=True)


def taxon_label(cohort: str, sid: str) -> str:
    if cohort in ("mixed_5groups_blind", "dark_5clusters_blind"):
        return sid.split("|", 1)[0]
    parts = sid.split("_")
    return parts[1] if len(parts) > 1 else sid


# ---------------------------------------------------------------------------
# Prototype A: Pure Recursive MDL Clade-Splitting Threshold Sweep (no gf<80 confound!)
# ---------------------------------------------------------------------------
SPLIT_CACHE = {}


def run_cached_subalign(cache_key: str, hnex_parent: str, comp_id: int, clade_label: str):
    if cache_key in SPLIT_CACHE:
        return SPLIT_CACHE[cache_key]
    sub_fa = os.path.join(PROTO_DIR, f"{cache_key}.sub.fa")
    sub_raw = os.path.join(PROTO_DIR, f"{cache_key}.raw.fa")
    sub_hnex = os.path.join(PROTO_DIR, f"{cache_key}.hnex")
    sub_json = os.path.join(PROTO_DIR, f"{cache_key}.ledger.json")
    if not (os.path.exists(sub_hnex) and os.path.exists(sub_json)):
        subprocess.run(
            [SQUINT, "subset", hnex_parent, "--component", str(comp_id), "--clade", clade_label, "-o", sub_fa],
            capture_output=True, text=True, check=True,
        )
        recs = [(h.split()[0], s.replace("-", "").replace(".", "").upper()) for h, s in read_fa(sub_fa)]
        write_fa(sub_raw, recs)
        subprocess.run(
            [SQUINT, sub_raw, "--mode", "protein", "-T", THREADS, "--hnex", sub_hnex, "-j", sub_json],
            capture_output=True, text=True, check=True,
        )
    res = (sub_hnex, json.load(open(sub_json)), parse_hnex_trees(sub_hnex))
    SPLIT_CACHE[cache_key] = res
    return res


def recursive_split_eval(cohort: str, hnex_path: str, ledger: dict, trees: dict, thresh: float, depth: int = 0, prefix: str = ""):
    """Pure ratio-triggered recursive split: splits iff CL/GF > thresh (and len >= 6, depth < 3)."""
    out = []
    for comp in ledger["components"]:
        cid = comp["component_id"]
        ids = comp["sequence_ids"]
        gf = comp["num_global_fine_cols"]
        cl = comp["num_clade_local_cols"]
        ratio = (cl / max(1, gf)) if gf > 0 else (float(cl) if cl > 0 else 0.0)
        if thresh < 1e8 and len(ids) >= 6 and ratio > thresh and depth < 3:
            root, nodes, seqs = trees[cid]
            r = nodes[root]
            if not r["leaf"]:
                for side, child_id in [("L", r["left"]), ("R", r["right"])]:
                    clv = get_tree_leaves(nodes, seqs, child_id)
                    cname = nodes[child_id]["label"]
                    if len(clv) < 2:
                        out.append((clv, 0, 0))
                        continue
                    ckey = f"{cohort}_{prefix}c{cid}_{side}_{cname}"
                    shnex, sledger, strees = run_cached_subalign(ckey, hnex_path, cid, cname)
                    out.extend(
                        recursive_split_eval(cohort, shnex, sledger, strees, thresh, depth + 1, f"{prefix}c{cid}_{side}_")
                    )
                continue
        out.append((ids, gf, cl))
    return out


def run_prototype_a():
    print("=== PROTOTYPE A: PURE RECURSIVE MDL CLADE-SPLITTING SWEEP (CL/GF > tau) ===", flush=True)
    rows = []
    thresholds = [1e9, 20.0, 15.0, 10.0, 8.0, 5.0, 3.0]
    for cohort in ("mixed_5groups_blind", "dark_5clusters_blind", "duplornaviricota", "negarnaviricota", "kitrinoviricota"):
        hnex = os.path.join(WORK_DIR, f"{cohort}.hnex")
        jpath = os.path.join(WORK_DIR, f"{cohort}.ledger.json")
        if not os.path.exists(hnex):
            continue
        ledger = json.load(open(jpath))
        trees = parse_hnex_trees(hnex)
        for th in thresholds:
            sets = recursive_split_eval(cohort, hnex, ledger, trees, th)
            true_labels = []
            pred_labels = []
            singletons, tot_gf = 0, 0
            for idx, (ids, gf, _) in enumerate(sets):
                if len(ids) == 1:
                    singletons += 1
                tot_gf += gf
                for s in ids:
                    true_labels.append(taxon_label(cohort, s))
                    pred_labels.append(f"S{idx}")
            cm = clustering_metrics(true_labels, pred_labels)
            th_lbl = "none" if th >= 1e8 else f"{th:.0f}x"
            rows.append({
                "cohort": cohort,
                "cl_gf_threshold": th_lbl,
                "threshold_val": 999.0 if th >= 1e8 else th,
                "num_sets": len(sets),
                "singletons": singletons,
                "purity_pct": cm["purity_pct"],
                "ari": cm["ari"],
                "nmi": cm["nmi"],
                "homogeneity": cm["homogeneity"],
                "completeness": cm["completeness"],
                "v_measure": cm["v_measure"],
                "total_seqs": len(true_labels),
                "total_global_fine_cols": tot_gf,
            })
            if th in (1e9, 10.0, 5.0):
                print(
                    f"  {cohort:22s} [th={th_lbl:4s}]: sets={len(sets):2d} (sing={singletons:2d}) | "
                    f"Pur={cm['purity_pct']:5.1f}% ARI={cm['ari']:+.3f} NMI={cm['nmi']:.3f} V={cm['v_measure']:.3f} | sum_GF={tot_gf}",
                    flush=True,
                )
    return rows


# ---------------------------------------------------------------------------
# Prototype B: Core Supermatrix Quality vs ClustalO & MAFFT L-INS-i
#              (Miller-Madow Entropy + Top-K Matched-Column Controls)
# ---------------------------------------------------------------------------
def msa_quality_metrics(seqs_list, min_cov_frac: float = 0.0, top_k_by_entropy: int = 0):
    if not seqs_list:
        return {"cols": 0, "gap_pct": 0.0, "mean_entropy_raw_bits": 0.0, "mean_entropy_mm_bits": 0.0, "mean_occ_pct": 0.0}
    n_seq = len(seqs_list)
    n_col = len(seqs_list[0])
    col_records = []
    for c in range(n_col):
        col = [s[c] for s in seqs_list]
        non_gap = sum(1 for ch in col if ch not in ("-", ".", "X"))
        occ = non_gap / n_seq
        if occ < min_cov_frac or non_gap == 0:
            continue
        h_raw = col_entropy_bits(col, miller_madow=False)
        h_mm = col_entropy_bits(col, miller_madow=True)
        col_records.append((h_mm, h_raw, occ, n_seq - non_gap))

    if top_k_by_entropy > 0 and len(col_records) > top_k_by_entropy:
        col_records.sort(key=lambda r: r[0])
        col_records = col_records[:top_k_by_entropy]

    n_kept = len(col_records)
    if n_kept == 0:
        return {"cols": 0, "gap_pct": 0.0, "mean_entropy_raw_bits": 0.0, "mean_entropy_mm_bits": 0.0, "mean_occ_pct": 0.0}
    tot_chars = n_kept * n_seq
    tot_gaps = sum(r[3] for r in col_records)
    return {
        "cols": n_kept,
        "gap_pct": round(100.0 * tot_gaps / max(1, tot_chars), 2),
        "mean_entropy_raw_bits": round(sum(r[1] for r in col_records) / n_kept, 3),
        "mean_entropy_mm_bits": round(sum(r[0] for r in col_records) / n_kept, 3),
        "mean_occ_pct": round(100.0 * sum(r[2] for r in col_records) / n_kept, 1),
    }


def run_prototype_b():
    print("\n=== PROTOTYPE B: CORE SUPERMATRIX vs CLUSTAL-O & MAFFT L-INS-i (MILLER-MADOW + TOP-K CONTROL) ===", flush=True)
    rows = []
    for cohort in ("birnaviridae", "permutotetraviridae", "insthoviricetes", "dark_clstr295", "amarillovirales", "nidovirales"):
        # 1. Masked reference ClustalO
        ref_recs = read_fa(os.path.join(COHORT_DIR, f"{cohort}.masked_ref_msa.fasta"))
        ref_seqs = [s.upper() for _, s in ref_recs]
        all_ids = [h.split()[0] for h, _ in ref_recs]

        # 2. MAFFT L-INS-i alignment generated by script 01
        mafft_path = os.path.join(WORK_DIR, f"{cohort}.mafft_linsi.fa")
        mafft_seqs = [s.upper() for _, s in read_fa(mafft_path)] if os.path.exists(mafft_path) else []

        # 3. SQUINT --scale global-core --drop-private --max-gap-cols 15 concatenated supermatrix
        dir_p = os.path.join(WORK_DIR, f"isl_dir_{cohort}_global-core_dp_g15")
        if not os.path.isdir(dir_p):
            hnex = os.path.join(WORK_DIR, f"{cohort}.hnex")
            tsv_p = os.path.join(PROTO_DIR, f"{cohort}_dp_g15.tsv")
            dir_p = os.path.join(PROTO_DIR, f"{cohort}_dp_g15_dir")
            subprocess.run(
                [SQUINT, "islands", hnex, "--scale", "global-core", "--drop-private", "--max-gap-cols", "15", "--min-cols", "10", "--min-taxa", "3", "-o", tsv_p, "--out-dir", dir_p],
                capture_output=True, text=True, check=True,
            )
        concat_by_id = {sid: [] for sid in all_ids}
        for fp in sorted(glob.glob(os.path.join(dir_p, "island_*.fa"))):
            irecs = read_fa(fp)
            if not irecs:
                continue
            ilen = len(irecs[0][1])
            imap = {h.split()[0].rsplit("/", 1)[0]: s.upper() for h, s in irecs}
            for sid in all_ids:
                concat_by_id[sid].append(imap.get(sid, "-" * ilen))
        sq_seqs = ["".join(concat_by_id[sid]) for sid in all_ids]

        # Standard occupancy thresholds
        for min_frac in (0.0, 0.50, 0.75):
            rows.append({"cohort": cohort, "method": "ClustalO_RdRpScan", "min_taxon_frac": min_frac, **msa_quality_metrics(ref_seqs, min_cov_frac=min_frac)})
            if mafft_seqs:
                rows.append({"cohort": cohort, "method": "MAFFT_LINSI", "min_taxon_frac": min_frac, **msa_quality_metrics(mafft_seqs, min_cov_frac=min_frac)})
            rows.append({"cohort": cohort, "method": "SQUINT_islands_drop_private", "min_taxon_frac": min_frac, **msa_quality_metrics(sq_seqs, min_cov_frac=min_frac)})

        # Matched-column-count control at >=50% occupancy: compare SQUINT's K cols vs top-K lowest-entropy cols of ClustalO & MAFFT L-INS-i
        s50 = [r for r in rows if r["cohort"] == cohort and r["method"] == "SQUINT_islands_drop_private" and r["min_taxon_frac"] == 0.50][0]
        k_cols = s50["cols"]
        c_topk = msa_quality_metrics(ref_seqs, min_cov_frac=0.50, top_k_by_entropy=k_cols)
        rows.append({"cohort": cohort, "method": "ClustalO_topK_matched", "min_taxon_frac": 0.50, **c_topk})
        m_topk = msa_quality_metrics(mafft_seqs, min_cov_frac=0.50, top_k_by_entropy=k_cols) if mafft_seqs else None
        if m_topk:
            rows.append({"cohort": cohort, "method": "MAFFT_LINSI_topK_matched", "min_taxon_frac": 0.50, **m_topk})

        c50 = [r for r in rows if r["cohort"] == cohort and r["method"] == "ClustalO_RdRpScan" and r["min_taxon_frac"] == 0.50][0]
        m50 = [r for r in rows if r["cohort"] == cohort and r["method"] == "MAFFT_LINSI" and r["min_taxon_frac"] == 0.50][0]
        print(
            f"  {cohort:18s} (>=50%): SQ={s50['cols']:3d}c H_mm={s50['mean_entropy_mm_bits']:.2f}b gap={s50['gap_pct']:4.1f}% | "
            f"ClO={c50['cols']:3d}c H_mm={c50['mean_entropy_mm_bits']:.2f}b (topK={c_topk['mean_entropy_mm_bits']:.2f}b) | "
            f"MAFFT={m50['cols']:3d}c H_mm={m50['mean_entropy_mm_bits']:.2f}b (topK={m_topk['mean_entropy_mm_bits']:.2f}b)",
            flush=True,
        )
    return rows


# ---------------------------------------------------------------------------
# Prototype C: 2-Cut Circular-Permutation MDL Probe + k=55% + Rotation Null
# ---------------------------------------------------------------------------
def pairwise_mdl_gain(seq_a: str, seq_b: str, tag: str, threads: int = 4) -> dict:
    fa = os.path.join(PROTO_DIR, f"pair_{tag}.fa")
    jout = os.path.join(PROTO_DIR, f"pair_{tag}.json")
    if not os.path.exists(jout):
        write_fa(fa, [("A", seq_a), ("B", seq_b)])
        subprocess.run(
            [SQUINT, fa, "--mode", "protein", "-T", str(threads), "-j", jout],
            capture_output=True, text=True, check=True,
        )
    j = json.load(open(jout))
    return {
        "comps": j["num_homology_components"],
        "gain_nats": round(j["net_cohort_gain_nats"], 2),
        "gf_cols": sum(c["num_global_fine_cols"] for c in j["components"]),
    }


def run_prototype_c():
    print("\n=== PROTOTYPE C: 2-CUT CIRCULAR-PERMUTATION MDL PROBE (+ k=55% + ROTATION NULL) ===", flush=True)
    rows = []
    rng = random.Random(20261207)

    def get_clean(name):
        return [(h.split()[0], s.replace("-", "").replace(".", "").upper()) for h, s in read_fa(os.path.join(COHORT_DIR, f"{name}.masked_ref_msa.fasta"))]

    birna = get_clean("birnaviridae")
    permu = get_clean("permutotetraviridae")
    amari = get_clean("amarillovirales")
    insth = get_clean("insthoviricetes")
    reov = get_clean("reovirales")

    # 11 cut fractions including exact inverse k=55% of synthetic 45% permutation
    cut_pcts = [0, 10, 20, 30, 40, 50, 55, 60, 70, 80, 90]

    test_cases = [
        ("synth_perm_birna_pair", "positive_control", birna[0][1], birna[1][1][int(0.45 * len(birna[1][1])):] + birna[1][1][:int(0.45 * len(birna[1][1]))], "Synthetic 45% C-A-B permutation (Birnaviridae homologs)"),
        ("synth_perm_instho_pair", "positive_control", insth[0][1], insth[1][1][int(0.45 * len(insth[1][1])):] + insth[1][1][:int(0.45 * len(insth[1][1]))], "Synthetic 45% C-A-B permutation (Insthoviricetes homologs)"),
        ("synth_perm_amari_pair", "positive_control", amari[5][1], amari[6][1][int(0.45 * len(amari[6][1])):] + amari[6][1][:int(0.45 * len(amari[6][1]))], "Synthetic 45% C-A-B permutation (Amarillovirales divergent pair)"),
        ("real_birna_vs_permu", "real_cross_family", birna[0][1], permu[0][1], "Real cross-family C-A-B (Birnaviridae vs Permutotetraviridae)"),
        ("real_birna_vs_amari", "real_cross_family", birna[0][1], amari[5][1], "Real cross-phylum C-A-B vs A-B-C (Birnaviridae vs Amarillovirales)"),
        ("real_birna_vs_reov", "real_cross_family", birna[0][1], reov[1][1], "Real cross-family dsRNA C-A-B vs A-B-C (Birnaviridae vs Reovirales)"),
    ]

    # Add 8 shuffled-sequence null pairs to quantify 11-cut multiple-testing false-positive floor
    null_sources = [birna[0][1], insth[0][1], amari[5][1], reov[1][1], permu[0][1], birna[2][1], insth[2][1], amari[2][1]]
    for ni, sa in enumerate(null_sources):
        sb_list = list(sa)
        rng.shuffle(sb_list)
        test_cases.append((
            f"null_shuf_pair_{ni+1}",
            "shuffled_null",
            sa,
            "".join(sb_list),
            f"11-cut rotation null (composition-matched shuffled pair #{ni+1})",
        ))

    for case_id, category, sa, sb, desc in test_cases:
        native = pairwise_mdl_gain(sa, sb, f"{case_id}_k0")
        best_rot = {"cut_frac": 0.0, **native}
        curve = []
        for pct in cut_pcts:
            k = int(pct / 100.0 * len(sb))
            sb_rot = sb[k:] + sb[:k]
            r = native if pct == 0 else pairwise_mdl_gain(sa, sb_rot, f"{case_id}_k{pct}")
            curve.append({"cut_pct": pct, **r})
            if r["gain_nats"] > best_rot["gain_nats"]:
                best_rot = {"cut_frac": pct / 100.0, **r}
        delta = round(best_rot["gain_nats"] - native["gain_nats"], 2)
        rec = {
            "case_id": case_id,
            "category": category,
            "description": desc,
            "native_gain_nats": native["gain_nats"],
            "native_gf_cols": native["gf_cols"],
            "best_cut_frac": best_rot["cut_frac"],
            "best_rot_gain_nats": best_rot["gain_nats"],
            "best_rot_gf_cols": best_rot["gf_cols"],
            "delta_perm_nats": delta,
            "scan_curve": curve,
        }
        rows.append(rec)
        if category != "shuffled_null":
            print(
                f"  {case_id:24s}: native={native['gain_nats']:+6.1f} nats (GF={native['gf_cols']:3d}) -> "
                f"best_rot@{best_rot['cut_frac']:.2f}={best_rot['gain_nats']:+6.1f} nats (GF={best_rot['gf_cols']:3d}, dL={delta:+6.1f})",
                flush=True,
            )
    null_deltas = [r["delta_perm_nats"] for r in rows if r["category"] == "shuffled_null"]
    null_best = [r["best_rot_gain_nats"] for r in rows if r["category"] == "shuffled_null"]
    print(
        f"  [11-cut shuffled null, n={len(null_deltas)}]: max best_rot_gain={max(null_best):+.2f} nats, max delta_perm={max(null_deltas):+.2f} nats (false merges={sum(1 for x in null_best if x > 0)}/{len(null_best)})",
        flush=True,
    )
    return rows


# ---------------------------------------------------------------------------
# Prototype E: Ancestral-Root MDL Recruitment (True Tree Root vs Extant Baselines,
#              5 Repeated Stratified Splits + Real UniProt Non-RdRp Decoys + Wilcoxon)
# ---------------------------------------------------------------------------
def run_prototype_e():
    print("\n=== PROTOTYPE E: ANCESTRAL-ROOT MDL RECRUITMENT (5 STRATIFIED SPLITS, TRUE ROOT vs EXTANT) ===", flush=True)
    groups = ["birnaviridae", "permutotetraviridae", "insthoviricetes", "dark_clstr295", "amarillovirales"]
    pool_by_group = {}
    for g in groups:
        recs = [(h.split()[0], s.replace("-", "").replace(".", "").upper()) for h, s in read_fa(os.path.join(COHORT_DIR, f"{g}.masked_ref_msa.fasta"))]
        recs = [(sid, u) for sid, u in recs if len(u) >= 350]
        pool_by_group[g] = recs

    # Real UniProt non-Riboviria structural viral protein decoys (constant external negative set)
    uniprot_decoys = [
        ("DECOY_UNIPROT", h.split()[0], s.upper())
        for h, s in read_fa(os.path.join(RAW_DIR, "uniprot_non_rdrp_viral_decoys.fasta"))
    ]
    # Held-out reversed RdRps from Nidovirales (NOT one of the 5 recruitment target families!)
    nido_recs = [(h.split()[0], s.replace("-", "").replace(".", "").upper()) for h, s in read_fa(os.path.join(COHORT_DIR, "nidovirales.masked_ref_msa.fasta"))]
    nido_recs = [(sid, u) for sid, u in nido_recs if len(u) >= 350]

    eval_rows = []
    split_summary_rows = []
    splits = [20261207, 20261208, 20261209, 20261210, 20261211]

    for split_idx, seed in enumerate(splits):
        rng = random.Random(seed)
        root_profiles = {}
        extant_median_profiles = {}
        extant_best3_profiles = {}
        held_out_queries = []

        for g in groups:
            recs = list(pool_by_group[g])
            rng.shuffle(recs)
            n_test = max(2, min(6, len(recs) // 5))
            test_set = recs[:n_test]
            train_set = recs[n_test:]
            for sid, u in test_set:
                held_out_queries.append((g, sid, u))

            # Train SQUINT alignment + ancestral reconstruction on train_set only
            tr_fa = os.path.join(PROTO_DIR, f"rec_s{split_idx}_tr_{g}.fa")
            tr_hnex = os.path.join(PROTO_DIR, f"rec_s{split_idx}_tr_{g}.hnex")
            tr_anc_fa = os.path.join(PROTO_DIR, f"rec_s{split_idx}_tr_{g}.anc.fa")
            tr_anc_json = os.path.join(PROTO_DIR, f"rec_s{split_idx}_tr_{g}.anc.json")
            if not (os.path.exists(tr_anc_fa) and os.path.exists(tr_anc_json)):
                write_fa(tr_fa, train_set)
                subprocess.run(
                    [SQUINT, tr_fa, "--mode", "protein", "-T", THREADS, "--hnex", tr_hnex],
                    capture_output=True, text=True, check=True,
                )
                subprocess.run(
                    [SQUINT, "ancestors", tr_hnex, "--scale", "global-core", "--no-opt-bl", "-o", tr_anc_fa, "-j", tr_anc_json, "-T", THREADS],
                    capture_output=True, text=True, check=True,
                )
            # TRUE TREE ROOT selection via max(descendant_leaves) in anc.json!
            anc_rep = json.load(open(tr_anc_json))[0]
            root_nd = max(anc_rep["nodes"], key=lambda n: len(n["descendant_leaves"]))
            root_label = root_nd["label"]
            anc_map = {h.split()[0]: s.replace("-", "").upper() for h, s in read_fa(tr_anc_fa)}
            # Match exact root label (header in anc.fa may be 'comp0_rootLabel' or 'rootLabel')
            root_seq = anc_map.get(root_label)
            if not root_seq:
                for k, v in anc_map.items():
                    if k.endswith(root_label) or root_label in k:
                        root_seq = v
                        break
            assert root_seq, f"Could not locate true root '{root_label}' in {tr_anc_fa}: keys={list(anc_map.keys())[:5]}"
            root_profiles[g] = [root_seq]

            # Baseline 1: single median-length extant training sequence
            train_sorted = sorted(train_set, key=lambda r: len(r[1]))
            nt = len(train_sorted)
            extant_median_profiles[g] = [train_sorted[nt // 2][1]]
            # Baseline 2: best-of-3 extant training sequences (25th, 50th, 75th length percentiles)
            idxs = sorted(set([max(0, nt // 4), nt // 2, min(nt - 1, (3 * nt) // 4)]))
            extant_best3_profiles[g] = [train_sorted[i][1] for i in idxs]

        # Build 25 decoys per split: 15 real UniProt non-RdRps + 5 held-out reversed Nidovirales + 5 shuffled
        decoys = list(uniprot_decoys)
        rev_cands = rng.sample(nido_recs, min(5, len(nido_recs)))
        for idx, (sid, u) in enumerate(rev_cands):
            decoys.append(("DECOY_REV", f"rev_{split_idx}_{idx}", u[::-1]))
        for idx, (_, _, u) in enumerate(held_out_queries[:5]):
            ch = list(u)
            rng.shuffle(ch)
            decoys.append(("DECOY_SHUF", f"shuf_{split_idx}_{idx}", "".join(ch)))

        from concurrent.futures import ThreadPoolExecutor

        def eval_one_query(args_tuple):
            mode_name, prof_dict, q_idx, true_g, qid, qseq = args_tuple
            scores = {}
            for g, pseqs in prof_dict.items():
                best_g_score = 0.0
                for pi, pseq in enumerate(pseqs):
                    r = pairwise_mdl_gain(pseq, qseq, f"rec2_s{split_idx}_{mode_name}_{q_idx}_{g}_{pi}", threads=1)
                    sc = r["gain_nats"] if r["comps"] == 1 else 0.0
                    if sc > best_g_score:
                        best_g_score = sc
                scores[g] = best_g_score
            return mode_name, q_idx, true_g, qid, scores

        for mode_name, prof_dict in [
            ("ancestral_root", root_profiles),
            ("extant_median_len", extant_median_profiles),
            ("extant_best_of_3", extant_best3_profiles),
        ]:
            tasks = [
                (mode_name, prof_dict, q_idx, true_g, qid, qseq)
                for q_idx, (true_g, qid, qseq) in enumerate(held_out_queries + decoys)
            ]
            with ThreadPoolExecutor(max_workers=8) as ex:
                q_results = list(ex.map(eval_one_query, tasks))

            n_real, n_real_correct, n_real_unassigned = 0, 0, 0
            n_decoy, n_decoy_rejected = 0, 0
            true_gains = []
            for _, _, true_g, qid, scores in q_results:
                best_g = max(scores, key=lambda k: scores[k])
                best_gain = scores[best_g]
                pred_g = best_g if best_gain > 0.0 else "UNASSIGNED"
                is_decoy = true_g.startswith("DECOY")
                if is_decoy:
                    n_decoy += 1
                    if pred_g == "UNASSIGNED":
                        n_decoy_rejected += 1
                else:
                    n_real += 1
                    true_gains.append(scores[true_g])
                    if pred_g == true_g:
                        n_real_correct += 1
                    elif pred_g == "UNASSIGNED":
                        n_real_unassigned += 1
                eval_rows.append({
                    "split": split_idx,
                    "profile_mode": mode_name,
                    "true_group": true_g,
                    "query_id": qid,
                    "predicted_group": pred_g,
                    "best_gain_nats": round(best_gain, 2),
                    "true_group_gain_nats": round(scores.get(true_g, 0.0), 2),
                })
            split_summary_rows.append({
                "split": split_idx,
                "profile_mode": mode_name,
                "n_real": n_real,
                "n_real_correct": n_real_correct,
                "n_real_unassigned": n_real_unassigned,
                "accuracy_pct": round(100.0 * n_real_correct / max(1, n_real), 2),
                "n_decoy": n_decoy,
                "n_decoy_rejected": n_decoy_rejected,
                "decoy_specificity_pct": round(100.0 * n_decoy_rejected / max(1, n_decoy), 2),
                "mean_true_gain_nats": round(float(np.mean(true_gains)), 2),
                "median_true_gain_nats": round(float(np.median(true_gains)), 2),
            })

    # Aggregate 5-split summary + paired Wilcoxon tests on true-group MDL gain
    agg_summary = {}
    for mode_name in ("ancestral_root", "extant_median_len", "extant_best_of_3"):
        sub = [r for r in split_summary_rows if r["profile_mode"] == mode_name]
        real_rows = [r for r in eval_rows if r["profile_mode"] == mode_name and not r["true_group"].startswith("DECOY")]
        accs = [r["accuracy_pct"] for r in sub]
        specs = [r["decoy_specificity_pct"] for r in sub]
        mgains = [r["mean_true_gain_nats"] for r in sub]
        agg_summary[mode_name] = {
            "mean_accuracy_pct": round(float(np.mean(accs)), 2),
            "sd_accuracy_pct": round(float(np.std(accs, ddof=1)), 2),
            "total_real_correct": sum(r["n_real_correct"] for r in sub),
            "total_real": sum(r["n_real"] for r in sub),
            "mean_decoy_spec_pct": round(float(np.mean(specs)), 2),
            "total_decoy_rejected": sum(r["n_decoy_rejected"] for r in sub),
            "total_decoy": sum(r["n_decoy"] for r in sub),
            "mean_true_gain_nats": round(float(np.mean([r["true_group_gain_nats"] for r in real_rows])), 2),
            "sd_split_mean_gain_nats": round(float(np.std(mgains, ddof=1)), 2),
        }
        print(
            f"  [{mode_name:18s}] 5-split Acc={agg_summary[mode_name]['mean_accuracy_pct']:.1f}% +/- {agg_summary[mode_name]['sd_accuracy_pct']:.1f}% "
            f"({agg_summary[mode_name]['total_real_correct']}/{agg_summary[mode_name]['total_real']}) | "
            f"Decoy spec={agg_summary[mode_name]['mean_decoy_spec_pct']:.1f}% ({agg_summary[mode_name]['total_decoy_rejected']}/{agg_summary[mode_name]['total_decoy']}) | "
            f"mean gain={agg_summary[mode_name]['mean_true_gain_nats']:+.1f} nats",
            flush=True,
        )

    # Paired Wilcoxon tests across all held-out queries (pooled 5 splits)
    root_g = [r["true_group_gain_nats"] for r in eval_rows if r["profile_mode"] == "ancestral_root" and not r["true_group"].startswith("DECOY")]
    med_g = [r["true_group_gain_nats"] for r in eval_rows if r["profile_mode"] == "extant_median_len" and not r["true_group"].startswith("DECOY")]
    b3_g = [r["true_group_gain_nats"] for r in eval_rows if r["profile_mode"] == "extant_best_of_3" and not r["true_group"].startswith("DECOY")]
    wilc_vs_med = wilcoxon(root_g, med_g)
    wilc_vs_b3 = wilcoxon(root_g, b3_g)
    agg_summary["wilcoxon_root_vs_median_extant"] = {"stat": float(wilc_vs_med.statistic), "p_value": float(wilc_vs_med.pvalue)}
    agg_summary["wilcoxon_root_vs_best3_extant"] = {"stat": float(wilc_vs_b3.statistic), "p_value": float(wilc_vs_b3.pvalue)}
    print(
        f"  Paired Wilcoxon (true-group MDL gain, n={len(root_g)} queries): "
        f"root vs median_extant p={wilc_vs_med.pvalue:.3e} | root vs best3_extant p={wilc_vs_b3.pvalue:.3e}",
        flush=True,
    )
    return eval_rows, split_summary_rows, agg_summary


def main():
    rows_a = run_prototype_a()
    rows_b = run_prototype_b()
    rows_c = run_prototype_c()
    rows_e, split_e, agg_e = run_prototype_e()

    # Prototype D: Pre-flight first-token whitespace collision & X-padding audit from v2 data/manifest.json
    manifest = json.load(open(os.path.join(REPO_ROOT, "data", "manifest.json")))
    rows_d = [
        {
            "filename": e["filename"],
            "num_records": e["num_records"],
            "num_unique_full_headers": e["num_unique_full_headers"],
            "num_exact_full_duplicates": e["num_records"] - e["num_unique_full_headers"],
            "num_first_token_collisions": e["num_first_token_collisions"],
            "seqs_with_terminal_x": e["seqs_with_terminal_x"],
            "x_fraction_pct": e["x_fraction_pct"],
        }
        for e in manifest["files"]
        if not e["source_path"].startswith("Motif_db/")
    ]

    def write_csv(path, rows):
        if not rows:
            return
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    write_csv(os.path.join(TABLES_DIR, "05a_recursive_split_sweep.csv"), rows_a)
    write_csv(os.path.join(TABLES_DIR, "05b_core_supermatrix_vs_clustalo.csv"), rows_b)
    write_csv(os.path.join(TABLES_DIR, "05c_circular_permutation_probe.csv"), [{k: v for k, v in r.items() if k != "scan_curve"} for r in rows_c])
    write_csv(os.path.join(TABLES_DIR, "05d_preflight_sanitization_audit.csv"), rows_d)
    write_csv(os.path.join(TABLES_DIR, "05e_ancestral_recruitment.csv"), rows_e)
    write_csv(os.path.join(TABLES_DIR, "05e_ancestral_recruitment_splits.csv"), split_e)

    with open(os.path.join(TABLES_DIR, "05_prototypes_all.json"), "w") as f:
        json.dump(
            {
                "prototype_a_recursive_split": rows_a,
                "prototype_b_supermatrix": rows_b,
                "prototype_c_permutation": rows_c,
                "prototype_d_preflight": rows_d,
                "prototype_e_recruitment_splits": split_e,
                "prototype_e_recruitment_summary": agg_e,
            },
            f,
            indent=2,
        )
    print("\nAll 5 upgraded v2 candidate feature prototypes finished and saved!", flush=True)


if __name__ == "__main__":
    main()
