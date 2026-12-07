#!/usr/bin/env python3
"""Evaluate 5 prospective SQUINT feature additions on RdRp-scan data:
  (A) Recursive MDL clade-splitting (`--max-cl-gf-ratio` threshold sweep)
  (B) Relative taxon-coverage filtering (`--min-taxon-frac`) & core supermatrix quality vs ClustalO
  (C) 2-cut circular-permutation MDL probe (synthetic C-A-B positive control + real Birnaviridae vs canonical)
  (D) Pre-flight duplicate-ID & terminal-X audit summary
  (E) Ancestral-root MDL recruitment (`squint recruit` prototype: held-out RdRp classification + decoy rejection)
"""
import csv
import glob
import json
import math
import os
import random
import subprocess
from collections import Counter

from common import (
    COHORT_DIR,
    REPO_ROOT,
    TABLES_DIR,
    WORK_DIR,
    find_squint_bin,
    get_tree_leaves,
    parse_hnex_trees,
    read_fa,
    write_fa,
)

SQUINT = find_squint_bin()
THREADS = os.environ.get("SQUINT_THREADS", "8")
PROTO_DIR = os.path.join(WORK_DIR, "prototypes")
os.makedirs(PROTO_DIR, exist_ok=True)
os.makedirs(TABLES_DIR, exist_ok=True)


def taxon_label(cohort: str, sid: str) -> str:
    if cohort in ("mixed_5groups_blind", "dark_5clusters_blind"):
        return sid.split("|", 1)[0]
    parts = sid.split("_")
    return parts[1] if len(parts) > 1 else sid


# ---------------------------------------------------------------------------
# Prototype A: Recursive MDL clade-splitting threshold sweep (with caching!)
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
    """Return list of (ids, gf, cl)."""
    out = []
    for comp in ledger["components"]:
        cid = comp["component_id"]
        ids = comp["sequence_ids"]
        gf = comp["num_global_fine_cols"]
        cl = comp["num_clade_local_cols"]
        ratio = (cl / max(1, gf)) if gf > 0 else 0.0
        if thresh < 1e8 and len(ids) >= 6 and (ratio > thresh or (gf > 0 and gf < 80)) and depth < 3:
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
    print("=== PROTOTYPE A: RECURSIVE MDL CLADE-SPLITTING THRESHOLD SWEEP ===", flush=True)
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
            tot, pure, singletons, tot_gf = 0, 0, 0, 0
            for ids, gf, _ in sets:
                c = Counter(taxon_label(cohort, s) for s in ids)
                tot += len(ids)
                pure += c.most_common(1)[0][1]
                if len(ids) == 1:
                    singletons += 1
                tot_gf += gf
            purity = 100.0 * pure / max(1, tot)
            th_lbl = "none" if th >= 1e8 else f"{th:.0f}x"
            rows.append({
                "cohort": cohort,
                "cl_gf_threshold": th_lbl,
                "threshold_val": 999.0 if th >= 1e8 else th,
                "num_sets": len(sets),
                "singletons": singletons,
                "purity_pct": round(purity, 2),
                "pure_seqs": pure,
                "total_seqs": tot,
                "total_global_fine_cols": tot_gf,
            })
            if th in (1e9, 10.0, 5.0):
                print(
                    f"  {cohort:22s} [th={th_lbl:4s}]: sets={len(sets):2d} (sing={singletons:2d}) | "
                    f"purity={purity:5.1f}% ({pure}/{tot}) | sum_GF={tot_gf}",
                    flush=True,
                )
    return rows


# ---------------------------------------------------------------------------
# Prototype B: Relative coverage filtering (--min-taxon-frac) & Core MSA quality vs ClustalO
# ---------------------------------------------------------------------------
def col_entropy_bits(col_chars):
    aa = [c for c in col_chars if c not in ("-", ".", "X")]
    if not aa:
        return 0.0
    n = len(aa)
    cnt = Counter(aa)
    return -sum((v / n) * math.log2(v / n) for v in cnt.values())


def msa_quality_metrics(seqs_list, min_cov_frac: float = 0.0):
    if not seqs_list:
        return {"cols": 0, "gap_pct": 0.0, "mean_entropy_bits": 0.0, "mean_occ_pct": 0.0}
    n_seq = len(seqs_list)
    n_col = len(seqs_list[0])
    kept_ent = []
    tot_chars, tot_gaps, sum_occ = 0, 0, 0.0
    for c in range(n_col):
        col = [s[c] for s in seqs_list]
        non_gap = sum(1 for ch in col if ch not in ("-", ".", "X"))
        occ = non_gap / n_seq
        if occ < min_cov_frac or non_gap == 0:
            continue
        tot_chars += n_seq
        tot_gaps += n_seq - non_gap
        sum_occ += occ
        kept_ent.append(col_entropy_bits(col))
    n_kept = len(kept_ent)
    return {
        "cols": n_kept,
        "gap_pct": round(100.0 * tot_gaps / max(1, tot_chars), 2),
        "mean_entropy_bits": round(sum(kept_ent) / max(1, n_kept), 3),
        "mean_occ_pct": round(100.0 * sum_occ / max(1, n_kept), 1),
    }


def run_prototype_b():
    print("\n=== PROTOTYPE B: CORE SUPERMATRIX QUALITY (--min-taxon-frac) vs CLUSTAL-OMEGA ===", flush=True)
    rows = []
    for cohort in ("birnaviridae", "permutotetraviridae", "insthoviricetes", "dark_clstr295", "amarillovirales", "nidovirales"):
        # 1. Reference ClustalO (with terminal X masked as '-')
        ref_recs = read_fa(os.path.join(COHORT_DIR, f"{cohort}.dedup_msa.fasta"))
        ref_seqs = []
        for _, s in ref_recs:
            ch = list(s.upper())
            for i, c in enumerate(ch):
                if c == "-": continue
                if c == "X": ch[i] = "-"
                else: break
            for i in range(len(ch) - 1, -1, -1):
                c = ch[i]
                if c == "-": continue
                if c == "X": ch[i] = "-"
                else: break
            ref_seqs.append("".join(ch))
        n_taxa = len(ref_seqs)
        for min_frac in (0.0, 0.50, 0.75):
            m = msa_quality_metrics(ref_seqs, min_cov_frac=min_frac)
            rows.append({"cohort": cohort, "method": "ClustalO_RdRpScan", "min_taxon_frac": min_frac, **m})

        # 2. SQUINT --scale global-core --drop-private --max-gap-cols 15 concatenated supermatrix
        dir_p = os.path.join(WORK_DIR, f"isl_dir_{cohort}_global-core_dp_g15")
        if not os.path.isdir(dir_p):
            # Generate if not already built by script 04
            hnex = os.path.join(WORK_DIR, f"{cohort}.hnex")
            tsv_p = os.path.join(PROTO_DIR, f"{cohort}_dp_g15.tsv")
            dir_p = os.path.join(PROTO_DIR, f"{cohort}_dp_g15_dir")
            subprocess.run(
                [SQUINT, "islands", hnex, "--scale", "global-core", "--drop-private", "--max-gap-cols", "15", "--min-cols", "10", "--min-taxa", "3", "-o", tsv_p, "--out-dir", dir_p],
                capture_output=True, text=True, check=True,
            )
        all_ids = [h.split()[0] for h, _ in ref_recs]
        concat_by_id = {sid: [] for sid in all_ids}
        for fp in sorted(glob.glob(os.path.join(dir_p, "island_*.fa"))):
            irecs = read_fa(fp)
            if not irecs:
                continue
            ilen = len(irecs[0][1])
            imap = {h.split()[0].split("/")[0]: s.upper() for h, s in irecs}
            for sid in all_ids:
                concat_by_id[sid].append(imap.get(sid, "-" * ilen))
        sq_seqs = ["".join(concat_by_id[sid]) for sid in all_ids]
        for min_frac in (0.0, 0.50, 0.75):
            m = msa_quality_metrics(sq_seqs, min_cov_frac=min_frac)
            rows.append({"cohort": cohort, "method": "SQUINT_islands_drop_private", "min_taxon_frac": min_frac, **m})

        # Print 0.50 comparison
        c50 = [r for r in rows if r["cohort"] == cohort and r["method"] == "ClustalO_RdRpScan" and r["min_taxon_frac"] == 0.50][0]
        s50 = [r for r in rows if r["cohort"] == cohort and r["method"] == "SQUINT_islands_drop_private" and r["min_taxon_frac"] == 0.50][0]
        print(
            f"  {cohort:20s} (>=50% occ): ClustalO {c50['cols']:4d} cols, gap={c50['gap_pct']:4.1f}%, H={c50['mean_entropy_bits']:.2f}b | "
            f"SQUINT {s50['cols']:4d} cols, gap={s50['gap_pct']:4.1f}%, H={s50['mean_entropy_bits']:.2f}b",
            flush=True,
        )
    return rows


# ---------------------------------------------------------------------------
# Prototype C: 2-Cut Circular-Permutation MDL Probe (`--allow-permutations`)
# ---------------------------------------------------------------------------
def pairwise_mdl_gain(seq_a: str, seq_b: str, tag: str) -> dict:
    fa = os.path.join(PROTO_DIR, f"pair_{tag}.fa")
    jout = os.path.join(PROTO_DIR, f"pair_{tag}.json")
    write_fa(fa, [("A", seq_a), ("B", seq_b)])
    subprocess.run(
        [SQUINT, fa, "--mode", "protein", "-T", "4", "-j", jout],
        capture_output=True, text=True, check=True,
    )
    j = json.load(open(jout))
    return {
        "comps": j["num_homology_components"],
        "gain_nats": round(j["net_cohort_gain_nats"], 2),
        "gf_cols": sum(c["num_global_fine_cols"] for c in j["components"]),
    }


def run_prototype_c():
    print("\n=== PROTOTYPE C: 2-CUT CIRCULAR-PERMUTATION MDL PROBE ===", flush=True)
    rows = []
    # Load representative sequences
    def get_clean(name):
        return [(h.split()[0], s.replace("-", "").replace(".", "").upper().strip("X")) for h, s in read_fa(os.path.join(COHORT_DIR, f"{name}.dedup_msa.fasta"))]

    birna = get_clean("birnaviridae")
    permu = get_clean("permutotetraviridae")
    amari = get_clean("amarillovirales")
    insth = get_clean("insthoviricetes")
    reov = get_clean("reovirales")

    # 1. Synthetic circular-permutation positive controls: take genuine homologous pairs from
    #    (a) Insthoviricetes, (b) Amarillovirales, (c) Birnaviridae, permute seq B at 45% cutpoint,
    #    and run a blind 9-cut cyclic scan (k = 0%, 10%, ..., 90%)!
    test_cases = [
        ("synth_perm_birna_pair", birna[0][1], birna[1][1][int(0.45 * len(birna[1][1])):] + birna[1][1][:int(0.45 * len(birna[1][1]))], "Synthetic C-A-B permutation (Birnaviridae homologs)"),
        ("synth_perm_instho_pair", insth[0][1], insth[1][1][int(0.45 * len(insth[1][1])):] + insth[1][1][:int(0.45 * len(insth[1][1]))], "Synthetic C-A-B permutation (Insthoviricetes homologs)"),
        ("synth_perm_amari_pair", amari[5][1], amari[6][1][int(0.45 * len(amari[6][1])):] + amari[6][1][:int(0.45 * len(amari[6][1]))], "Synthetic C-A-B permutation (Amarillovirales homologs)"),
        ("real_birna_vs_permu", birna[0][1], permu[0][1], "Real cross-family C-A-B (Birnaviridae vs Permutotetraviridae)"),
        ("real_birna_vs_amari", birna[0][1], amari[5][1], "Real cross-phylum C-A-B vs A-B-C (Birnaviridae vs Amarillovirales)"),
        ("real_birna_vs_reov", birna[0][1], reov[1][1], "Real cross-family dsRNA C-A-B vs A-B-C (Birnaviridae vs Reovirales)"),
    ]

    for case_id, sa, sb, desc in test_cases:
        native = pairwise_mdl_gain(sa, sb, f"{case_id}_k0")
        best_rot = {"cut_frac": 0.0, **native}
        curve = []
        for pct in range(0, 100, 10):
            k = int(pct / 100.0 * len(sb))
            sb_rot = sb[k:] + sb[:k]
            r = native if pct == 0 else pairwise_mdl_gain(sa, sb_rot, f"{case_id}_k{pct}")
            curve.append({"cut_pct": pct, **r})
            if r["gain_nats"] > best_rot["gain_nats"]:
                best_rot = {"cut_frac": pct / 100.0, **r}
        delta = round(best_rot["gain_nats"] - native["gain_nats"], 2)
        rec = {
            "case_id": case_id,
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
        print(
            f"  {case_id:24s}: native={native['gain_nats']:+6.1f} nats (GF={native['gf_cols']:3d}) -> "
            f"best_rot@{best_rot['cut_frac']:.1f}={best_rot['gain_nats']:+6.1f} nats (GF={best_rot['gf_cols']:3d}, dL={delta:+6.1f})",
            flush=True,
        )
    return rows


# ---------------------------------------------------------------------------
# Prototype E: Ancestral-Root MDL Recruitment (`squint recruit`)
# ---------------------------------------------------------------------------
def run_prototype_e():
    print("\n=== PROTOTYPE E: ANCESTRAL-ROOT MDL RECRUITMENT (`squint recruit`) ===", flush=True)
    rng = random.Random(20261207)
    groups = ["birnaviridae", "permutotetraviridae", "insthoviricetes", "dark_clstr295", "amarillovirales"]
    root_profiles = {}
    medoid_profiles = {}
    held_out_queries = []

    for g in groups:
        recs = [(h.split()[0], s.replace("-", "").replace(".", "").upper().strip("X")) for h, s in read_fa(os.path.join(COHORT_DIR, f"{g}.dedup_msa.fasta"))]
        # Keep sequences >= 350 aa so training set & held-out represent full RdRp cores
        recs = [(sid, u) for sid, u in recs if len(u) >= 350]
        rng.shuffle(recs)
        n_test = max(2, min(6, len(recs) // 5))
        test_set = recs[:n_test]
        train_set = recs[n_test:]
        for sid, u in test_set:
            held_out_queries.append((g, sid, u))

        # Train SQUINT alignment + ancestral root sequence on train_set only!
        tr_fa = os.path.join(PROTO_DIR, f"recruit_tr_{g}.fa")
        tr_hnex = os.path.join(PROTO_DIR, f"recruit_tr_{g}.hnex")
        tr_anc_fa = os.path.join(PROTO_DIR, f"recruit_tr_{g}.anc.fa")
        write_fa(tr_fa, train_set)
        subprocess.run(
            [SQUINT, tr_fa, "--mode", "protein", "-T", THREADS, "--hnex", tr_hnex],
            capture_output=True, text=True, check=True,
        )
        subprocess.run(
            [SQUINT, "ancestors", tr_hnex, "--scale", "global-core", "--no-opt-bl", "-o", tr_anc_fa, "-T", THREADS],
            capture_output=True, text=True, check=True,
        )
        anc_recs = read_fa(tr_anc_fa)
        # Pick the root node (the last/largest internal node, or first sequence whose header has max leaves / largest ungapped core)
        best_anc = max(anc_recs, key=lambda r: len(r[1].replace("-", "")))
        root_seq = best_anc[1].replace("-", "").upper()
        root_profiles[g] = root_seq
        # Extant representative: median-length training sequence
        train_sorted = sorted(train_set, key=lambda r: len(r[1]))
        medoid_profiles[g] = train_sorted[len(train_sorted) // 2][1]
        print(f"  Trained {g:20s}: train={len(train_set):2d}, test={len(test_set)} | root_core={len(root_seq)}aa, extant_rep={len(medoid_profiles[g])}aa", flush=True)

    # Add 10 decoys (5 reversed + 5 shuffled from held-out queries)
    decoys = []
    for idx, (g, sid, u) in enumerate(held_out_queries[:5]):
        decoys.append(("DECOY", f"rev_{idx}", u[::-1]))
        ch = list(u)
        rng.shuffle(ch)
        decoys.append(("DECOY", f"shuf_{idx}", "".join(ch)))

    eval_rows = []
    for mode_name, prof_dict in [("ancestral_root", root_profiles), ("extant_rep", medoid_profiles)]:
        n_real, n_real_correct, n_real_unassigned = 0, 0, 0
        n_decoy, n_decoy_rejected = 0, 0
        true_gains = []
        for true_g, qid, qseq in held_out_queries + decoys:
            scores = {}
            for g, pseq in prof_dict.items():
                r = pairwise_mdl_gain(pseq, qseq, f"rec_{mode_name}_{qid[:12]}_{g[:5]}")
                scores[g] = r["gain_nats"] if r["comps"] == 1 else 0.0
            best_g = max(scores, key=lambda k: scores[k])
            best_gain = scores[best_g]
            pred_g = best_g if best_gain > 0.0 else "UNASSIGNED"
            if true_g == "DECOY":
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
                "profile_mode": mode_name,
                "true_group": true_g,
                "query_id": qid,
                "predicted_group": pred_g,
                "best_gain_nats": round(best_gain, 2),
                "true_group_gain_nats": round(scores.get(true_g, 0.0), 2),
            })
        acc = 100.0 * n_real_correct / max(1, n_real)
        spec = 100.0 * n_decoy_rejected / max(1, n_decoy)
        mgain = sum(true_gains) / max(1, len(true_gains))
        print(
            f"  [{mode_name:14s}] Held-out acc={n_real_correct}/{n_real} ({acc:.1f}%, unassigned={n_real_unassigned}) | "
            f"Decoy specificity={n_decoy_rejected}/{n_decoy} ({spec:.1f}%) | mean true-group gain={mgain:+.1f} nats",
            flush=True,
        )
    return eval_rows


def main():
    rows_a = run_prototype_a()
    rows_b = run_prototype_b()
    rows_c = run_prototype_c()
    rows_e = run_prototype_e()

    # Prototype D: Duplicate-ID & X-padding pre-flight audit from data/manifest.json
    manifest = json.load(open(os.path.join(REPO_ROOT, "data", "manifest.json")))
    rows_d = [
        {
            "filename": e["filename"],
            "num_records": e["num_records"],
            "num_unique_ids": e["num_unique_ids"],
            "num_duplicate_ids": e["num_duplicate_ids"],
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

    with open(os.path.join(TABLES_DIR, "05_prototypes_all.json"), "w") as f:
        json.dump(
            {
                "prototype_a_recursive_split": rows_a,
                "prototype_b_supermatrix": rows_b,
                "prototype_c_permutation": rows_c,
                "prototype_d_preflight": rows_d,
                "prototype_e_recruitment": rows_e,
            },
            f,
            indent=2,
        )
    print("\nAll 5 candidate feature prototypes finished and saved!", flush=True)


if __name__ == "__main__":
    main()
