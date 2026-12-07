#!/usr/bin/env python3
"""Run v2 scale-aware marginal ASR (`squint ancestors`), Coarse Horizon Bubble
biophysical analysis with clade-label permutation null, and a simulated
known-ancestor RdRp ASR benchmark (ground-truth accuracy + posterior calibration).

Run via:
  uv run --offline --with numpy --with scipy python3 scripts/03_run_ancestors_and_bubbles.py
"""
import csv
import json
import math
import os
import random
import subprocess
import time
from collections import Counter, defaultdict

import numpy as np
from scipy.linalg import expm
from scipy.stats import wilcoxon

from common import (
    TABLES_DIR,
    WORK_DIR,
    col_entropy_bits,
    find_squint_bin,
    get_tree_leaves,
    load_motif_db,
    match_seq_to_motif_acc,
    parse_hnex_trees,
    write_fa,
)

SQUINT = find_squint_bin()
THREADS = os.environ.get("SQUINT_THREADS", "8")
os.makedirs(TABLES_DIR, exist_ok=True)
SIM_DIR = os.path.join(WORK_DIR, "sim_asr")
os.makedirs(SIM_DIR, exist_ok=True)

# Kyte-Doolittle hydropathy and physiological net charge (pH 7.4) for bubble permutation null
KD_HYDRO = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}
NET_CHARGE = {
    "K": 1.0, "R": 1.0, "H": 0.1, "D": -1.0, "E": -1.0,
}

AA20 = "ARNDCQEGHILKMFPSTWYV"
# Empirical LG stationary frequencies (Le & Gascuel 2008)
LG_PI = np.array([
    0.079066, 0.055941, 0.041977, 0.053052, 0.012937,
    0.040767, 0.071586, 0.057337, 0.022355, 0.062157,
    0.099081, 0.064600, 0.022951, 0.042302, 0.044040,
    0.061197, 0.053287, 0.012066, 0.034155, 0.069147,
], dtype=float)
LG_PI /= LG_PI.sum()

# Symmetric BLOSUM62 score matrix in AA20 order (independent empirical protein exchangeability)
BLOSUM62 = np.array([
    [ 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0],
    [-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3],
    [-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3],
    [-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3],
    [ 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1],
    [-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2],
    [-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2],
    [ 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3],
    [-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3],
    [-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3],
    [-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1],
    [-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2],
    [-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1],
    [-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1],
    [-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2],
    [ 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2],
    [ 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0],
    [-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3],
    [-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1],
    [ 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4],
], dtype=float)


def build_reversible_q() -> np.ndarray:
    """Build a time-reversible empirical protein rate matrix normalized to 1.0 sub/site/unit time."""
    S = np.exp(BLOSUM62 / 2.2)
    np.fill_diagonal(S, 0.0)
    Q = S * LG_PI[None, :]
    np.fill_diagonal(Q, -Q.sum(axis=1))
    rate = -np.sum(LG_PI * np.diag(Q))
    return Q / rate


def run_ancestors(hnex: str, prefix: str, no_opt_bl: bool = False):
    suf = "noopt" if no_opt_bl else "ml"
    out_fa = f"{prefix}.anc_{suf}.fa"
    out_tsv = f"{prefix}.anc_{suf}.tsv"
    out_json = f"{prefix}.anc_{suf}.json"
    cmd = [
        SQUINT, "ancestors", hnex,
        "-o", out_fa,
        "--profiles", out_tsv,
        "-j", out_json,
        "-T", THREADS,
    ]
    if no_opt_bl:
        cmd.append("--no-opt-bl")
    t0 = time.perf_counter()
    subprocess.run(cmd, capture_output=True, text=True, check=True)
    dt = time.perf_counter() - t0
    return dt, json.load(open(out_json)), out_tsv


def locate_motif_cols(ledger_path: str, motif_files: list):
    """Map 1-based alignment site index (col_0based + 1) -> motif tag and compute per-column occupancy & entropy."""
    motifs, _ = load_motif_db(motif_files)
    j = json.load(open(ledger_path))
    comp = j["components"][0]
    aln = {pair[0]: pair[1] for pair in comp["aligned_fasta"]}
    seqs = list(aln.values())
    n_seq = len(seqs)
    n_col = len(seqs[0]) if seqs else 0

    # Per 1-based site occupancy & Miller-Madow entropy
    site_meta = {}
    for c0 in range(n_col):
        col = [s[c0] for s in seqs]
        non_gap = sum(1 for ch in col if ch not in ("-", ".", "X"))
        site_meta[c0 + 1] = {
            "occ": non_gap / max(1, n_seq),
            "H_bits": col_entropy_bits(col, miller_madow=True),
        }

    col_votes = {mt: Counter() for mt in ("Amotif", "Bmotif", "Cmotif")}
    for sid, aseq in aln.items():
        macc = match_seq_to_motif_acc(sid, motifs)
        if not macc:
            continue
        ungapped, cols_1based = [], []
        for ci, ch in enumerate(aseq):
            if ch != "-":
                ungapped.append(ch)
                cols_1based.append(ci + 1)  # STRICT 1-based Site coordinate matching `squint ancestors --profiles`!
        u_str = "".join(ungapped)
        for mt in ("Amotif", "Bmotif", "Cmotif"):
            mseq = motifs[macc].get(mt, "")
            if len(mseq) < 3:
                continue
            pos = u_str.find(mseq)
            if pos >= 0:
                for s1 in cols_1based[pos : pos + len(mseq)]:
                    col_votes[mt][s1] += 1

    site1_to_motif = {}
    motif_sites_1based = {}
    for mt in ("Amotif", "Bmotif", "Cmotif"):
        if not col_votes[mt]:
            continue
        mx = col_votes[mt].most_common(1)[0][1]
        thresh = max(2, int(0.3 * mx))
        chosen = sorted(s1 for s1, cnt in col_votes[mt].items() if cnt >= thresh)
        for s1 in chosen:
            site1_to_motif[s1] = mt
        if chosen:
            motif_sites_1based[mt] = chosen
    return site1_to_motif, motif_sites_1based, site_meta


def match_nonmotif_control_sites(motif_sites_set: set, global_fine_sites_set: set, site_meta: dict) -> set:
    """1-to-1 greedy nearest-neighbor match of each Motif A/B/C site to a non-motif GlobalFine site
    with closest (occupancy, Miller-Madow entropy) to control for raw conservation/occupancy."""
    candidates = sorted(global_fine_sites_set - motif_sites_set)
    used = set()
    matched = set()
    for ms in sorted(motif_sites_set):
        if ms not in site_meta:
            continue
        m_occ = site_meta[ms]["occ"]
        m_h = site_meta[ms]["H_bits"]
        best_c, best_d = None, 1e9
        for c in candidates:
            if c in used or c not in site_meta:
                continue
            # Standardized distance: 0.1 occ ~ 0.4 bits entropy
            d = abs(site_meta[c]["occ"] - m_occ) * 4.0 + abs(site_meta[c]["H_bits"] - m_h)
            if d < best_d:
                best_d = d
                best_c = c
        if best_c is not None:
            used.add(best_c)
            matched.add(best_c)
    return matched


# ---------------------------------------------------------------------------
# Part 1: Empirical RdRp-scan ASR (Bug 1 Fixed + AIC/BIC + Matched Control)
# ---------------------------------------------------------------------------
def run_empirical_asr():
    asr_cohorts = [
        ("birnaviridae", ["Birnaviridae.RdRp_motifs.fasta"]),
        ("permutotetraviridae", []),
        ("insthoviricetes", ["Insthoviricetes.RdRp_motifs.fasta"]),
        ("dark_clstr295", []),
    ]
    asr_summary = []
    asr_site_stats = []
    print("=== 1. EMPIRICAL SCALE-AWARE MARGINAL ASR (`squint ancestors`, v2 1-BASED FIX) ===", flush=True)
    for name, mfiles in asr_cohorts:
        hnex = os.path.join(WORK_DIR, f"{name}.hnex")
        prefix = os.path.join(WORK_DIR, name)
        dt_ml, rep_ml_list, tsv_ml = run_ancestors(hnex, prefix, no_opt_bl=False)
        dt_no, rep_no_list, _ = run_ancestors(hnex, prefix, no_opt_bl=True)
        rep_ml = rep_ml_list[0]
        rep_no = rep_no_list[0]
        delta_lnl = rep_ml["log_likelihood"] - rep_no["log_likelihood"]

        ledger = json.load(open(os.path.join(WORK_DIR, f"{name}.ledger.json")))
        n_taxa = len(ledger["components"][0]["sequence_ids"])
        # Number of free branch-length parameters in unrooted/rooted ML optimization: 2n - 3 (or 2n - 2 rooted)
        k_params = max(1, 2 * n_taxa - 3)

        site1_to_motif, motif_sites_1based, site_meta = (
            locate_motif_cols(os.path.join(WORK_DIR, f"{name}.ledger.json"), mfiles)
            if mfiles
            else ({}, {}, {})
        )

        root_nd = max(rep_ml["nodes"], key=lambda n: len(n["descendant_leaves"]))
        root_label = root_nd["label"]

        # First pass: read TSV, identify exact GlobalFine sites & root states
        parsed_rows = []
        gf_sites_seen = set()
        all_sites_seen = set()
        root_state_by_site = {}
        root_pmax_by_site = {}
        with open(tsv_ml) as f:
            hdr = f.readline().strip().split("\t")
            i_node = hdr.index("Node")
            i_site = hdr.index("Site")
            i_scale = hdr.index("Scale")
            i_state = hdr.index("State")
            i_pmax = hdr.index("p_max")
            i_h = hdr.index("H_bits")
            for line in f:
                parts = line.rstrip("\n").split("\t")
                if len(parts) <= i_h:
                    continue
                nd = parts[i_node]
                site = int(parts[i_site])
                sc = parts[i_scale]
                st = parts[i_state]
                pm = float(parts[i_pmax])
                hb = float(parts[i_h])
                all_sites_seen.add(site)
                if sc == "GlobalFine":
                    gf_sites_seen.add(site)
                if nd == root_label:
                    root_state_by_site[site] = st
                    root_pmax_by_site[site] = pm
                parsed_rows.append((site, sc, pm, hb))

        # Verify 1-based coordinate alignment: sites in TSV start at >=1
        min_site = min(all_sites_seen) if all_sites_seen else 0
        assert min_site >= 1, f"Expected 1-based Site in {tsv_ml}, got min={min_site}"

        n_scored_sites = len(all_sites_seen)
        # Delta AIC / Delta BIC for ML branch-length optimization vs fixed guide-tree lengths
        delta_aic = 2.0 * k_params - 2.0 * delta_lnl
        delta_bic = k_params * math.log(max(2, n_scored_sites)) - 2.0 * delta_lnl

        # Build conservation/occupancy-matched non-motif GlobalFine control
        motif_gf_sites = set(site1_to_motif.keys()) & gf_sites_seen
        matched_ctrl_sites = (
            match_nonmotif_control_sites(motif_gf_sites, gf_sites_seen, site_meta)
            if motif_gf_sites
            else set()
        )

        buckets = {
            "Motif_ABC": {"p": [], "h": []},
            "GlobalFine_matched_ctrl": {"p": [], "h": []},
            "GlobalFine_nonMotif": {"p": [], "h": []},
            "CladeLocalFine": {"p": [], "h": []},
        }
        for site, sc, pm, hb in parsed_rows:
            if site in site1_to_motif and sc == "GlobalFine":
                buckets["Motif_ABC"]["p"].append(pm)
                buckets["Motif_ABC"]["h"].append(hb)
            elif sc == "GlobalFine":
                buckets["GlobalFine_nonMotif"]["p"].append(pm)
                buckets["GlobalFine_nonMotif"]["h"].append(hb)
                if site in matched_ctrl_sites:
                    buckets["GlobalFine_matched_ctrl"]["p"].append(pm)
                    buckets["GlobalFine_matched_ctrl"]["h"].append(hb)
            elif sc == "CladeLocalFine":
                buckets["CladeLocalFine"]["p"].append(pm)
                buckets["CladeLocalFine"]["h"].append(hb)

        # Extract reconstructed root motif strings using STRICT 1-based site indices (zero offset guesswork!)
        root_motifs = {}
        for mt, sites1 in motif_sites_1based.items():
            seq_str = "".join(root_state_by_site.get(s1, "-") for s1 in sites1)
            p_vals = [root_pmax_by_site[s1] for s1 in sites1 if s1 in root_pmax_by_site]
            root_motifs[mt] = {
                "reconstructed_root_seq": seq_str,
                "mean_root_pmax": round(sum(p_vals) / max(1, len(p_vals)), 4),
                "sites_1based": sites1,
            }

        # Sanity assertions for canonical RdRp catalytic motifs (Bug 1 regression guard!)
        if name == "birnaviridae":
            assert root_motifs["Cmotif"]["reconstructed_root_seq"] == "ADN", (
                f"Expected Birnaviridae root Motif C == 'ADN', got {root_motifs['Cmotif']}"
            )
            assert root_motifs["Amotif"]["reconstructed_root_seq"] == "SLDLEKGEAN", (
                f"Expected Birnaviridae root Motif A == 'SLDLEKGEAN', got {root_motifs['Amotif']}"
            )
        if name == "insthoviricetes":
            assert root_motifs["Cmotif"]["reconstructed_root_seq"] == "SDD", (
                f"Expected Insthoviricetes root Motif C == 'SDD', got {root_motifs['Cmotif']}"
            )

        # Summary conservation stats of motif vs matched control
        ctrl_balance = {}
        if motif_gf_sites and matched_ctrl_sites:
            ctrl_balance = {
                "n_motif_sites": len(motif_gf_sites),
                "n_ctrl_sites": len(matched_ctrl_sites),
                "motif_mean_occ": round(float(np.mean([site_meta[s]["occ"] for s in motif_gf_sites])), 4),
                "ctrl_mean_occ": round(float(np.mean([site_meta[s]["occ"] for s in matched_ctrl_sites])), 4),
                "motif_mean_col_H": round(float(np.mean([site_meta[s]["H_bits"] for s in motif_gf_sites])), 4),
                "ctrl_mean_col_H": round(float(np.mean([site_meta[s]["H_bits"] for s in matched_ctrl_sites])), 4),
            }

        row = {
            "cohort": name,
            "num_taxa": n_taxa,
            "num_internal_nodes": len(rep_ml["nodes"]),
            "num_scored_sites": n_scored_sites,
            "k_branch_params": k_params,
            "root_label": root_label,
            "runtime_ml_s": round(dt_ml, 3),
            "runtime_noopt_s": round(dt_no, 3),
            "lnL_noopt": round(rep_no["log_likelihood"], 2),
            "lnL_ml": round(rep_ml["log_likelihood"], 2),
            "delta_lnL": round(delta_lnl, 2),
            "delta_AIC": round(delta_aic, 2),
            "delta_BIC": round(delta_bic, 2),
            "tree_length_noopt": round(rep_no["tree_length"], 3),
            "tree_length_ml": round(rep_ml["tree_length"], 3),
            "root_motifs": root_motifs,
            "control_balance": ctrl_balance,
        }
        asr_summary.append(row)
        print(
            f"  {name:20s}: ML={dt_ml:5.2f}s | lnL {row['lnL_noopt']:.1f} -> {row['lnL_ml']:.1f} "
            f"(dlnL={delta_lnl:+.1f}, dBIC={delta_bic:+.1f}) | TL {row['tree_length_noopt']:.2f} -> {row['tree_length_ml']:.2f}",
            flush=True,
        )
        for bname, vals in buckets.items():
            if not vals["p"]:
                continue
            mp = sum(vals["p"]) / len(vals["p"])
            mh = sum(vals["h"]) / len(vals["h"])
            asr_site_stats.append({
                "cohort": name,
                "site_category": bname,
                "num_node_sites": len(vals["p"]),
                "mean_p_max": round(mp, 4),
                "mean_H_bits": round(mh, 4),
            })
            print(f"    {bname:24s}: n={len(vals['p']):5d} | mean p_max={mp:.3f} | mean H={mh:.3f} bits", flush=True)
        for mt, info in root_motifs.items():
            print(f"    Root {mt}: '{info['reconstructed_root_seq']}' (mean p_max={info['mean_root_pmax']:.3f})", flush=True)
        if ctrl_balance:
            print(f"    Matched-ctrl balance: {ctrl_balance}", flush=True)
    return asr_summary, asr_site_stats


# ---------------------------------------------------------------------------
# Part 2: Coarse Horizon Bubbles + Clade-Label Permutation Null
# ---------------------------------------------------------------------------
def mean_hydro_charge(seqs):
    hs, cs = [], []
    for s in seqs:
        aa = [ch for ch in s if ch in KD_HYDRO]
        if aa:
            hs.append(sum(KD_HYDRO[ch] for ch in aa) / len(aa))
            cs.append(sum(NET_CHARGE.get(ch, 0.0) for ch in aa) / len(aa))
    if not hs:
        return 0.0, 0.0
    return float(np.mean(hs)), float(np.mean(cs))


def run_horizon_bubbles():
    print("\n=== 2. COARSE HORIZON BUBBLES + CLADE-LABEL PERMUTATION NULL ===", flush=True)
    rng = random.Random(20261207)
    bubble_rows = []
    bubble_summary = []

    for name in [
        "birnaviridae", "permutotetraviridae", "insthoviricetes", "dark_clstr295",
        "amarillovirales", "nidovirales", "reovirales",
        "duplornaviricota", "negarnaviricota", "kitrinoviricota",
    ]:
        jp = os.path.join(WORK_DIR, f"{name}.ledger.json")
        hp = os.path.join(WORK_DIR, f"{name}.hnex")
        if not os.path.exists(jp):
            continue
        j = json.load(open(jp))
        trees = parse_hnex_trees(hp) if os.path.exists(hp) else {}

        hbs = []
        class_counts = Counter()
        obs_dh_list, null_dh_list = [], []
        obs_dc_list, null_dc_list = [], []

        for comp in j["components"]:
            cid = comp["component_id"]
            aln = {pair[0]: pair[1] for pair in comp["aligned_fasta"]}
            # Precompute ungapped prefix sums of hydropathy & charge for O(1) window queries!
            ungapped_stats = []
            for sq in aln.values():
                u = [ch for ch in sq if ch in KD_HYDRO]
                if not u:
                    continue
                h_pref = [0.0]
                c_pref = [0.0]
                sh, sc = 0.0, 0.0
                for ch in u:
                    sh += KD_HYDRO[ch]
                    sc += NET_CHARGE.get(ch, 0.0)
                    h_pref.append(sh)
                    c_pref.append(sc)
                ungapped_stats.append((len(u), h_pref, c_pref))
            n_pool = len(ungapped_stats)

            for hb in comp["horizon_bubbles"]:
                cls = hb.get("dominant_biophys_class") or "unclassified"
                class_counts[cls] += 1
                hbs.append(hb)
                bubble_rows.append({
                    "cohort": name,
                    "comp_id": cid,
                    "merge_step": hb["tree_merge_step"],
                    "left_clade_size": hb["left_clade_size"],
                    "right_clade_size": hb["right_clade_size"],
                    "left_col_span": hb["left_col_span"],
                    "right_col_span": hb["right_col_span"],
                    "macro_prime_nats": round(hb["macro_biophys_gain_nats"], 3),
                    "delta_hydropathy": round(hb["delta_hydropathy"], 4),
                    "delta_charge": round(hb["delta_charge"], 4),
                    "dominant_class": cls,
                })

                # Empirical length-matched non-homologous window null (30 draws per bubble, O(1) per sequence!)
                l_span = max(3, int(hb["left_col_span"]))
                r_span = max(3, int(hb["right_col_span"]))
                n_l = max(1, min(n_pool, int(hb["left_clade_size"])))
                n_r = max(1, min(n_pool, int(hb["right_clade_size"])))
                obs_dh = abs(hb["delta_hydropathy"])
                obs_dc = abs(hb["delta_charge"])
                obs_dh_list.append(obs_dh)
                obs_dc_list.append(obs_dc)

                dhs, dcs = [], []
                k_draw = min(n_pool, n_l + n_r)
                for _ in range(30):
                    idxs = rng.sample(range(n_pool), k_draw)
                    hl_sum, cl_sum, nl_ok = 0.0, 0.0, 0
                    for ii in idxs[:n_l]:
                        ulen, hp, cp = ungapped_stats[ii]
                        w = min(l_span, ulen)
                        st = rng.randint(0, ulen - w)
                        hl_sum += (hp[st + w] - hp[st]) / w
                        cl_sum += (cp[st + w] - cp[st]) / w
                        nl_ok += 1
                    r_idxs = idxs[n_l:] if len(idxs) > n_l else idxs[:n_r]
                    hr_sum, cr_sum, nr_ok = 0.0, 0.0, 0
                    for ii in r_idxs:
                        ulen, hp, cp = ungapped_stats[ii]
                        w = min(r_span, ulen)
                        st = rng.randint(0, ulen - w)
                        hr_sum += (hp[st + w] - hp[st]) / w
                        cr_sum += (cp[st + w] - cp[st]) / w
                        nr_ok += 1
                    hl = hl_sum / max(1, nl_ok)
                    cl = cl_sum / max(1, nl_ok)
                    hr = hr_sum / max(1, nr_ok)
                    cr = cr_sum / max(1, nr_ok)
                    dhs.append(abs(hl - hr))
                    dcs.append(abs(cl - cr))
                null_dh_list.append(float(np.mean(dhs)))
                null_dc_list.append(float(np.mean(dcs)))

        pos_gain = [h["macro_biophys_gain_nats"] for h in hbs if h["macro_biophys_gain_nats"] > 0]
        mean_gain = sum(h["macro_biophys_gain_nats"] for h in hbs) / max(1, len(hbs))
        max_gain = max((h["macro_biophys_gain_nats"] for h in hbs), default=0.0)
        mean_dh = float(np.mean(obs_dh_list)) if obs_dh_list else 0.0
        null_dh = float(np.mean(null_dh_list)) if null_dh_list else 0.0
        mean_dc = float(np.mean(obs_dc_list)) if obs_dc_list else 0.0
        null_dc = float(np.mean(null_dc_list)) if null_dc_list else 0.0

        # Paired Wilcoxon test: biophysical conservation (|d|_obs < |d|_null, one-sided less)
        p_dh_less = 1.0
        p_dc_less = 1.0
        if len(obs_dh_list) >= 10:
            try:
                _, p_dh_less = wilcoxon(obs_dh_list, null_dh_list, alternative="less")
                _, p_dc_less = wilcoxon(obs_dc_list, null_dc_list, alternative="less")
            except Exception:
                pass

        bubble_summary.append({
            "cohort": name,
            "num_bubbles": len(hbs),
            "pct_positive_macro_prime": round(100.0 * len(pos_gain) / max(1, len(hbs)), 1),
            "mean_macro_prime_nats": round(mean_gain, 2),
            "max_macro_prime_nats": round(max_gain, 2),
            "mean_abs_dHydro": round(mean_dh, 3),
            "null_abs_dHydro": round(null_dh, 3),
            "dHydro_ratio_to_null": round(mean_dh / max(1e-6, null_dh), 2),
            "wilcoxon_p_dHydro_conserved": float(f"{p_dh_less:.3e}"),
            "mean_abs_dCharge": round(mean_dc, 3),
            "null_abs_dCharge": round(null_dc, 3),
            "dCharge_ratio_to_null": round(mean_dc / max(1e-6, null_dc), 2),
            "wilcoxon_p_dCharge_conserved": float(f"{p_dc_less:.3e}"),
            "top_class": class_counts.most_common(1)[0][0] if class_counts else "none",
            "class_counts_json": json.dumps(dict(class_counts)),
        })
        print(
            f"  {name:20s}: {len(hbs):4d} bubbles | +MP={100*len(pos_gain)/max(1,len(hbs)):4.1f}% | "
            f"mean={mean_gain:+5.2f} nats | |dH|={mean_dh:.2f} vs null {null_dh:.2f} ({mean_dh/max(1e-6,null_dh):.2f}x, p_cons={p_dh_less:.1e}) | "
            f"|dC|={mean_dc:.3f} vs null {null_dc:.3f} ({mean_dc/max(1e-6,null_dc):.2f}x, p_cons={p_dc_less:.1e})",
            flush=True,
        )
    return bubble_summary, bubble_rows


# ---------------------------------------------------------------------------
# Part 3: NEW Simulated Known-Ancestor RdRp ASR Benchmark (Ground Truth!)
# ---------------------------------------------------------------------------
def simulate_rdrp_evolution(tree_scale: float, seed: int):
    """Simulate a 16-taxon rooted RdRp-like protein family with:
      - Canonical Motif A (10 aa), Motif B (18 aa), Motif C (3 aa) at rate 0.12x (no indels)
      - Conserved palm core (209 aa) at rate 0.75x (rare small indels)
      - Divergent finger/thumb/loop blocks (180 aa) at rate 2.6x + clade-specific indels
    Returns:
      - leaf_seqs: dict[taxon -> ungapped str]
      - leaf_site_ids: dict[taxon -> list[int]] (exact ancestral homologous site ID for each residue)
      - node_truth: dict[frozenset(descendant_leaves) -> dict[site_id -> aa_char]]
      - site_true_cat: dict[site_id -> 'Motif_ABC' | 'Core' | 'Divergent']
    """
    rng = np.random.default_rng(seed)
    Q = build_reversible_q()
    aa_idx = {c: i for i, c in enumerate(AA20)}

    # Build 420-aa root sequence with canonical RdRp motifs embedded
    L_root = 420
    root_states = rng.choice(20, size=L_root, p=LG_PI)
    site_rates = np.full(L_root, 0.75, dtype=float)
    site_true_cat = {i: "Core" for i in range(L_root)}

    # Divergent blocks (N-term finger 0..64, inter-AB loop 145..194, inter-BC loop 245..269, C-term thumb 355..419)
    div_ranges = [(0, 65), (145, 195), (245, 270), (355, 420)]
    for a, b in div_ranges:
        site_rates[a:b] = 2.6
        for i in range(a, b):
            site_true_cat[i] = "Divergent"

    # Embed Motifs A, B, C
    motifs_spec = [
        (115, "SLDLEKGEAN", 0.12),
        (210, "PGQGSGNAWTFLINHLIS", 0.12),
        (290, "GDD", 0.08),
    ]
    for start, mseq, rval in motifs_spec:
        for offset, ch in enumerate(mseq):
            pos = start + offset
            root_states[pos] = aa_idx[ch]
            site_rates[pos] = rval
            site_true_cat[pos] = "Motif_ABC"

    # Build a 16-taxon rooted tree with realistic asymmetric clade structure (15 internal nodes)
    # Represented as binary tree nodes: id -> (left, right, branch_len)
    # Leaves: T00..T15
    base_bl = 0.25 * tree_scale
    next_site_id = L_root

    def make_tree(leaves):
        if len(leaves) == 1:
            return {"name": leaves[0], "leaves": frozenset(leaves), "left": None, "right": None}
        # Slightly asymmetric split for realistic phylogeny
        k = len(leaves) // 2
        if len(leaves) == 8:
            k = 3
        elif len(leaves) == 5:
            k = 2
        left = make_tree(leaves[:k])
        right = make_tree(leaves[k:])
        # Gamma-like branch length heterogeneity
        left["bl"] = float(base_bl * rng.uniform(0.6, 1.5))
        right["bl"] = float(base_bl * rng.uniform(0.6, 1.5))
        return {"name": f"N_{len(leaves)}_{leaves[0]}", "leaves": frozenset(leaves), "left": left, "right": right}

    tree = make_tree([f"T{i:02d}" for i in range(16)])
    tree["bl"] = 0.0

    # Precompute transition matrices cleanly per (rate, bl)
    def evolve_seq(parent_items, bl, is_deep_branch):
        """parent_items: list of (site_id, aa_index, rate_float)."""
        nonlocal next_site_id
        # Group by unique rate for fast expm
        unique_rates = set(r for _, _, r in parent_items)
        P_by_rate = {}
        for r in unique_rates:
            P = expm(Q * (r * bl))
            P = np.clip(P, 0.0, 1.0)
            P /= P.sum(axis=1, keepdims=True)
            P_by_rate[r] = P

        child = []
        for sid, st, r in parent_items:
            # Substitutions
            new_st = int(rng.choice(20, p=P_by_rate[r][st]))
            child.append((sid, new_st, r))

        # Lineage-specific indels ONLY inside Divergent blocks (never deleting Motifs A/B/C)
        if is_deep_branch and bl > 0.05:
            # 1 clade-specific deletion (6-14 aa) in a divergent region
            div_positions = [idx for idx, (sid, _, _) in enumerate(child) if site_true_cat.get(sid) == "Divergent"]
            if len(div_positions) > 20 and rng.random() < 0.65:
                dlen = int(rng.integers(6, 15))
                start_i = int(rng.choice(div_positions[:-dlen]))
                # Ensure all deleted positions are Divergent
                if all(site_true_cat.get(child[j][0]) == "Divergent" for j in range(start_i, min(len(child), start_i + dlen))):
                    del child[start_i : start_i + dlen]
            # 1 clade-specific insertion (6-14 aa) in a divergent region
            div_positions = [idx for idx, (sid, _, _) in enumerate(child) if site_true_cat.get(sid) == "Divergent"]
            if div_positions and rng.random() < 0.65:
                ilen = int(rng.integers(6, 15))
                ins_i = int(rng.choice(div_positions))
                ins_items = []
                for _ in range(ilen):
                    sid = next_site_id
                    next_site_id += 1
                    site_true_cat[sid] = "Divergent"
                    ins_items.append((sid, int(rng.choice(20, p=LG_PI)), 2.6))
                child[ins_i:ins_i] = ins_items
        return child

    root_items = [(i, int(root_states[i]), float(site_rates[i])) for i in range(L_root)]
    leaf_seqs = {}
    leaf_site_ids = {}
    node_truth = {}
    root_to_tip_bls = []

    def traverse(node, items, cum_bl):
        if node["left"] is None:
            leaf_seqs[node["name"]] = "".join(AA20[st] for _, st, _ in items)
            leaf_site_ids[node["name"]] = [sid for sid, _, _ in items]
            root_to_tip_bls.append(cum_bl)
            return
        node_truth[node["leaves"]] = {sid: AA20[st] for sid, st, _ in items}
        for child_node in (node["left"], node["right"]):
            deep_branch = len(child_node["leaves"]) >= 2
            c_items = evolve_seq(items, child_node["bl"], is_deep_branch=deep_branch)
            traverse(child_node, c_items, cum_bl + child_node["bl"])

    traverse(tree, root_items, 0.0)
    mean_r2t = float(np.mean(root_to_tip_bls))
    return leaf_seqs, leaf_site_ids, node_truth, site_true_cat, mean_r2t


def run_simulated_asr_benchmark():
    print("\n=== 3. SIMULATED KNOWN-ANCESTOR RdRp ASR BENCHMARK ===", flush=True)
    regimes = [
        ("moderate_div", 0.55, 20261207),
        ("deep_div", 1.10, 20261208),
        ("twilight_div", 1.65, 20261209),
    ]
    sim_summary_rows = []
    sim_calib_rows = []

    for rname, scale, seed in regimes:
        leaf_seqs, leaf_site_ids, node_truth, site_true_cat, mean_r2t = simulate_rdrp_evolution(scale, seed)
        # Compute mean pairwise identity of simulated leaves (quick estimate via true homologous sites)
        taxa = sorted(leaf_seqs.keys())
        taxon_map = {t: dict(zip(leaf_site_ids[t], leaf_seqs[t])) for t in taxa}
        pw_ids = []
        for i in range(len(taxa)):
            for j in range(i + 1, len(taxa)):
                m1, m2 = taxon_map[taxa[i]], taxon_map[taxa[j]]
                common = set(m1.keys()) & set(m2.keys())
                if common:
                    pw_ids.append(sum(1 for k in common if m1[k] == m2[k]) / len(common))
        mean_pwid = 100.0 * float(np.mean(pw_ids))

        # Write UNALIGNED leaves only and run SQUINT completely blind!
        in_fa = os.path.join(SIM_DIR, f"{rname}.unaligned.fa")
        hnex = os.path.join(SIM_DIR, f"{rname}.hnex")
        jpath = os.path.join(SIM_DIR, f"{rname}.ledger.json")
        write_fa(in_fa, [(t, leaf_seqs[t]) for t in taxa])
        subprocess.run(
            [SQUINT, in_fa, "--mode", "protein", "-T", THREADS, "--hnex", hnex, "-j", jpath],
            capture_output=True, text=True, check=True,
        )
        ledger = json.load(open(jpath))
        comp = max(ledger["components"], key=lambda c: len(c["sequence_ids"]))
        aln = {pair[0]: pair[1] for pair in comp["aligned_fasta"]}
        n_comp = ledger["num_homology_components"]

        # Map each 1-based SQUINT alignment column -> true ancestral site ID by majority vote over aligned leaves
        col_votes = defaultdict(Counter)
        for sid, aseq in aln.items():
            if sid not in leaf_site_ids:
                continue
            sids_true = leaf_site_ids[sid]
            pos = 0
            for c0, ch in enumerate(aseq):
                if ch != "-":
                    if pos < len(sids_true):
                        col_votes[c0 + 1][sids_true[pos]] += 1
                    pos += 1
        site1_to_true_id = {}
        for s1, cnt in col_votes.items():
            best_tid, best_n = cnt.most_common(1)[0]
            tot_n = sum(cnt.values())
            if best_n / tot_n >= 0.5:
                site1_to_true_id[s1] = best_tid

        # Run both ML and --no-opt-bl ASR
        for opt_mode, no_opt in [("ml", False), ("noopt", True)]:
            dt, rep_list, tsv_p = run_ancestors(hnex, os.path.join(SIM_DIR, rname), no_opt_bl=no_opt)
            # Pick component matching comp
            rep = next((r for r in rep_list if r["component_id"] == comp["component_id"]), rep_list[0])
            # Match SQUINT internal nodes to true internal nodes by exact descendant leaf set
            node_to_truth = {}
            root_matched = False
            all_leaves_fset = frozenset(taxa)
            for nd in rep["nodes"]:
                lset = frozenset(nd["descendant_leaves"])
                if lset in node_truth:
                    node_to_truth[nd["label"]] = node_truth[lset]
                    if lset == all_leaves_fset:
                        root_matched = True

            # Score per-category accuracy and calibration
            cat_stats = defaultdict(lambda: {"correct": 0, "total": 0, "p_sum": 0.0, "h_sum": 0.0})
            root_stats = defaultdict(lambda: {"correct": 0, "total": 0, "p_sum": 0.0})
            calib_bins = [
                (0.0, 0.4, "0.00-0.40"),
                (0.4, 0.6, "0.40-0.60"),
                (0.6, 0.75, "0.60-0.75"),
                (0.75, 0.85, "0.75-0.85"),
                (0.85, 0.95, "0.85-0.95"),
                (0.95, 1.0001, "0.95-1.00"),
            ]
            calib_acc = {lbl: {"correct": 0, "total": 0, "p_sum": 0.0} for _, _, lbl in calib_bins}
            root_label = max(rep["nodes"], key=lambda n: len(n["descendant_leaves"]))["label"]

            with open(tsv_p) as f:
                hdr = f.readline().strip().split("\t")
                i_node = hdr.index("Node")
                i_site = hdr.index("Site")
                i_scale = hdr.index("Scale")
                i_state = hdr.index("State")
                i_pmax = hdr.index("p_max")
                i_h = hdr.index("H_bits")
                for line in f:
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) <= i_h:
                        continue
                    nd = parts[i_node]
                    if nd not in node_to_truth:
                        continue
                    s1 = int(parts[i_site])
                    if s1 not in site1_to_true_id:
                        continue
                    tid = site1_to_true_id[s1]
                    truth_dict = node_to_truth[nd]
                    if tid not in truth_dict:
                        continue
                    true_aa = truth_dict[tid]
                    pred_aa = parts[i_state]
                    sc = parts[i_scale]
                    pm = float(parts[i_pmax])
                    hb = float(parts[i_h])
                    is_ok = int(pred_aa == true_aa)

                    # Category
                    if site_true_cat.get(tid) == "Motif_ABC" and sc == "GlobalFine":
                        cat = "Motif_ABC"
                    elif sc == "GlobalFine":
                        cat = "GlobalFine_nonMotif"
                    elif sc == "CladeLocalFine":
                        cat = "CladeLocalFine"
                    else:
                        continue

                    for key in (cat, "ALL_SCORED"):
                        cat_stats[key]["correct"] += is_ok
                        cat_stats[key]["total"] += 1
                        cat_stats[key]["p_sum"] += pm
                        cat_stats[key]["h_sum"] += hb
                    if nd == root_label:
                        for key in (cat, "ALL_SCORED"):
                            root_stats[key]["correct"] += is_ok
                            root_stats[key]["total"] += 1
                            root_stats[key]["p_sum"] += pm

                    if opt_mode == "ml":
                        for lo, hi, lbl in calib_bins:
                            if lo <= pm < hi:
                                calib_acc[lbl]["correct"] += is_ok
                                calib_acc[lbl]["total"] += 1
                                calib_acc[lbl]["p_sum"] += pm
                                break

            # Compute Expected Calibration Error (ECE) for ML
            ece = 0.0
            if opt_mode == "ml":
                tot_cal = sum(v["total"] for v in calib_acc.values())
                for _, _, lbl in calib_bins:
                    v = calib_acc[lbl]
                    if v["total"] > 0:
                        emp = v["correct"] / v["total"]
                        conf = v["p_sum"] / v["total"]
                        ece += (v["total"] / max(1, tot_cal)) * abs(emp - conf)
                        sim_calib_rows.append({
                            "regime": rname,
                            "mean_root_to_tip_subs": round(mean_r2t, 3),
                            "mean_pairwise_id_pct": round(mean_pwid, 1),
                            "pmax_bin": lbl,
                            "n_node_sites": v["total"],
                            "mean_pred_pmax": round(conf, 4),
                            "empirical_acc": round(emp, 4),
                            "abs_gap": round(abs(emp - conf), 4),
                        })

            for cat in ("Motif_ABC", "GlobalFine_nonMotif", "CladeLocalFine", "ALL_SCORED"):
                st = cat_stats[cat]
                if st["total"] == 0:
                    continue
                rst = root_stats[cat]
                sim_summary_rows.append({
                    "regime": rname,
                    "opt_mode": opt_mode,
                    "mean_root_to_tip_subs": round(mean_r2t, 3),
                    "mean_pairwise_id_pct": round(mean_pwid, 1),
                    "num_components": n_comp,
                    "matched_internal_nodes": len(node_to_truth),
                    "total_true_internal_nodes": len(node_truth),
                    "root_matched": root_matched,
                    "lnL": round(rep["log_likelihood"], 2),
                    "tree_length": round(rep["tree_length"], 3),
                    "site_category": cat,
                    "n_node_sites": st["total"],
                    "accuracy_pct": round(100.0 * st["correct"] / st["total"], 2),
                    "mean_p_max": round(st["p_sum"] / st["total"], 4),
                    "mean_H_bits": round(st["h_sum"] / st["total"], 4),
                    "root_n_sites": rst["total"],
                    "root_accuracy_pct": round(100.0 * rst["correct"] / max(1, rst["total"]), 2),
                    "ece_ml": round(ece, 4) if opt_mode == "ml" else None,
                })
            if opt_mode == "ml":
                all_s = cat_stats["ALL_SCORED"]
                mot_s = cat_stats["Motif_ABC"]
                gf_s = cat_stats["GlobalFine_nonMotif"]
                cl_s = cat_stats["CladeLocalFine"]
                print(
                    f"  {rname:14s} (r2t={mean_r2t:.2f}, pwID={mean_pwid:4.1f}%, matched={len(node_to_truth)}/{len(node_truth)} nodes) | "
                    f"Motif={100*mot_s['correct']/max(1,mot_s['total']):5.1f}%  "
                    f"GF={100*gf_s['correct']/max(1,gf_s['total']):5.1f}%  "
                    f"CL={100*cl_s['correct']/max(1,cl_s['total']):5.1f}%  "
                    f"ALL={100*all_s['correct']/max(1,all_s['total']):5.1f}% | ECE={ece:.3f}",
                    flush=True,
                )
            else:
                all_s = cat_stats["ALL_SCORED"]
                print(
                    f"    [no-opt-bl] lnL={rep['log_likelihood']:.1f} | ALL={100*all_s['correct']/max(1,all_s['total']):5.1f}%",
                    flush=True,
                )
    return sim_summary_rows, sim_calib_rows


def write_csv(path, rows):
    if not rows:
        return
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def main():
    asr_summary, asr_site_stats = run_empirical_asr()
    bubble_summary, bubble_rows = run_horizon_bubbles()
    sim_summary_rows, sim_calib_rows = run_simulated_asr_benchmark()

    write_csv(os.path.join(TABLES_DIR, "03_asr_site_stats.csv"), asr_site_stats)
    write_csv(os.path.join(TABLES_DIR, "03_horizon_bubbles_summary.csv"), bubble_summary)
    write_csv(os.path.join(TABLES_DIR, "03_horizon_bubbles_all.csv"), bubble_rows)
    write_csv(os.path.join(TABLES_DIR, "03b_simulated_asr_benchmark.csv"), sim_summary_rows)
    write_csv(os.path.join(TABLES_DIR, "03b_simulated_asr_calibration.csv"), sim_calib_rows)

    with open(os.path.join(TABLES_DIR, "03_asr_and_bubbles.json"), "w") as f:
        json.dump(
            {
                "asr_summary": asr_summary,
                "asr_site_stats": asr_site_stats,
                "bubble_summary": bubble_summary,
                "simulated_asr_benchmark": sim_summary_rows,
                "simulated_asr_calibration": sim_calib_rows,
            },
            f,
            indent=2,
        )
    print("\nSaved v2 ASR, Horizon Bubble permutation null, and Simulated Known-Ancestor ASR results!", flush=True)


if __name__ == "__main__":
    main()
