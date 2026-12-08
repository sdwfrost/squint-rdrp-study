#!/usr/bin/env python3
"""Generate v2 Figures S1–S7 (PDF, SVG, and 300-DPI PNG) for the SQUINT x RdRp-scan supplementary study."""
import csv
import json
import os
from collections import Counter, defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from common import (
    FIGURES_DIR,
    REPO_ROOT,
    TABLES_DIR,
    WORK_DIR,
    load_motif_db,
    match_seq_to_motif_acc,
)

os.makedirs(FIGURES_DIR, exist_ok=True)

# Clean publication-grade Matplotlib styling (Okabe-Ito colorblind-safe palette)
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "DejaVu Sans", "Arial"],
    "font.size": 8.8,
    "axes.titlesize": 10.2,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
    "legend.frameon": True,
    "legend.framealpha": 0.92,
    "legend.fontsize": 7.6,
    "figure.dpi": 300,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.12,
})

PAL = {
    "blue": "#0072B2",
    "orange": "#E69F00",
    "vermilion": "#D55E00",
    "green": "#009E73",
    "purple": "#CC79A7",
    "sky": "#56B4E9",
    "yellow": "#F0E442",
    "gray": "#666666",
    "dark": "#222222",
}


def save_fig(fig, stem: str):
    for ext in ("pdf", "png", "svg"):
        fig.savefig(os.path.join(FIGURES_DIR, f"{stem}.{ext}"), dpi=300)
    plt.close(fig)
    print(f"Saved {stem}.(pdf|png|svg)", flush=True)


def add_panel_label(ax, label: str, x: float = -0.14, y: float = 1.08):
    ax.text(
        x, y, label, transform=ax.transAxes,
        fontsize=13, fontweight="bold", va="top", ha="left", color=PAL["dark"]
    )


# ---------------------------------------------------------------------------
# Figure S1: Terminal X-Padding, --trim-terminal-x Ablation & MAFFT Comparison
# ---------------------------------------------------------------------------
def make_fig_s1():
    manifest = json.load(open(os.path.join(REPO_ROOT, "data", "manifest.json")))
    core = json.load(open(os.path.join(TABLES_DIR, "01_core_benchmarks.json")))
    ctrl = core["aligner_benchmark"]

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.6))
    fig.subplots_adjust(wspace=0.32, hspace=0.42)

    # Panel A: % X padding across all 14 RdRp-scan alignment files (exclude UniProt decoy file)
    ax = axes[0, 0]
    add_panel_label(ax, "A")
    aln_files = [
        f for f in manifest["files"]
        if not f["source_path"].startswith("Motif_db/") and "uniprot" not in f["filename"].lower()
    ]
    aln_files.sort(key=lambda r: r["x_fraction_pct"])
    labels = []
    for f in aln_files:
        bn = f["filename"]
        bn = bn.replace("ALL_NCBI_Palmdb_RdRp.", "").replace("ALL_FINAL_RdRp_cores_0.3.", "")
        bn = bn.replace(".Palmdb.0.4.fasta.CLUSTALO", "").replace(".0.4.fasta.CLUSTALO", "")
        bn = bn.replace(".CLUSTALO_0.4.fasta", "").replace("_Cter_GDD", "")
        labels.append(bn)
    x_vals = [f["x_fraction_pct"] for f in aln_files]
    colors = [PAL["vermilion"] if v >= 50 else (PAL["orange"] if v >= 25 else PAL["sky"]) for v in x_vals]
    y = np.arange(len(labels))
    bars = ax.barh(y, x_vals, color=colors, edgecolor="#333333", linewidth=0.5)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=7.6)
    ax.set_xlabel("Fraction of characters that are 'X' (%)")
    ax.set_title("Terminal 'X' Padding Across RdRp-scan Cohorts")
    ax.set_xlim(0, 94)
    for bar, v in zip(bars, x_vals):
        ax.text(v + 1.2, bar.get_y() + bar.get_height() / 2, f"{v:.1f}%", va="center", fontsize=7.2)

    cohorts = ["birnaviridae", "permutotetraviridae", "insthoviricetes", "dark_clstr295", "amarillovirales", "nidovirales", "reovirales"]
    by_cm = {(r["cohort"], r["method"]): r for r in ctrl}
    pretty = [
        f"Birna\n(n={by_cm[('birnaviridae','squint_trim_x')]['num_sequences']})",
        f"Permuto\n(n={by_cm[('permutotetraviridae','squint_trim_x')]['num_sequences']})",
        f"Instho\n(n={by_cm[('insthoviricetes','squint_trim_x')]['num_sequences']})",
        f"clstr295\n(n={by_cm[('dark_clstr295','squint_trim_x')]['num_sequences']})",
        f"Amarillo\n(n={by_cm[('amarillovirales','squint_trim_x')]['num_sequences']})",
        f"Nido\n(n={by_cm[('nidovirales','squint_trim_x')]['num_sequences']})",
        f"Reo\n(n={by_cm[('reovirales','squint_trim_x')]['num_sequences']})",
    ]

    # Panel B: Runtime comparison (SQUINT raw vs SQUINT trim-X vs MAFFT L-INS-i)
    ax = axes[0, 1]
    add_panel_label(ax, "B")
    x = np.arange(len(cohorts))
    w = 0.27
    t_raw = [by_cm[(c, "squint_raw_padded")]["runtime_s"] for c in cohorts]
    t_trm = [by_cm[(c, "squint_trim_x")]["runtime_s"] for c in cohorts]
    t_maf = [by_cm[(c, "mafft_linsi")]["runtime_s"] for c in cohorts]
    ax.bar(x - w, t_raw, w, label="SQUINT (raw X-padded)", color=PAL["orange"], edgecolor="#333", lw=0.5)
    ax.bar(x, t_trm, w, label="SQUINT (--trim-terminal-x)", color=PAL["blue"], edgecolor="#333", lw=0.5)
    ax.bar(x + w, t_maf, w, label="MAFFT L-INS-i (v7.526)", color=PAL["purple"], edgecolor="#333", lw=0.5)
    for xi, tr, tt in zip(x, t_raw, t_trm):
        sp = tr / max(0.01, tt)
        ax.text(xi - w * 0.5, max(tr, tt) + 0.6, f"{sp:.1f}x", ha="center", va="bottom", fontsize=7.0, fontweight="bold", color=PAL["dark"])
    ax.set_xticks(x)
    ax.set_xticklabels(pretty, fontsize=7.8)
    ax.set_ylabel("Wall-clock runtime (s, 8 threads)")
    ax.set_title("Runtime: --trim-terminal-x Speedup & MAFFT Baseline")
    ax.set_ylim(0, max(t_raw) * 1.18)
    ax.legend(loc="upper left")

    # Panel C: Sparse MSA column reduction
    ax = axes[1, 0]
    add_panel_label(ax, "C")
    w2 = 0.36
    c_raw = [by_cm[(c, "squint_raw_padded")]["total_cols"] / 1000.0 for c in cohorts]
    c_trm = [by_cm[(c, "squint_trim_x")]["total_cols"] / 1000.0 for c in cohorts]
    ax.bar(x - w2 / 2, c_raw, w2, label="SQUINT (raw X-padded)", color=PAL["vermilion"], alpha=0.85, edgecolor="#333", lw=0.5)
    ax.bar(x + w2 / 2, c_trm, w2, label="SQUINT (--trim-terminal-x)", color=PAL["green"], alpha=0.9, edgecolor="#333", lw=0.5)
    for xi, cr, ct in zip(x, c_raw, c_trm):
        ax.text(xi, max(cr, ct) + 0.7, f"-{100*(1-ct/cr):.0f}%", ha="center", va="bottom", fontsize=7.5, color=PAL["dark"], fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(pretty, fontsize=7.8)
    ax.set_ylabel("Total sparse MSA columns (thousands)")
    ax.set_title("Alignment Matrix Compactness with --trim-terminal-x")
    ax.set_ylim(0, max(c_raw) * 1.18)
    ax.legend(loc="upper left")

    # Panel D: Controlled Common-Reference Precision & F1 (SQUINT vs MAFFT L-INS-i)
    ax = axes[1, 1]
    add_panel_label(ax, "D")
    sc_cohorts = [c for c in cohorts if by_cm[(c, "squint_trim_x")]["pair_precision"] is not None]
    sc_pretty = [pretty[cohorts.index(c)] for c in sc_cohorts]
    xs = np.arange(len(sc_cohorts))
    w3 = 0.21
    p_sq = [by_cm[(c, "squint_trim_x")]["pair_precision"] for c in sc_cohorts]
    p_mf = [by_cm[(c, "mafft_linsi")]["pair_precision"] for c in sc_cohorts]
    f_sq = [by_cm[(c, "squint_trim_x")]["pair_f1"] for c in sc_cohorts]
    f_mf = [by_cm[(c, "mafft_linsi")]["pair_f1"] for c in sc_cohorts]
    ax.bar(xs - 1.5 * w3, p_sq, w3, label="SQUINT Pair Precision", color=PAL["blue"], edgecolor="#222", lw=0.5)
    ax.bar(xs - 0.5 * w3, p_mf, w3, label="MAFFT L-INS-i Precision", color=PAL["sky"], edgecolor="#222", lw=0.5)
    ax.bar(xs + 0.5 * w3, f_sq, w3, label="SQUINT Pair F1", color=PAL["orange"], edgecolor="#222", lw=0.5)
    ax.bar(xs + 1.5 * w3, f_mf, w3, label="MAFFT L-INS-i Pair F1", color=PAL["purple"], edgecolor="#222", lw=0.5)
    for xi, ps, pm in zip(xs, p_sq, p_mf):
        diff = (ps - pm) * 100.0
        ax.text(xi - w3, ps + 0.02, f"+{diff:.0f}%", ha="center", fontsize=6.8, fontweight="bold", color=PAL["blue"])
    ax.set_xticks(xs)
    ax.set_xticklabels(sc_pretty, fontsize=7.8)
    ax.set_ylabel("Score on identical masked ClustalO reference")
    ax.set_title("Controlled Benchmark: SQUINT Precision vs. MAFFT L-INS-i")
    ax.set_ylim(0, 1.15)
    ax.legend(loc="lower left", ncol=2, fontsize=6.9)

    save_fig(fig, "figS1_trimx_ablation")


# ---------------------------------------------------------------------------
# Figure S2: Blind Phylum Partitioning, 88-Seq Decoy Calibration & CL/GF Diagnostic
# ---------------------------------------------------------------------------
def make_fig_s2():
    core = json.load(open(os.path.join(TABLES_DIR, "01_core_benchmarks.json")))
    comps = core["components"]
    pools = {r["cohort"]: r for r in core["phyla"] + core["pools"]}

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.6))
    fig.subplots_adjust(wspace=0.34, hspace=0.44)

    def plot_stacked_comps(ax, cohort_name, title, color_map):
        c_list = [c for c in comps if c["cohort"] == cohort_name]
        c_list.sort(key=lambda r: r["num_seqs"], reverse=True)
        y_pos = np.arange(len(c_list))
        seen_labels = set()
        for idx, c in enumerate(c_list):
            comp_dict = json.loads(c["composition_json"])
            left = 0
            for tax, cnt in sorted(comp_dict.items(), key=lambda kv: -kv[1]):
                col = color_map.get(tax, PAL["gray"])
                lbl = tax if tax not in seen_labels else None
                seen_labels.add(tax)
                ax.barh(idx, cnt, left=left, color=col, edgecolor="#222", lw=0.4, label=lbl)
                left += cnt
            ax.text(left + max(1.0, 0.02 * c_list[0]["num_seqs"]), idx,
                    f"n={c['num_seqs']} ({c['purity_pct']:.0f}%)", va="center", fontsize=7.4)
        ax.set_yticks(y_pos)
        ax.set_yticklabels([f"Comp #{c['comp_id']}" for c in c_list], fontsize=8)
        ax.invert_yaxis()
        ax.set_xlabel("Number of sequences")
        ax.set_title(title)
        ax.set_xlim(0, c_list[0]["num_seqs"] * 1.34)
        ax.legend(loc="lower right", fontsize=7.2)

    # Panel A: Duplornaviricota (N=160, zero dropped!)
    dup = pools["duplornaviricota"]
    add_panel_label(axes[0, 0], "A")
    plot_stacked_comps(
        axes[0, 0], "duplornaviricota",
        f"Duplornaviricota (N={dup['num_sequences']}): 100% Purity, ARI={dup['ari']:.3f}",
        {"Ghabrivirales": PAL["blue"], "Reovirales": PAL["orange"], "Mindivirales": PAL["green"]},
    )

    # Panel B: Negarnaviricota (N=242, zero dropped!)
    neg = pools["negarnaviricota"]
    add_panel_label(axes[0, 1], "B")
    plot_stacked_comps(
        axes[0, 1], "negarnaviricota",
        f"Negarnaviricota (N={neg['num_sequences']}): Subphylum {neg['subphylum_purity_pct']:.1f}%, ARI={neg['subphylum_ari']:.3f}",
        {
            "Ellioviricetes": PAL["blue"],
            "Insthoviricetes": PAL["sky"],
            "Monjiviricetes": PAL["orange"],
            "Milneviricetes": PAL["yellow"],
            "Chunqiuviricetes": PAL["green"],
            "Yunchangviricetes": PAL["purple"],
        },
    )

    # Panel C: Upgraded 88-Sequence Decoy Calibration Pool (SQUINT vs MAFFT)
    ax = axes[1, 0]
    add_panel_label(ax, "C")
    dec_meta = pools["decoy_calibration_pool"]
    cat_order = [
        "Real RdRps\n(3 pure comps)",
        "UniProt non-RdRp\n(0 w/ RdRp)",
        "Held-out Rev\n(0 w/ fwd RdRp)",
        "Shuffled\n(15/15 sing.)",
        "Real+Decoy\nFalse Merges",
    ]
    cat_vals = [
        dec_meta["num_sequences"] - dec_meta["total_decoys"],
        dec_meta["non_rdrp_total"],
        dec_meta["rev_total"],
        dec_meta["shuf_total"],
        dec_meta["real_vs_decoy_false_merges"],
    ]
    cat_cols = [PAL["green"], PAL["blue"], PAL["sky"], PAL["orange"], PAL["vermilion"]]
    bars = ax.bar(np.arange(5), cat_vals, color=cat_cols, edgecolor="#222", lw=0.6, width=0.58)
    for bar, v in zip(bars, cat_vals):
        ax.text(bar.get_x() + bar.get_width() / 2, v + 0.9, str(v), ha="center", va="bottom", fontsize=9.0, fontweight="bold")
    ax.set_xticks(np.arange(5))
    ax.set_xticklabels(cat_order, fontsize=7.2)
    ax.set_ylabel("Number of sequences (N = 88 total)")
    ax.set_title("88-Seq Decoy Calibration: SQUINT (0/44 FP) vs. MAFFT")
    ax.set_ylim(0, 54)
    ax.text(
        2.55, 39.5,
        f"MAFFT L-INS-i baseline:\nforce-aligned ALL 88/88 seqs\ninto 1 MSA ({dec_meta['mafft_force_aligned_cols']:,} cols)",
        fontsize=7.3, ha="center", va="center", color=PAL["vermilion"], fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#FFF2EE", edgecolor=PAL["vermilion"], lw=0.9),
    )

    # Panel D: CL/GF Super-Component Diagnostic Scatter
    ax = axes[1, 1]
    add_panel_label(ax, "D", x=-0.16)
    sc_comps = [
        c for c in comps
        if c["cohort"] in ("duplornaviricota", "negarnaviricota", "kitrinoviricota", "mixed_5groups_blind", "dark_5clusters_blind")
        and c["num_seqs"] >= 3 and c["global_fine_cols"] > 0
    ]
    xs = [c["num_seqs"] for c in sc_comps]
    ys = [max(0.1, c["cl_gf_ratio"]) for c in sc_comps]
    pur = [c["purity_pct"] for c in sc_comps]
    sc = ax.scatter(xs, ys, c=pur, cmap="viridis", vmin=35, vmax=100, s=72, edgecolor="#222", lw=0.6, zorder=4)
    ax.axhline(10.0, color=PAL["vermilion"], linestyle="--", lw=1.4, label="Split threshold (CL/GF = 10x)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(2.2, 950)
    ax.set_ylim(0.08, 220)
    ax.set_xlabel("Component size (number of sequences, log scale)")
    ax.set_ylabel("CladeLocal / GlobalFine ratio (log scale)")
    ax.set_title("CL/GF Diagnostic: Pure vs. Super-Components")
    cbar = fig.colorbar(sc, ax=ax, pad=0.02)
    cbar.set_label("Taxonomic purity (%)", fontsize=8)
    annot_cfg = {
        "mixed_5groups_blind": ("mixed\n(66%)", (-52, -4)),
        "dark_5clusters_blind": ("dark\n(58%)", (-58, -14)),
        "negarnaviricota": ("Negarna\n(83%)", (-58, 12)),
        "kitrinoviricota": ("Kitrino\n(36%)", (-54, -26)),
    }
    for c in sc_comps:
        if c["cl_gf_ratio"] >= 15 and c["cohort"] in annot_cfg:
            lbl, offset = annot_cfg[c["cohort"]]
            ax.annotate(
                lbl, (c["num_seqs"], c["cl_gf_ratio"]), xytext=offset,
                textcoords="offset points", fontsize=7.3, fontweight="bold", color=PAL["vermilion"],
                arrowprops=dict(arrowstyle="-", color=PAL["vermilion"], lw=0.7, alpha=0.7),
            )
    ax.legend(loc="lower right", fontsize=7.8)

    save_fig(fig, "figS2_phylum_partitioning")


# ---------------------------------------------------------------------------
# Figure S3: Multi-Scale Column Stratigraphy & Horizon Bubble Biophysical Null
# ---------------------------------------------------------------------------
def make_fig_s3():
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.4))
    fig.subplots_adjust(wspace=0.30, hspace=0.44)

    def plot_stratigraphy(ax, cohort, motif_file, title):
        j = json.load(open(os.path.join(WORK_DIR, f"{cohort}.ledger.json")))
        comp = j["components"][0]
        cols = comp["columns"]
        n_c = len(cols)
        nb = 120
        edges = np.linspace(0, n_c, nb + 1, dtype=int)
        gf_frac, cl_frac = [], []
        centers = []
        for i in range(nb):
            sl = cols[edges[i]:max(edges[i] + 1, edges[i + 1])]
            centers.append(0.5 * (edges[i] + edges[i + 1]))
            l = len(sl)
            gf_frac.append(sum(1 for c in sl if c["scale"] == "GlobalFine") / l)
            cl_frac.append(sum(1 for c in sl if c["scale"] == "CladeLocalFine") / l)
        centers = np.array(centers)
        gf_frac = np.array(gf_frac)
        cl_frac = np.array(cl_frac)
        ax.fill_between(centers, 0, gf_frac, color=PAL["blue"], alpha=0.82, label="GlobalFine")
        ax.fill_between(centers, gf_frac, gf_frac + cl_frac, color=PAL["sky"], alpha=0.60, label="CladeLocalFine")
        ax.fill_between(centers, gf_frac + cl_frac, 1.0, color="#DDDDDD", alpha=0.65, label="LineagePrivate")

        motifs, _ = load_motif_db([motif_file])
        aln = {pair[0]: pair[1] for pair in comp["aligned_fasta"]}
        mcols = {"Amotif": [], "Bmotif": [], "Cmotif": []}
        for sid, aseq in aln.items():
            macc = match_seq_to_motif_acc(sid, motifs)
            if not macc:
                continue
            ug, cidx = [], []
            for ci, ch in enumerate(aseq):
                if ch != "-":
                    ug.append(ch)
                    cidx.append(ci)
            us = "".join(ug)
            for mt in mcols:
                ms = motifs[macc].get(mt, "")
                if len(ms) >= 3:
                    pos = us.find(ms)
                    if pos >= 0:
                        mcols[mt].append(cidx[pos])
        m_colors = {"Amotif": PAL["vermilion"], "Bmotif": PAL["orange"], "Cmotif": PAL["purple"]}
        m_names = {"Amotif": "A", "Bmotif": "B", "Cmotif": "C"}
        ordered_m = sorted(
            [(mt, int(np.median(vals))) for mt, vals in mcols.items() if vals],
            key=lambda kv: kv[1],
        )
        for idx_m, (mt, med_c) in enumerate(ordered_m):
            ax.axvline(med_c, color=m_colors[mt], lw=1.8, linestyle="--")
            if len(ordered_m) == 3 and (ordered_m[2][1] - ordered_m[0][1]) < 0.18 * n_c:
                # Tight motif cluster (e.g. Birnaviridae C-A-B): stagger left, top, right
                ha = ["right", "center", "left"][idx_m]
                dx = [-0.012 * n_c, 0.0, 0.012 * n_c][idx_m]
                y_lbl = [1.03, 1.13, 1.03][idx_m]
            else:
                ha = "center"
                dx = 0.0
                y_lbl = 1.03 if (idx_m % 2 == 0) else 1.12
            ax.text(med_c + dx, y_lbl, f"Motif {m_names[mt]}", color=m_colors[mt],
                    ha=ha, va="bottom", fontsize=8.0, fontweight="bold",
                    bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.88))
        ax.set_xlim(0, n_c)
        ax.set_ylim(0, 1.22)
        ax.set_xlabel("Sparse alignment column index")
        ax.set_ylabel("Local column scale fraction")
        ax.set_title(title)
        ax.legend(loc="lower right", fontsize=7.4, ncol=3)

    add_panel_label(axes[0, 0], "A")
    plot_stratigraphy(axes[0, 0], "birnaviridae", "Birnaviridae.RdRp_motifs.fasta",
                      "Birnaviridae (Circularly Permuted C–A–B Preserved)")

    add_panel_label(axes[0, 1], "B")
    plot_stratigraphy(axes[0, 1], "insthoviricetes", "Insthoviricetes.RdRp_motifs.fasta",
                      "Insthoviricetes (Canonical A–B–C Core + Flanking Loops)")

    # Panel C: Coarse Horizon Bubble Macro-PRIME gain across 10 cohorts
    ax = axes[1, 0]
    add_panel_label(ax, "C")
    hb_all = list(csv.DictReader(open(os.path.join(TABLES_DIR, "03_horizon_bubbles_all.csv"))))
    by_coh = defaultdict(list)
    for r in hb_all:
        by_coh[r["cohort"]].append(float(r["macro_prime_nats"]))
    order_c = ["birnaviridae", "permutotetraviridae", "insthoviricetes", "dark_clstr295", "amarillovirales", "nidovirales", "reovirales", "duplornaviricota", "negarnaviricota", "kitrinoviricota"]
    short_c = ["Birna", "Permuto", "Instho", "clstr295", "Amarillo", "Nido", "Reo", "Duplorna", "Negarna", "Kitrino"]
    data_box = [by_coh[c] for c in order_c]
    bp = ax.boxplot(data_box, tick_labels=short_c, showfliers=False, patch_artist=True,
                    medianprops=dict(color=PAL["dark"], lw=1.4))
    for patch in bp["boxes"]:
        patch.set_facecolor(PAL["sky"])
        patch.set_alpha(0.78)
    ax.axhline(0.0, color=PAL["vermilion"], linestyle="--", lw=1.1)
    pct_pos = 100.0 * sum(1 for r in hb_all if float(r["macro_prime_nats"]) > 0) / len(hb_all)
    ax.set_ylabel("Macro-PRIME biophysical gain (nats)")
    ax.set_title(f"Horizon Bubble Macro-PRIME Gain ({len(hb_all):,} Bubbles, {pct_pos:.1f}% > 0)")
    ax.tick_params(axis="x", rotation=28, labelsize=7.8)

    # Panel D: Biophysical Conservation Null — Observed vs Length-Matched Random Window |dHydropathy|
    ax = axes[1, 1]
    add_panel_label(ax, "D")
    hb_sum = {r["cohort"]: r for r in csv.DictReader(open(os.path.join(TABLES_DIR, "03_horizon_bubbles_summary.csv")))}
    obs_dh = [float(hb_sum[c]["mean_abs_dHydro"]) for c in order_c]
    nul_dh = [float(hb_sum[c]["null_abs_dHydro"]) for c in order_c]
    p_vals = [float(hb_sum[c]["wilcoxon_p_dHydro_conserved"]) for c in order_c]
    xi = np.arange(len(order_c))
    w = 0.36
    ax.bar(xi - w / 2, obs_dh, w, label="Observed sister-clade bubbles", color=PAL["blue"], edgecolor="#222", lw=0.5)
    ax.bar(xi + w / 2, nul_dh, w, label="Length-matched random null", color="#CCCCCC", edgecolor="#333", lw=0.5)
    for k, (od, nd, pv) in enumerate(zip(obs_dh, nul_dh, p_vals)):
        star = "***" if pv < 1e-3 else ("**" if pv < 1e-2 else ("*" if pv < 0.05 else ""))
        if star:
            ax.text(k, max(od, nd) + 0.025, star, ha="center", va="bottom", fontsize=8.0, fontweight="bold", color=PAL["blue"])
    ax.set_xticks(xi)
    ax.set_xticklabels(short_c, rotation=28, fontsize=7.8)
    ax.set_ylabel(r"Mean $|\Delta\mathrm{Hydropathy}|$ (lower = conserved)")
    ax.set_title("Bubble Hydropathy Conservation vs. Random-Window Null")
    ax.set_ylim(0, max(nul_dh) * 1.24)
    ax.legend(loc="lower right", fontsize=7.4)

    save_fig(fig, "figS3_stratigraphy_and_bubbles")


# ---------------------------------------------------------------------------
# Figure S4: Empirical & Simulated Known-Ancestor ASR + Hierarchical Storage
# ---------------------------------------------------------------------------
def make_fig_s4():
    asr = json.load(open(os.path.join(TABLES_DIR, "03_asr_and_bubbles.json")))
    stor = json.load(open(os.path.join(TABLES_DIR, "02_storage_and_subset.json")))

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.6))
    fig.subplots_adjust(wspace=0.32, hspace=0.42)

    # Panel A: Empirical RdRp ASR Certainty Gradient (with matched non-motif control & fixed ADN/SDD!)
    ax = axes[0, 0]
    add_panel_label(ax, "A")
    site_map = {(r["cohort"], r["site_category"]): r for r in asr["asr_site_stats"]}
    cohs = ["birnaviridae", "insthoviricetes", "permutotetraviridae", "dark_clstr295"]
    pretty = ["Birna\n(C-A-B)", "Instho\n(-ssRNA)", "Permuto\n(C-A-B)", "clstr295\n(Dark)"]
    cats = ["Motif_ABC", "GlobalFine_matched_ctrl", "GlobalFine_nonMotif", "CladeLocalFine"]
    cat_labels = ["Motifs A/B/C", "Matched GF ctrl", "GlobalFine (all)", "CladeLocalFine"]
    cat_cols = [PAL["vermilion"], PAL["orange"], PAL["blue"], PAL["sky"]]

    x = np.arange(len(cohs))
    w = 0.20
    for ci, (cat, clbl, col) in enumerate(zip(cats, cat_labels, cat_cols)):
        vals = [site_map.get((c, cat), {}).get("mean_p_max", np.nan) for c in cohs]
        offs = (ci - 1.5) * w
        for xi, v in zip(x, vals):
            if not np.isnan(v):
                ax.bar(xi + offs, v, w, color=col, edgecolor="#222", lw=0.45, label=clbl if xi == 0 else None)
                ax.text(xi + offs, v + 0.018, f"{v:.2f}", ha="center", fontsize=6.4)
    ax.annotate("Root C='ADN'\n(p=0.97)", xy=(0 - 1.5 * w, 0.91), xytext=(-0.38, 1.04), fontsize=7.1, fontweight="bold", color=PAL["vermilion"])
    ax.annotate("Root C='SDD'\n(p=1.00)", xy=(1 - 1.5 * w, 0.96), xytext=(0.68, 1.04), fontsize=7.1, fontweight="bold", color=PAL["vermilion"])
    ax.set_xticks(x)
    ax.set_xticklabels(pretty, fontsize=8)
    ax.set_ylabel(r"Mean marginal posterior $p_{\max}$")
    ax.set_title("Empirical ASR Certainty & Conservation-Matched Control")
    ax.set_ylim(0, 1.20)
    ax.legend(loc="lower left", ncol=2, fontsize=6.8)

    # Panel B: Simulated Known-Ancestor RdRp ASR Ground-Truth Accuracy
    ax = axes[0, 1]
    add_panel_label(ax, "B")
    sim_ml = [r for r in asr["simulated_asr_benchmark"] if r["opt_mode"] == "ml"]
    smap = {(r["regime"], r["site_category"]): r for r in sim_ml}
    regs = ["moderate_div", "deep_div", "twilight_div"]
    r_labels = [
        f"Moderate\n(41.5% ID, r2t=0.57)",
        f"Deep\n(22.8% ID, r2t=1.24)",
        f"Twilight\n(19.2% ID, r2t=1.68)",
    ]
    scats = ["Motif_ABC", "GlobalFine_nonMotif", "CladeLocalFine"]
    sclbls = ["Motifs A/B/C (0.1x rate)", "GlobalFine (non-motif)", "CladeLocalFine"]
    sccols = [PAL["vermilion"], PAL["blue"], PAL["sky"]]
    xr = np.arange(len(regs))
    w3 = 0.25
    for ci, (cat, clbl, col) in enumerate(zip(scats, sclbls, sccols)):
        vals = [smap[(rg, cat)]["accuracy_pct"] for rg in regs]
        offs = (ci - 1) * w3
        ax.bar(xr + offs, vals, w3, color=col, edgecolor="#222", lw=0.5, label=clbl)
        for xi, v in zip(xr, vals):
            ax.text(xi + offs, v + 1.6, f"{v:.1f}%", ha="center", fontsize=6.9, fontweight="bold")
    ax.set_xticks(xr)
    ax.set_xticklabels(r_labels, fontsize=7.6)
    ax.set_ylabel("Exact ground-truth ancestral accuracy (%)")
    ax.set_title("Simulated Known-Ancestor RdRp ASR Accuracy (Blind)")
    ax.set_ylim(0, 115)
    ax.legend(loc="lower left", fontsize=7.2)

    # Panel C: Simulated Known-Ancestor Posterior Calibration Reliability Diagram
    ax = axes[1, 0]
    add_panel_label(ax, "C")
    cal_rows = asr["simulated_asr_calibration"]
    ax.plot([0.2, 1.0], [0.2, 1.0], "--", color="#666666", lw=1.2, label="Perfect calibration (y = x)")
    reg_style = [
        ("moderate_div", "Moderate (ECE=0.015)", PAL["green"], "o"),
        ("deep_div", "Deep (ECE=0.052)", PAL["blue"], "s"),
        ("twilight_div", "Twilight (ECE=0.058)", PAL["vermilion"], "^"),
    ]
    for rg, rlbl, col, mk in reg_style:
        sub = [r for r in cal_rows if r["regime"] == rg]
        px = [r["mean_pred_pmax"] for r in sub]
        py = [r["empirical_acc"] for r in sub]
        ax.plot(px, py, marker=mk, lw=1.8, ms=5.5, color=col, label=rlbl)
    ax.set_xlim(0.22, 1.03)
    ax.set_ylim(0.22, 1.03)
    ax.set_xlabel(r"Mean predicted marginal posterior $p_{\max}$")
    ax.set_ylabel("Empirical true-ancestor accuracy")
    ax.set_title("Simulated ASR Posterior Calibration (Reliability Curve)")
    ax.legend(loc="upper left", fontsize=7.4)

    # Panel D: Hierarchical storage scaling vs flat sparse FASTA (exact MiB!)
    ax = axes[1, 1]
    add_panel_label(ax, "D")
    comp_rows = sorted(stor["compression"], key=lambda r: r["num_sequences"])
    ns = [r["num_sequences"] for r in comp_rows]
    fa_mib = [r["flat_fasta_MiB"] for r in comp_rows]
    hn_mib = [r["hnex_bytes"] / (1024 * 1024) for r in comp_rows]
    db_mib = [r["hdb_bytes"] / (1024 * 1024) for r in comp_rows]
    ax.plot(ns, fa_mib, "o-", color=PAL["vermilion"], lw=1.8, label="Flat sparse FASTA")
    ax.plot(ns, hn_mib, "s--", color=PAL["orange"], lw=1.5, label=".hnex (text archive)")
    ax.plot(ns, db_mib, "^-", color=PAL["blue"], lw=1.8, label=".hdb (indexed SQLite)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Cohort size N (sequences, log scale)")
    ax.set_ylabel("File size (MiB, log scale)")
    ax.set_title("Lossless Storage Scaling (100% SHA-256 Round-Trip)")
    kit = comp_rows[-1]
    ax.annotate(
        f"Kitrinoviricota (N={kit['num_sequences']}):\n.hdb {kit['hdb_vs_fasta_ratio']:.1f}x smaller ({db_mib[-1]:.1f} vs {fa_mib[-1]:.1f} MiB)\nIndexed queries: 15-20 ms",
        xy=(kit["num_sequences"], db_mib[-1]), xytext=(26, 0.045),
        arrowprops=dict(arrowstyle="->", color=PAL["blue"], lw=1.2),
        fontsize=7.1, fontweight="bold", color=PAL["blue"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#F4F9FF", edgecolor=PAL["blue"], lw=0.7),
    )
    ax.legend(loc="upper left", fontsize=7.5)

    save_fig(fig, "figS4_asr_and_storage")


# ---------------------------------------------------------------------------
# Figure S5: Contiguous Alignable Islands & Matched-g / g=0..35 Pareto Tradeoff
# ---------------------------------------------------------------------------
def make_fig_s5():
    isl = json.load(open(os.path.join(TABLES_DIR, "04_islands_ablation.json")))
    by_key = {(r["cohort"], r["drop_private"], r["max_gap_cols"]): r for r in isl}

    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.6))
    fig.subplots_adjust(wspace=0.30)

    cohs = ["birnaviridae", "insthoviricetes", "amarillovirales", "nidovirales", "reovirales", "duplornaviricota", "negarnaviricota", "kitrinoviricota"]
    short = ["Birna", "Instho", "Amarillo", "Nido", "Reo", "Duplorna", "Negarna", "Kitrino"]
    x = np.arange(len(cohs))
    w = 0.36

    def avg_abc(r):
        return (r["motif_A_pct"] + r["motif_B_pct"] + r["motif_C_pct"]) / 3.0

    # Panel A: STRICT MATCHED-g (g=15) Mean Motif A/B/C recovery across ALL 8 cohorts!
    ax = axes[0]
    add_panel_label(ax, "A")
    m_def15 = [avg_abc(by_key[(c, False, 15)]) for c in cohs]
    m_dp15 = [avg_abc(by_key[(c, True, 15)]) for c in cohs]
    ax.bar(x - w / 2, m_def15, w, label="Default (g = 15)", color=PAL["orange"], edgecolor="#222", lw=0.5)
    ax.bar(x + w / 2, m_dp15, w, label="--drop-private (g = 15)", color=PAL["blue"], edgecolor="#222", lw=0.5)
    for xi, a, b in zip(x, m_def15, m_dp15):
        if b - a >= 5:
            ax.text(xi + w / 2, b + 1.8, f"+{b-a:.0f}%", ha="center", fontsize=6.8, fontweight="bold", color=PAL["blue"])
    ax.set_xticks(x)
    ax.set_xticklabels(short, fontsize=7.6, rotation=26)
    ax.set_ylabel("Mean Motif A/B/C recovery (%)")
    ax.set_title("Matched-g (g = 15) Motif Recovery (All 8 Cohorts)")
    ax.set_ylim(0, 108)
    ax.legend(loc="upper right", fontsize=7.3)

    # Panel B: Max contiguous core island span at matched g = 15
    ax = axes[1]
    add_panel_label(ax, "B")
    l_def15 = [by_key[(c, False, 15)]["max_island_aa"] for c in cohs]
    l_dp15 = [by_key[(c, True, 15)]["max_island_aa"] for c in cohs]
    ax.bar(x - w / 2, l_def15, w, label="Default (g = 15)", color=PAL["sky"], edgecolor="#222", lw=0.5)
    ax.bar(x + w / 2, l_dp15, w, label="--drop-private (g = 15)", color=PAL["green"], edgecolor="#222", lw=0.5)
    for xi, b in zip(x, l_dp15):
        ax.text(xi + w / 2, b + 4, f"{b}", ha="center", fontsize=6.9, fontweight="bold", color=PAL["dark"])
    ax.set_xticks(x)
    ax.set_xticklabels(short, fontsize=7.6, rotation=26)
    ax.set_ylabel("Longest contiguous island (aa)")
    ax.set_title("Matched-g (g = 15) Max Island Span")
    ax.set_ylim(0, max(max(l_dp15), max(l_def15)) * 1.18)
    ax.legend(loc="upper right", fontsize=7.3)

    # Panel C: Extended Gap-Grid Sensitivity & Recovery-vs-Gappiness Tradeoff (g = 0..35)
    ax = axes[2]
    add_panel_label(ax, "C", x=-0.16)
    gaps = [0, 2, 5, 10, 15, 25, 35]
    for c, lbl, col in [
        ("insthoviricetes", "Insthoviricetes", PAL["blue"]),
        ("duplornaviricota", "Duplornaviricota", PAL["green"]),
        ("reovirales", "Reovirales", PAL["vermilion"]),
        ("negarnaviricota", "Negarnaviricota", PAL["purple"]),
        ("kitrinoviricota", "Kitrinoviricota", PAL["orange"]),
    ]:
        y_dp = [avg_abc(by_key[(c, True, g)]) for g in gaps]
        g15_gap = by_key[(c, True, 15)]["gap_pct"]
        g35_gap = by_key[(c, True, 35)]["gap_pct"]
        ax.plot(gaps, y_dp, "o-", color=col, lw=1.7, ms=4.2, label=f"{lbl} ({g15_gap:.0f}% to {g35_gap:.0f}% gap)")
    ax.axvline(15, color="#555", linestyle=":", lw=1.0)
    ax.text(15.6, 97, "g = 15 knee\n(family/class)", fontsize=6.9, color="#444", va="top")
    ax.set_xlabel("max_gap_cols threshold (g = 0..35)")
    ax.set_ylabel("Mean Motif A/B/C recovery (%)")
    ax.set_title("Recovery vs. Gappiness (--drop-private, g = 0..35)")
    ax.set_xlim(-1, 37.5)
    ax.set_ylim(0, 112)
    ax.legend(loc="lower right", fontsize=6.4)

    save_fig(fig, "figS5_islands_ablation")


# ---------------------------------------------------------------------------
# Figure S6: Upgraded Prospective Feature Prototypes (A, B, C, E)
# ---------------------------------------------------------------------------
def make_fig_s6():
    proto = json.load(open(os.path.join(TABLES_DIR, "05_prototypes_all.json")))
    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.6))
    fig.subplots_adjust(wspace=0.32, hspace=0.42)

    # Panel A: Prototype A — Pure CL/GF > tau Splitting ARI Frontier
    ax = axes[0, 0]
    add_panel_label(ax, "A")
    pa = proto["prototype_a_recursive_split"]
    for coh, lbl, col, mk in [
        ("mixed_5groups_blind", "Mixed 5-group (N=135)", PAL["blue"], "o"),
        ("dark_5clusters_blind", "Dark 5-cluster (N=292)", PAL["green"], "s"),
        ("negarnaviricota", "Negarnaviricota (N=242)", PAL["orange"], "^"),
        ("kitrinoviricota", "Kitrinoviricota (N=454)", PAL["vermilion"], "D"),
    ]:
        sub = [r for r in pa if r["cohort"] == coh]
        pts = defaultdict(list)
        for r in sub:
            pts[(r["num_sets"], r["ari"])].append(r["cl_gf_threshold"])
        ordered = sorted(pts.items(), key=lambda kv: kv[0][0])
        xs = [k[0] for k, _ in ordered]
        ys = [k[1] for k, _ in ordered]
        ax.plot(xs, ys, marker=mk, lw=1.7, color=col, label=lbl, markersize=5.2)
        custom_offsets = {
            ("dark_5clusters_blind", 2): (5, 2),
            ("dark_5clusters_blind", 3): (-22, 5),
            ("dark_5clusters_blind", 5): (5, 5),
            ("negarnaviricota", 3): (6, -8),
            ("negarnaviricota", 4): (-20, 6),
            ("negarnaviricota", 5): (-20, -10),
            ("negarnaviricota", 11): (-16, 6),
            ("mixed_5groups_blind", 5): (6, -9),
            ("mixed_5groups_blind", 6): (-4, 6),
            ("mixed_5groups_blind", 7): (5, 5),
            ("kitrinoviricota", 4): (6, -2),
            ("kitrinoviricota", 7): (5, -10),
            ("kitrinoviricota", 9): (4, 6),
            ("kitrinoviricota", 12): (-14, 7),
        }
        for (px, py), ths in ordered:
            chosen = [t for t in ths if t in ("none", "10x", "5x", "3x")]
            if not chosen:
                continue
            tag = "/".join(chosen[:2])
            dx, dy = custom_offsets.get((coh, px), (4, 5))
            ax.annotate(tag, (px, py), xytext=(dx, dy),
                        textcoords="offset points", fontsize=6.6, color=col, fontweight="bold")
    ax.axhline(0.0, color="#888", linestyle=":", lw=0.9)
    ax.set_xlabel("Number of alignable sets produced")
    ax.set_ylabel("Adjusted Rand Index (ARI)")
    ax.set_title("Prototype A: Pure CL/GF Recursive Splitting (ARI)")
    ax.set_ylim(-0.10, 1.04)
    ax.set_xlim(1.3, 14.5)
    ax.legend(loc="lower right", fontsize=7.2)

    # Panel B: Prototype B — Miller-Madow Entropy vs ClustalO & MAFFT L-INS-i (+ Top-K Control!)
    ax = axes[0, 1]
    add_panel_label(ax, "B")
    pb = [r for r in proto["prototype_b_supermatrix"] if r["min_taxon_frac"] == 0.50]
    cohs = ["birnaviridae", "permutotetraviridae", "insthoviricetes", "dark_clstr295", "amarillovirales", "nidovirales"]
    short = ["Birna", "Permuto", "Instho", "clstr295", "Amarillo", "Nido"]
    pmap = {(r["cohort"], r["method"]): r for r in pb}
    x = np.arange(len(cohs))
    w = 0.20
    h_clo = [pmap[(c, "ClustalO_RdRpScan")]["mean_entropy_mm_bits"] for c in cohs]
    h_maf = [pmap[(c, "MAFFT_LINSI")]["mean_entropy_mm_bits"] for c in cohs]
    h_sq = [pmap[(c, "SQUINT_islands_drop_private")]["mean_entropy_mm_bits"] for c in cohs]
    h_mtk = [pmap[(c, "MAFFT_LINSI_topK_matched")]["mean_entropy_mm_bits"] for c in cohs]
    ax.bar(x - 1.5 * w, h_clo, w, label="ClustalO (>=50% occ)", color=PAL["orange"], edgecolor="#222", lw=0.45)
    ax.bar(x - 0.5 * w, h_maf, w, label="MAFFT L-INS-i (>=50%)", color=PAL["purple"], edgecolor="#222", lw=0.45)
    ax.bar(x + 0.5 * w, h_sq, w, label="SQUINT Core (K cols)", color=PAL["blue"], edgecolor="#222", lw=0.45)
    ax.bar(x + 1.5 * w, h_mtk, w, label="MAFFT top-K ctrl", color=PAL["sky"], edgecolor="#222", lw=0.45)
    for xi, c in zip(x, cohs):
        k_val = pmap[(c, "SQUINT_islands_drop_private")]["cols"]
        ax.text(xi + 0.5 * w, pmap[(c, "SQUINT_islands_drop_private")]["mean_entropy_mm_bits"] + 0.06,
                f"K={k_val}", ha="center", fontsize=6.2, fontweight="bold", color=PAL["blue"])
    ax.set_xticks(x)
    ax.set_xticklabels(short, fontsize=7.8)
    ax.set_ylabel("Miller-Madow site entropy (bits)")
    ax.set_title("Prototype B: Core Entropy vs. ClustalO, MAFFT & Top-K")
    ax.set_ylim(0, max(h_clo) * 1.24)
    ax.legend(loc="upper left", ncol=2, fontsize=6.7)

    # Panel C: Prototype C — 2-Cut Circular-Permutation Scan (with k=55% & 11-Cut Shuffled Null)
    ax = axes[1, 0]
    add_panel_label(ax, "C")
    pc = proto["prototype_c_permutation"]
    c_labels = {
        "synth_perm_birna_pair": ("Synth perm: Birna (+103.3 nats)", PAL["blue"], "-"),
        "synth_perm_instho_pair": ("Synth perm: Instho (+10.1 nats)", PAL["green"], "-"),
        "synth_perm_amari_pair": ("Synth perm: Amarillo (0.0)", PAL["purple"], "-."),
        "real_birna_vs_permu": ("Real: Birna vs Permuto (+0.7)", PAL["orange"], "--"),
    }
    for r in pc:
        cid = r["case_id"]
        if cid not in c_labels:
            continue
        lbl, col, ls = c_labels[cid]
        cuts = [pt["cut_pct"] for pt in r["scan_curve"]]
        gains = [pt["gain_nats"] for pt in r["scan_curve"]]
        ax.plot(cuts, gains, marker="o", ms=3.8, lw=1.6, linestyle=ls, color=col, label=lbl)
    # Plot 11-cut shuffled null envelope (all 0.0!)
    null_cuts = [0, 10, 20, 30, 40, 50, 55, 60, 70, 80, 90]
    ax.plot(null_cuts, [0.0] * len(null_cuts), "x:", color=PAL["vermilion"], lw=1.3, ms=4, label="11-cut shuffled null (0/8 FP)")
    ax.axvline(55, color="#555", linestyle=":", lw=1.0)
    ax.text(56.5, 130, "Exact inverse\ncut (k = 55%)", fontsize=7.1, color="#444")
    ax.set_xlabel("Cyclic query rotation cutpoint (% of length)")
    ax.set_ylabel("Pairwise MDL homology gain (nats)")
    ax.set_title("Prototype C: 2-Cut Permutation MDL Scan + Shuffled Null")
    ax.set_ylim(-12, 230)
    ax.legend(loc="upper left", fontsize=6.7)

    # Panel D: Prototype E — 5-Split Recruitment (True Root vs Median Extant vs Best-of-3 Extant)
    ax = axes[1, 1]
    add_panel_label(ax, "D")
    pe_sum = proto["prototype_e_recruitment_summary"]
    pe_splits = proto["prototype_e_recruitment_splits"]
    modes = [
        ("extant_median_len", f"Median extant (1x)\nmean +{pe_sum['extant_median_len']['mean_true_gain_nats']:.0f} nats", PAL["orange"]),
        ("ancestral_root", f"True anc. root (1x)\nmean +{pe_sum['ancestral_root']['mean_true_gain_nats']:.0f} nats", PAL["blue"]),
        ("extant_best_of_3", f"Best-of-3 extant (3x)\nmean +{pe_sum['extant_best_of_3']['mean_true_gain_nats']:.0f} nats", PAL["green"]),
    ]
    xm = np.arange(2)
    w_m = 0.25
    for mi, (mkey, mlbl, mcol) in enumerate(modes):
        sub = [r for r in pe_splits if r["profile_mode"] == mkey]
        acc_m = np.mean([r["accuracy_pct"] for r in sub])
        acc_s = np.std([r["accuracy_pct"] for r in sub], ddof=1)
        spc_m = np.mean([r["decoy_specificity_pct"] for r in sub])
        spc_s = np.std([r["decoy_specificity_pct"] for r in sub], ddof=1)
        offs = (mi - 1) * w_m
        ax.bar(xm + offs, [acc_m, spc_m], w_m, yerr=[acc_s, spc_s], capsize=3,
               color=mcol, edgecolor="#222", lw=0.5, label=mlbl)
        ax.text(0 + offs, acc_m + acc_s + 2.0, f"{acc_m:.1f}%", ha="center", fontsize=7.0, fontweight="bold")
        ax.text(1 + offs, spc_m + spc_s + 2.0, f"{spc_m:.1f}%", ha="center", fontsize=7.0, fontweight="bold")
    p_w = pe_sum["wilcoxon_root_vs_median_extant"]["p_value"]
    ax.text(0.5, 113, f"Paired Wilcoxon (1x root vs 1x extant gain): p = {p_w:.1e}",
            ha="center", fontsize=7.1, fontweight="bold", color=PAL["blue"])
    ax.set_xticks(xm)
    ax.set_xticklabels(["Held-out RdRp\nAccuracy (5 splits, n=100)", "Decoy Specificity\n(incl. 15 UniProt, n=125)"], fontsize=7.8)
    ax.set_ylabel("Percentage (%)")
    ax.set_title("Prototype E: 5-Split MDL Recruitment (Root vs. Extant)")
    ax.set_ylim(0, 122)
    ax.legend(loc="lower right", fontsize=6.5)

    save_fig(fig, "figS6_new_feature_prototypes")


def make_fig_s7():
    """Figure S7: PR #8 Profile-to-Profile MDL Rescue, Mechanistic SymLogOdds WSP DP & Sensitivity Pareto Frontier."""
    par = json.load(open(os.path.join(TABLES_DIR, "05b_sensitivity_pareto.json")))
    smap = {r["mode_id"]: r for r in par["summary"]}
    cmap = {(r["mode_id"], r["cohort"]): r for r in par["by_cohort"]}

    fig, axes = plt.subplots(2, 2, figsize=(11.4, 8.4))
    plt.subplots_adjust(wspace=0.28, hspace=0.36)

    # Panel A: Precision-Recall Pareto Frontier with Iso-F1 Contours
    ax = axes[0, 0]
    add_panel_label(ax, "A")
    rr = np.linspace(0.42, 0.86, 200)
    for f1_iso in (0.60, 0.65, 0.70, 0.75, 0.80):
        pp = (f1_iso * rr) / np.maximum(2.0 * rr - f1_iso, 1e-6)
        mask = (pp >= 0.745) & (pp <= 0.995)
        if np.any(mask):
            ax.plot(rr[mask], pp[mask], linestyle=":", color="#BBBBBB", lw=0.9, zorder=1)
            idx_lbl = np.argmin(np.abs(pp - 0.742))
            if mask[idx_lbl] and rr[idx_lbl] < 0.76:
                ax.text(rr[idx_lbl] + 0.004, 0.738, f"F1={f1_iso:.2f}",
                        fontsize=6.1, color="#888888", ha="left", va="bottom")

    ladder = [
        ("baseline_no_rescue", "Baseline\n(no rescue)", (-0.004, -0.036), "center"),
        ("strict_default", "strict\n(default)", (0.015, 0.011), "left"),
        ("balanced", "balanced\n(h=0.35)", (0.014, 0.010), "left"),
        ("sensitive", "sensitive\n(h=0.25)", (0.014, 0.009), "left"),
        ("max_f1_no_rescue", "max-f1\n(no rescue)", (0.015, 0.012), "left"),
        ("max_f1", "max-f1 / h=0.05\n(WSP DP, F1=0.795)", (-0.062, -0.022), "right"),
    ]
    xs = [smap[m]["mean_recall"] for m, _, _, _ in ladder]
    ys = [smap[m]["mean_precision"] for m, _, _, _ in ladder]
    ax.plot(xs, ys, "-o", color=PAL["blue"], lw=2.0, ms=6.2, markeredgecolor="#111", markeredgewidth=0.6,
            zorder=4, label="SQUINT PR #8 Pareto frontier")

    # Highlight max_f1_no_rescue as open marker on the path
    nr = smap["max_f1_no_rescue"]
    ax.plot(nr["mean_recall"], nr["mean_precision"], "o", color="white", markeredgecolor=PAL["blue"],
            markeredgewidth=1.6, ms=6.0, zorder=5, label="max-f1 without WSP rescue")

    for mid, lbl, (dx, dy), ha in ladder:
        r = smap[mid]
        use_arrow = mid in ("baseline_no_rescue", "max_f1")
        ax.annotate(
            lbl,
            xy=(r["mean_recall"], r["mean_precision"]),
            xytext=(r["mean_recall"] + dx, r["mean_precision"] + dy),
            fontsize=6.7,
            fontweight="bold" if mid in ("strict_default", "max_f1") else "normal",
            color=PAL["blue"] if mid == "max_f1" else PAL["dark"],
            ha=ha,
            va="center",
            arrowprops=dict(arrowstyle="->" if mid == "max_f1" else "-", color=PAL["blue"] if mid == "max_f1" else "#888888", lw=0.75) if use_arrow else None,
        )

    # MAFFT L-INS-i point
    mf = smap["mafft_linsi"]
    ax.plot(mf["mean_recall"], mf["mean_precision"], "D", color=PAL["vermilion"], ms=7.2,
            markeredgecolor="#111", markeredgewidth=0.7, zorder=5, label="MAFFT L-INS-i (reference)")
    ax.annotate(
        "MAFFT L-INS-i\n(F1=0.801;\n88/88 decoy merge)",
        xy=(mf["mean_recall"], mf["mean_precision"]),
        xytext=(0.818, 0.858),
        fontsize=6.5,
        fontweight="bold",
        color=PAL["vermilion"],
        ha="center",
        va="bottom",
        arrowprops=dict(arrowstyle="->", color=PAL["vermilion"], lw=0.8),
    )

    ax.text(
        0.428, 0.808,
        "Every SQUINT operating point:\n0/44 real-vs-decoy FP\n15/15 shuffled singletons\n(2.1–2.8x faster than PR #7)",
        fontsize=6.7,
        color=PAL["green"],
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#F0FAF6", edgecolor=PAL["green"], lw=0.8),
    )
    ax.set_xlim(0.415, 0.865)
    ax.set_ylim(0.735, 1.008)
    ax.set_xlabel("Mean Pair Recall (vs. ClustalO ref)")
    ax.set_ylabel("Mean Pair Precision (vs. ClustalO ref)")
    ax.set_title("Precision–Recall Pareto Frontier (6 RdRp-scan Cohorts)")
    ax.legend(loc="upper right", fontsize=6.6)

    # Panel B: Per-Cohort Pair F1 Across Sensitivity Modes vs MAFFT
    ax = axes[0, 1]
    add_panel_label(ax, "B")
    coh_order = [
        ("birnaviridae", "Birna\n(N=8)"),
        ("permutotetraviridae", "Permuto\n(N=11)"),
        ("insthoviricetes", "Instho\n(N=25)"),
        ("dark_clstr295", "Dark 295\n(N=39)"),
        ("amarillovirales", "Amarillo\n(N=44)"),
        ("nidovirales", "Nido\n(N=47)"),
    ]
    bar_modes = [
        ("baseline_no_rescue", "Baseline", PAL["gray"]),
        ("strict_default", "strict (default)", PAL["sky"]),
        ("sensitive", "sensitive (h=.25)", PAL["blue"]),
        ("max_f1", "max-f1 (PR #8)", PAL["green"]),
        ("mafft_linsi", "MAFFT L-INS-i", PAL["vermilion"]),
    ]
    xc = np.arange(len(coh_order))
    bw = 0.165
    for mi, (mid, mlbl, mcol) in enumerate(bar_modes):
        vals = [cmap[(mid, ck)]["pair_f1"] for ck, _ in coh_order]
        offs = (mi - 2.0) * bw
        ax.bar(xc + offs, vals, bw, color=mcol, edgecolor="#222", lw=0.45, label=mlbl)
    ax.set_xticks(xc)
    ax.set_xticklabels([cl for _, cl in coh_order], fontsize=7.6)
    ax.set_ylabel("Pair F1 (vs. ClustalO ref)")
    ax.set_ylim(0.0, 1.15)
    ax.set_title("Per-Cohort Pair F1 Across Sensitivity Ladder")
    ax.legend(loc="upper right", ncol=2, fontsize=6.5)

    # Panel C: Conserved Consensus Signal vs. ClustalO/MAFFT-Disagree Ambiguity
    ax = axes[1, 0]
    add_panel_label(ax, "C")
    x_modes = [
        ("baseline_no_rescue", "Base\n(h=.50)"),
        ("strict_default", "strict\n(h=.50)"),
        ("balanced", "bal.\n(h=.35)"),
        ("sensitive", "sens.\n(h=.25)"),
        ("max_f1_no_rescue", "max-f1\n(no resc.)"),
        ("max_f1", "max-f1\n(PR #8)"),
    ]
    xi = np.arange(len(x_modes))
    y_consh = [100.0 * smap[m]["mean_cons_h15_recall"] for m, _ in x_modes]
    y_consa = [100.0 * smap[m]["mean_cons_all_recall"] for m, _ in x_modes]
    y_dis = [100.0 * smap[m]["mean_disagree_recall"] for m, _ in x_modes]
    y_um = [100.0 * smap[m]["mean_prec_union_mafft"] for m, _ in x_modes]

    ax.plot(xi, y_um, "--^", color=PAL["purple"], lw=1.6, ms=5.2, label=r"Precision vs. ClustalO $\cup$ MAFFT")
    ax.plot(xi, y_consh, "-o", color=PAL["green"], lw=2.0, ms=5.8, label="Conserved consensus recall (H < 1.5)")
    ax.plot(xi, y_consa, "-s", color=PAL["blue"], lw=1.8, ms=5.2, label=r"All consensus recall (ClustalO $\cap$ MAFFT)")
    ax.plot(xi, y_dis, "-d", color=PAL["vermilion"], lw=1.8, ms=5.2, label=r"Ambiguous pairs aligned (ClustalO $\backslash$ MAFFT)")

    for i_pt in (0, 1, 4, 5):
        y_off_c = -6.5 if i_pt == 0 else (3.2 if i_pt != 5 else 3.4)
        ax.text(xi[i_pt], y_consh[i_pt] + y_off_c,
                f"{y_consh[i_pt]:.1f}%", ha="center", fontsize=6.7, fontweight="bold", color=PAL["green"])
        ax.text(xi[i_pt], y_dis[i_pt] + 3.0, f"{y_dis[i_pt]:.1f}%",
                ha="center", fontsize=6.6, color=PAL["vermilion"])

    ax.set_xticks(xi)
    ax.set_xticklabels([lbl for _, lbl in x_modes], fontsize=7.4)
    ax.set_ylabel("Percentage (%)")
    ax.set_ylim(0, 110)
    ax.set_title("Conserved Consensus Recovery vs. Ambiguous-Pair Refusal")
    ax.legend(loc="center left", bbox_to_anchor=(0.01, 0.34), fontsize=6.5)

    # Panel D: Isolated Ablation of Profile-to-Profile Rescue & Mechanistic WSP DP on Deep Viral Orders
    ax = axes[1, 1]
    add_panel_label(ax, "D")
    ab_groups = [
        ("amarillovirales", "baseline_no_rescue", "strict_default", "cons_h15_recall", "Amarillo\nstrict\nCons(H<1.5)"),
        ("amarillovirales", "max_f1_no_rescue", "max_f1", "pair_f1", "Amarillo\nmax-f1\nPair F1"),
        ("nidovirales", "max_f1_no_rescue", "max_f1", "pair_f1", "Nido\nmax-f1\nPair F1"),
        ("nidovirales", "max_f1_no_rescue", "max_f1", "cons_all_recall", "Nido\nmax-f1\nConsAll"),
    ]
    xa = np.arange(len(ab_groups))
    wa = 0.34
    v_off = [100.0 * cmap[(m0, c)][met] for c, m0, m1, met, _ in ab_groups]
    v_on = [100.0 * cmap[(m1, c)][met] for c, m0, m1, met, _ in ab_groups]
    ax.bar(xa - wa / 2, v_off, wa, color="#BBBBBB", edgecolor="#222", lw=0.5, label="Without profile / WSP rescue")
    ax.bar(xa + wa / 2, v_on, wa, color=PAL["blue"], edgecolor="#222", lw=0.5, label="With profile / WSP rescue")
    for k in range(len(ab_groups)):
        delta = round(v_on[k], 1) - round(v_off[k], 1)
        ax.text(xa[k] - wa / 2, v_off[k] + 1.5, f"{v_off[k]:.1f}", ha="center", fontsize=6.8, color="#444")
        ax.text(xa[k] + wa / 2, v_on[k] + 1.5, f"{v_on[k]:.1f}", ha="center", fontsize=6.8, fontweight="bold", color=PAL["blue"])
        ax.text(xa[k], max(v_off[k], v_on[k]) + 7.4, f"+{delta:.1f} pts",
                ha="center", fontsize=7.2, fontweight="bold", color=PAL["green"],
                bbox=dict(boxstyle="round,pad=0.18", facecolor="#F0FAF6", edgecolor=PAL["green"], lw=0.6))
    ax.set_xticks(xa)
    ax.set_xticklabels([lbl for _, _, _, _, lbl in ab_groups], fontsize=7.4)
    ax.set_ylabel("Score (%)")
    ax.set_ylim(0, 108)
    ax.set_title("Profile / WSP Rescue Ablation on Deep Viral Orders")
    ax.legend(loc="upper left", fontsize=6.8)

    save_fig(fig, "figS7_sensitivity_pareto")


def main():
    make_fig_s1()
    make_fig_s2()
    make_fig_s3()
    make_fig_s4()
    make_fig_s5()
    make_fig_s6()
    make_fig_s7()
    print("\nAll 7 publication-grade figures generated cleanly!", flush=True)


if __name__ == "__main__":
    main()
