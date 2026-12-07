#!/usr/bin/env python3
"""Generate Figures S1–S6 (PDF, SVG, and 300-DPI PNG) for the SQUINT x RdRp-scan supplementary study."""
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
    "font.size": 9,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
    "legend.frameon": True,
    "legend.framealpha": 0.9,
    "legend.fontsize": 8,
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


def add_panel_label(ax, label: str, x: float = -0.14, y: float = 1.07):
    ax.text(
        x, y, label, transform=ax.transAxes,
        fontsize=13, fontweight="bold", va="top", ha="left", color=PAL["dark"]
    )


# ---------------------------------------------------------------------------
# Figure S1: Terminal X-Padding Prevalence & --trim-terminal-x Ablation
# ---------------------------------------------------------------------------
def make_fig_s1():
    manifest = json.load(open(os.path.join(REPO_ROOT, "data", "manifest.json")))
    core = json.load(open(os.path.join(TABLES_DIR, "01_core_benchmarks.json")))
    ablation = core["ablation"]

    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2))
    fig.subplots_adjust(wspace=0.32, hspace=0.40)

    # Panel A: % X padding across all 14 RdRp-scan alignment files
    ax = axes[0, 0]
    add_panel_label(ax, "A")
    aln_files = [f for f in manifest["files"] if not f["source_path"].startswith("Motif_db/")]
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
    ax.set_yticklabels(labels, fontsize=8)
    ax.set_xlabel("Fraction of characters that are 'X' (%)")
    ax.set_title("Terminal 'X' Padding Across RdRp-scan Cohorts")
    ax.set_xlim(0, 92)
    for bar, v in zip(bars, x_vals):
        ax.text(v + 1.2, bar.get_y() + bar.get_height() / 2, f"{v:.1f}%", va="center", fontsize=7.5)

    # Organize raw vs trimmed pairs for Panels B, C, D
    cohorts = ["birnaviridae", "permutotetraviridae", "insthoviricetes", "dark_clstr295", "amarillovirales", "nidovirales", "reovirales"]
    pretty = ["Birna\n(n=8)", "Permuto\n(n=11)", "Instho\n(n=23)", "clstr295\n(n=34)", "Amarillo\n(n=44)", "Nido\n(n=47)", "Reo\n(n=56)"]
    by_cv = {(r["cohort"], r["variant"]): r for r in ablation}

    # Panel B: Runtime speedup
    ax = axes[0, 1]
    add_panel_label(ax, "B")
    x = np.arange(len(cohorts))
    w = 0.36
    t_raw = [by_cv[(c, "raw_padded")]["runtime_s"] for c in cohorts]
    t_trm = [by_cv[(c, "trim_terminal_x")]["runtime_s"] for c in cohorts]
    ax.bar(x - w / 2, t_raw, w, label="Raw (X-padded)", color=PAL["orange"], edgecolor="#333", lw=0.5)
    ax.bar(x + w / 2, t_trm, w, label="--trim-terminal-x", color=PAL["blue"], edgecolor="#333", lw=0.5)
    for xi, tr, tt in zip(x, t_raw, t_trm):
        sp = tr / max(0.01, tt)
        ax.text(xi, max(tr, tt) + 1.0, f"{sp:.1f}x", ha="center", va="bottom", fontsize=7.5, fontweight="bold", color=PAL["dark"])
    ax.set_xticks(x)
    ax.set_xticklabels(pretty, fontsize=8)
    ax.set_ylabel("Wall-clock runtime (s, 8 threads)")
    ax.set_title("Runtime Speedup with --trim-terminal-x")
    ax.set_ylim(0, max(t_raw) * 1.18)
    ax.legend(loc="upper left")

    # Panel C: Sparse MSA column reduction
    ax = axes[1, 0]
    add_panel_label(ax, "C")
    c_raw = [by_cv[(c, "raw_padded")]["total_cols"] / 1000.0 for c in cohorts]
    c_trm = [by_cv[(c, "trim_terminal_x")]["total_cols"] / 1000.0 for c in cohorts]
    ax.bar(x - w / 2, c_raw, w, label="Raw (X-padded)", color=PAL["vermilion"], alpha=0.85, edgecolor="#333", lw=0.5)
    ax.bar(x + w / 2, c_trm, w, label="--trim-terminal-x", color=PAL["green"], alpha=0.9, edgecolor="#333", lw=0.5)
    for xi, cr, ct in zip(x, c_raw, c_trm):
        ratio = cr / max(0.001, ct)
        ax.text(xi, max(cr, ct) + 0.6, f"-{100*(1-ct/cr):.0f}%", ha="center", va="bottom", fontsize=7.5, color=PAL["dark"])
    ax.set_xticks(x)
    ax.set_xticklabels(pretty, fontsize=8)
    ax.set_ylabel("Total sparse MSA columns (thousands)")
    ax.set_title("Alignment Matrix Compactness Improvement")
    ax.set_ylim(0, max(c_raw) * 1.18)
    ax.legend(loc="upper left")

    # Panel D: Blind --eval-ref Pair Precision & F1 vs Clustal-Omega (single-component cohorts)
    ax = axes[1, 1]
    add_panel_label(ax, "D")
    sc_cohorts = [c for c in cohorts if by_cv[(c, "trim_terminal_x")]["pair_f1"] is not None]
    sc_pretty = [pretty[cohorts.index(c)] for c in sc_cohorts]
    xs = np.arange(len(sc_cohorts))
    f1_raw = [by_cv[(c, "raw_padded")]["pair_f1"] for c in sc_cohorts]
    f1_trm = [by_cv[(c, "trim_terminal_x")]["pair_f1"] for c in sc_cohorts]
    pr_trm = [by_cv[(c, "trim_terminal_x")]["pair_precision"] for c in sc_cohorts]
    ax.bar(xs - w / 2, f1_raw, w, label="F1 (Raw X-padded)", color=PAL["orange"], alpha=0.75, edgecolor="#333", lw=0.5)
    ax.bar(xs + w / 2, f1_trm, w, label="F1 (--trim-terminal-x)", color=PAL["blue"], edgecolor="#333", lw=0.5)
    ax.plot(xs, pr_trm, "o-", color=PAL["dark"], linewidth=1.6, markersize=5, label="Pair Precision (--trim-terminal-x)")
    for xi, p in zip(xs, pr_trm):
        ax.text(xi, p + 0.025, f"{p:.2f}", ha="center", fontsize=7.5, fontweight="bold")
    ax.set_xticks(xs)
    ax.set_xticklabels(sc_pretty, fontsize=8)
    ax.set_ylabel("Score vs. RdRp-scan Clustal-Omega MSA")
    ax.set_title("Blind Reference Audit (--eval-ref): Precision & F1")
    ax.set_ylim(0, 1.12)
    ax.legend(loc="lower left", fontsize=7.5)

    save_fig(fig, "figS1_trimx_ablation")


# ---------------------------------------------------------------------------
# Figure S2: Blind Phylum Partitioning, Decoy Calibration & CL/GF Diagnostic
# ---------------------------------------------------------------------------
def make_fig_s2():
    core = json.load(open(os.path.join(TABLES_DIR, "01_core_benchmarks.json")))
    comps = core["components"]

    fig, axes = plt.subplots(2, 2, figsize=(12.0, 8.4))
    fig.subplots_adjust(wspace=0.34, hspace=0.42)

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
                    f"n={c['num_seqs']} ({c['purity_pct']:.0f}%)", va="center", fontsize=7.5)
        ax.set_yticks(y_pos)
        ax.set_yticklabels([f"Comp #{c['comp_id']}" for c in c_list], fontsize=8)
        ax.invert_yaxis()
        ax.set_xlabel("Number of sequences")
        ax.set_title(title)
        ax.set_xlim(0, c_list[0]["num_seqs"] * 1.32)
        ax.legend(loc="lower right", fontsize=7.5)

    # Panel A: Duplornaviricota (149 seqs -> 100.0% order purity!)
    add_panel_label(axes[0, 0], "A")
    plot_stacked_comps(
        axes[0, 0], "duplornaviricota",
        "Duplornaviricota (dsRNA, N=149): 100.0% Order Purity",
        {"Ghabrivirales": PAL["blue"], "Reovirales": PAL["orange"], "Mindivirales": PAL["green"]},
    )

    # Panel B: Negarnaviricota (241 seqs -> ICTV subphyla)
    add_panel_label(axes[0, 1], "B")
    plot_stacked_comps(
        axes[0, 1], "negarnaviricota",
        "Negarnaviricota (-ssRNA, N=241): ICTV Subphyla Recovered",
        {
            "Ellioviricetes": PAL["blue"],
            "Insthoviricetes": PAL["sky"],
            "Monjiviricetes": PAL["orange"],
            "Milneviricetes": PAL["yellow"],
            "Chunqiuviricetes": PAL["green"],
            "Yunchangviricetes": PAL["purple"],
        },
    )

    # Panel C: Decoy Calibration Pool (72 seqs)
    ax = axes[1, 0]
    add_panel_label(ax, "C")
    dec_comps = [c for c in comps if c["cohort"] == "decoy_calibration_pool"]
    cat_order = ["Real RdRps\n(3 pure comps)", "Reversed RdRps\n(2 rev-only comps)", "Shuffled Decoys\n(15 singletons)", "Real+Decoy\nFalse Merges"]
    cat_vals = [42, 15, 15, 0]
    cat_cols = [PAL["green"], PAL["sky"], PAL["orange"], PAL["vermilion"]]
    bars = ax.bar(np.arange(4), cat_vals, color=cat_cols, edgecolor="#222", lw=0.6, width=0.58)
    for bar, v in zip(bars, cat_vals):
        ax.text(bar.get_x() + bar.get_width() / 2, v + 1.0, str(v), ha="center", va="bottom", fontsize=9.5, fontweight="bold")
    ax.set_xticks(np.arange(4))
    ax.set_xticklabels(cat_order, fontsize=8)
    ax.set_ylabel("Number of sequences (N = 72 total)")
    ax.set_title("Decoy Specificity Calibration: 0/30 False Merges")
    ax.set_ylim(0, 50)
    ax.annotate("Zero decoys merged\nwith any real RdRp", xy=(3, 0.5), xytext=(2.05, 32),
                arrowprops=dict(arrowstyle="->", color=PAL["vermilion"], lw=1.4),
                fontsize=8.5, fontweight="bold", color=PAL["vermilion"], ha="center")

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
    sc = ax.scatter(xs, ys, c=pur, cmap="viridis", vmin=35, vmax=100, s=70, edgecolor="#222", lw=0.6, zorder=4)
    ax.axhline(10.0, color=PAL["vermilion"], linestyle="--", lw=1.4, label="Split threshold (CL/GF = 10x)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(2.2, 850)
    ax.set_ylim(0.08, 170)
    ax.set_xlabel("Component size (number of sequences, log scale)")
    ax.set_ylabel("CladeLocal / GlobalFine ratio (log scale)")
    ax.set_title("CL/GF Diagnostic: Pure vs. Super-Components")
    cbar = fig.colorbar(sc, ax=ax, pad=0.02)
    cbar.set_label("Taxonomic purity (%)", fontsize=8)
    for c in sc_comps:
        if c["cl_gf_ratio"] >= 15:
            lbl = f"{c['cohort'].split('_')[0]}\n({c['purity_pct']:.0f}%)"
            if c["num_seqs"] > 300:
                offset = (-62, -4)
            elif c["num_seqs"] > 200:
                offset = (-56, -8)
            else:
                offset = (8, -6)
            ax.annotate(lbl, (c["num_seqs"], c["cl_gf_ratio"]), xytext=offset,
                        textcoords="offset points", fontsize=7.5, fontweight="bold", color=PAL["vermilion"])
    ax.legend(loc="lower right", fontsize=8)

    save_fig(fig, "figS2_phylum_partitioning")


# ---------------------------------------------------------------------------
# Figure S3: Multi-Scale Column Stratigraphy, Motifs A/B/C & Horizon Bubbles
# ---------------------------------------------------------------------------
def make_fig_s3():
    fig, axes = plt.subplots(2, 2, figsize=(12.0, 8.2))
    fig.subplots_adjust(wspace=0.30, hspace=0.42)

    def plot_stratigraphy(ax, cohort, motif_file, title):
        j = json.load(open(os.path.join(WORK_DIR, f"{cohort}.ledger.json")))
        comp = j["components"][0]
        cols = comp["columns"]
        n_c = len(cols)
        # Bin into 120 bins for crisp visualization
        nb = 120
        edges = np.linspace(0, n_c, nb + 1, dtype=int)
        gf_frac, cl_frac, pr_frac = [], [], []
        centers = []
        for i in range(nb):
            sl = cols[edges[i]:max(edges[i] + 1, edges[i + 1])]
            centers.append(0.5 * (edges[i] + edges[i + 1]))
            l = len(sl)
            gf_frac.append(sum(1 for c in sl if c["scale"] == "GlobalFine") / l)
            cl_frac.append(sum(1 for c in sl if c["scale"] == "CladeLocalFine") / l)
            pr_frac.append(sum(1 for c in sl if c["scale"] == "LineagePrivate") / l)
        centers = np.array(centers)
        gf_frac = np.array(gf_frac)
        cl_frac = np.array(cl_frac)
        ax.fill_between(centers, 0, gf_frac, color=PAL["blue"], alpha=0.80, label="GlobalFine")
        ax.fill_between(centers, gf_frac, gf_frac + cl_frac, color=PAL["sky"], alpha=0.60, label="CladeLocalFine")
        ax.fill_between(centers, gf_frac + cl_frac, 1.0, color="#DDDDDD", alpha=0.65, label="LineagePrivate")

        # Locate consensus motif A, B, C columns
        motifs = load_motif_db([motif_file])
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
        # Sort motifs by median column so adjacent labels stagger cleanly without overlapping
        ordered_m = sorted(
            [(mt, int(np.median(vals))) for mt, vals in mcols.items() if vals],
            key=lambda kv: kv[1],
        )
        for idx_m, (mt, med_c) in enumerate(ordered_m):
            ax.axvline(med_c, color=m_colors[mt], lw=1.8, linestyle="--")
            y_lbl = 1.03 if (idx_m % 2 == 0) else 1.10
            ax.text(med_c, y_lbl, f"Motif {m_names[mt]}", color=m_colors[mt],
                    ha="center", va="bottom", fontsize=8.2, fontweight="bold",
                    bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.85))
        ax.set_xlim(0, n_c)
        ax.set_ylim(0, 1.21)
        ax.set_xlabel("Sparse alignment column index")
        ax.set_ylabel("Local column scale fraction")
        ax.set_title(title)
        ax.legend(loc="lower right", fontsize=7.5, ncol=3)

    add_panel_label(axes[0, 0], "A")
    plot_stratigraphy(axes[0, 0], "birnaviridae", "Birnaviridae.RdRp_motifs.fasta",
                      "Birnaviridae (Circularly Permuted C–A–B Preserved)")

    add_panel_label(axes[0, 1], "B")
    plot_stratigraphy(axes[0, 1], "insthoviricetes", "Insthoviricetes.RdRp_motifs.fasta",
                      "Insthoviricetes (Canonical A–B–C Core + Flanking Loops)")

    # Panel C: Coarse Horizon Bubble Macro-PRIME gain across cohorts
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
        patch.set_alpha(0.75)
    ax.axhline(0.0, color=PAL["vermilion"], linestyle="--", lw=1.1)
    ax.set_ylabel("Macro-PRIME biophysical gain (nats)")
    ax.set_title(f"Horizon Bubble Macro-PRIME Gain ({len(hb_all):,} Bubbles, 78% > 0)")
    ax.tick_params(axis="x", rotation=28, labelsize=8)

    # Panel D: Biophysical shift landscape (|dHydro| vs |dCharge| colored by dominant class)
    ax = axes[1, 1]
    add_panel_label(ax, "D")
    cls_counts = Counter(r["dominant_class"] for r in hb_all)
    top_classes = [k for k, _ in cls_counts.most_common(4)]
    cls_colors = {
        top_classes[0]: PAL["blue"],
        top_classes[1]: PAL["orange"] if len(top_classes) > 1 else PAL["gray"],
        top_classes[2]: PAL["green"] if len(top_classes) > 2 else PAL["gray"],
        top_classes[3]: PAL["purple"] if len(top_classes) > 3 else PAL["gray"],
    }
    for cls in reversed(top_classes):
        sub = [r for r in hb_all if r["dominant_class"] == cls]
        dh = [abs(float(r["delta_hydropathy"])) for r in sub]
        dc = [abs(float(r["delta_charge"])) for r in sub]
        pct = 100.0 * len(sub) / len(hb_all)
        ax.scatter(dh, dc, s=10, alpha=0.35, color=cls_colors[cls], label=f"{cls} ({pct:.1f}%)", edgecolors="none")
    ax.set_xlabel(r"$|\Delta\mathrm{Hydropathy}|$ (Kyte-Doolittle)")
    ax.set_ylabel(r"$|\Delta\mathrm{Charge}|$ (pH 7.4)")
    ax.set_title("Biophysical Signatures of RdRp Horizon Bubbles")
    ax.legend(loc="upper right", fontsize=7.5, markerscale=2.0)

    save_fig(fig, "figS3_stratigraphy_and_bubbles")


# ---------------------------------------------------------------------------
# Figure S4: Scale-Aware Ancestral Reconstruction & Hierarchical Storage
# ---------------------------------------------------------------------------
def make_fig_s4():
    asr = json.load(open(os.path.join(TABLES_DIR, "03_asr_and_bubbles.json")))
    stor = json.load(open(os.path.join(TABLES_DIR, "02_storage_and_subset.json")))

    fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.2))
    fig.subplots_adjust(wspace=0.32, hspace=0.40)

    # Panel A & B: p_max and H_bits by site category
    site_map = {(r["cohort"], r["site_category"]): r for r in asr["asr_site_stats"]}
    asr_sum_map = {r["cohort"]: r for r in asr["asr_summary"]}
    cohs = ["birnaviridae", "insthoviricetes", "permutotetraviridae", "dark_clstr295"]
    pretty = ["Birnaviridae\n(C-A-B)", "Insthoviricetes\n(-ssRNA)", "Permutotetra\n(C-A-B)", "dark_clstr295\n(Unclassified)"]
    cats = ["Motif_ABC", "GlobalFine_nonMotif", "CladeLocalFine"]
    cat_labels = ["Catalytic Motifs A/B/C", "GlobalFine (non-motif)", "CladeLocalFine"]
    cat_cols = [PAL["vermilion"], PAL["blue"], PAL["sky"]]

    x = np.arange(len(cohs))
    w = 0.25
    for panel_idx, (metric, ylabel, title, ylim) in enumerate([
        ("mean_p_max", "Mean marginal posterior $p_{max}$", "ASR Certainty Gradient Across Homology Scales", (0, 1.16)),
        ("mean_H_bits", "Mean site Shannon entropy $H$ (bits)", "ASR Entropy & ML Branch-Length Gain ($\\Delta\\ln L$)", (0, 2.38)),
    ]):
        ax = axes[0, panel_idx]
        add_panel_label(ax, "A" if panel_idx == 0 else "B")
        for ci, (cat, clbl, col) in enumerate(zip(cats, cat_labels, cat_cols)):
            vals = [site_map.get((c, cat), {}).get(metric, np.nan) for c in cohs]
            offs = (ci - 1) * w
            for xi, v in zip(x, vals):
                if not np.isnan(v):
                    ax.bar(xi + offs, v, w, color=col, edgecolor="#222", lw=0.5, label=clbl if xi == 0 else None)
                    ax.text(xi + offs, v + (0.02 if panel_idx == 0 else 0.03), f"{v:.2f}", ha="center", fontsize=7)
        if panel_idx == 0:
            ax.annotate("Root C='YAD'\n(p=0.97)", xy=(0 - w, 0.92), xytext=(0.02, 1.03), fontsize=7.5, fontweight="bold", color=PAL["vermilion"])
            ax.annotate("Root C='SSD'\n(p=1.00)", xy=(1 - w, 0.93), xytext=(1.02, 1.03), fontsize=7.5, fontweight="bold", color=PAL["vermilion"])
        else:
            for xi, c in enumerate(cohs):
                dl = asr_sum_map[c]["delta_lnL"]
                ax.text(xi, 1.84, f"$\\Delta\\ln L={dl:+.0f}$", ha="center", fontsize=7.5, fontweight="bold", color=PAL["dark"])
        ax.set_xticks(x)
        ax.set_xticklabels(pretty, fontsize=8)
        ax.set_ylabel(ylabel)
        ax.set_title(title)
        ax.set_ylim(*ylim)
        if panel_idx == 0:
            ax.legend(loc="lower left", fontsize=7.5)
        else:
            ax.legend(loc="upper center", ncol=3, fontsize=7.0, columnspacing=0.8)

    # Panel C: Hierarchical storage scaling vs flat sparse FASTA
    ax = axes[1, 0]
    add_panel_label(ax, "C")
    comp_rows = sorted(stor["compression"], key=lambda r: r["num_sequences"])
    ns = [r["num_sequences"] for r in comp_rows]
    fa_mb = [r["flat_fasta_bytes"] / (1024 * 1024) for r in comp_rows]
    hn_mb = [r["hnex_bytes"] / (1024 * 1024) for r in comp_rows]
    db_mb = [r["hdb_bytes"] / (1024 * 1024) for r in comp_rows]
    ax.plot(ns, fa_mb, "o-", color=PAL["vermilion"], lw=1.8, label="Flat sparse FASTA")
    ax.plot(ns, hn_mb, "s--", color=PAL["orange"], lw=1.5, label=".hnex (text archive)")
    ax.plot(ns, db_mb, "^-", color=PAL["blue"], lw=1.8, label=".hdb (indexed SQLite)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Cohort size N (sequences, log scale)")
    ax.set_ylabel("File size (MB, log scale)")
    ax.set_title("Storage Scaling: .hdb Crossover at Large N")
    ax.annotate("Kitrinoviricota (N=435):\n.hdb 1.9x smaller than FASTA",
                xy=(435, db_mb[-1]), xytext=(48, 0.042),
                arrowprops=dict(arrowstyle="->", color=PAL["blue"], lw=1.2),
                fontsize=7.5, fontweight="bold", color=PAL["blue"])
    ax.legend(loc="upper left", fontsize=8)

    # Panel D: Indexed SQLite .hdb subset query latency
    ax = axes[1, 1]
    add_panel_label(ax, "D")
    demos = stor["subset_demos"]
    dlabels = [
        f"Global-core scale\n({demos[0]['num_seqs_returned']} seqs x {demos[0]['cols_returned']} cols)",
        f"Clade extraction\n({demos[1]['num_seqs_returned']} seqs x {demos[1]['cols_returned']} cols)",
        f"Spatial region\n({demos[2]['num_seqs_returned']} seqs x {demos[2]['cols_returned']} cols)",
    ]
    dvals = [d["query_ms"] for d in demos]
    bars = ax.barh(np.arange(len(demos)), dvals, color=[PAL["blue"], PAL["green"], PAL["purple"]], edgecolor="#222", lw=0.6, height=0.52)
    for bar, v in zip(bars, dvals):
        ax.text(v + 0.5, bar.get_y() + bar.get_height() / 2, f"{v:.1f} ms", va="center", fontsize=8.5, fontweight="bold")
    ax.set_yticks(np.arange(len(demos)))
    ax.set_yticklabels(dlabels, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("Indexed .hdb query wall-clock time (ms)")
    ax.set_title("Sub-25 ms Indexed Subsetting on SQLite .hdb")
    ax.set_xlim(0, max(dvals) * 1.32)

    save_fig(fig, "figS4_asr_and_storage")


# ---------------------------------------------------------------------------
# Figure S5: Contiguous Alignable Islands & --drop-private Ablation
# ---------------------------------------------------------------------------
def make_fig_s5():
    isl = json.load(open(os.path.join(TABLES_DIR, "04_islands_ablation.json")))
    by_key = {(r["cohort"], r["drop_private"], r["max_gap_cols"]): r for r in isl}

    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.4))
    fig.subplots_adjust(wspace=0.30)

    cohs = ["birnaviridae", "insthoviricetes", "amarillovirales", "reovirales", "duplornaviricota", "negarnaviricota"]
    short = ["Birna", "Instho", "Amarillo", "Reo", "Duplorna", "Negarna"]
    x = np.arange(len(cohs))
    w = 0.36

    # Panel A: Mean Motif A+B+C recovery (%) default g=2 vs --drop-private g=15
    ax = axes[0]
    add_panel_label(ax, "A")
    def avg_abc(r):
        return (r["motif_A_pct"] + r["motif_B_pct"] + r["motif_C_pct"]) / 3.0
    m_def = [avg_abc(by_key[(c, False, 2)]) for c in cohs]
    m_dp = [avg_abc(by_key[(c, True, 15)]) for c in cohs]
    ax.bar(x - w / 2, m_def, w, label="Default (gap <= 2)", color=PAL["orange"], edgecolor="#222", lw=0.5)
    ax.bar(x + w / 2, m_dp, w, label="--drop-private (gap <= 15)", color=PAL["blue"], edgecolor="#222", lw=0.5)
    for xi, a, b in zip(x, m_def, m_dp):
        if b - a >= 5:
            ax.text(xi + w / 2, b + 1.8, f"+{b-a:.0f}%", ha="center", fontsize=7.5, fontweight="bold", color=PAL["blue"])
    ax.set_xticks(x)
    ax.set_xticklabels(short, fontsize=8, rotation=20)
    ax.set_ylabel("Mean Motif A/B/C recovery (%)")
    ax.set_title("Catalytic Motif Recovery in Core Islands")
    ax.set_ylim(0, 102)
    ax.legend(loc="upper right", fontsize=7.5)

    # Panel B: Max contiguous core island length (aa)
    ax = axes[1]
    add_panel_label(ax, "B")
    l_def = [by_key[(c, False, 2)]["max_island_aa"] for c in cohs]
    l_dp = [by_key[(c, True, 15)]["max_island_aa"] for c in cohs]
    ax.bar(x - w / 2, l_def, w, label="Default (gap <= 2)", color=PAL["sky"], edgecolor="#222", lw=0.5)
    ax.bar(x + w / 2, l_dp, w, label="--drop-private (gap <= 15)", color=PAL["green"], edgecolor="#222", lw=0.5)
    for xi, b in zip(x, l_dp):
        ax.text(xi + w / 2, b + 4, f"{b}", ha="center", fontsize=7.5, fontweight="bold", color=PAL["dark"])
    ax.set_xticks(x)
    ax.set_xticklabels(short, fontsize=8, rotation=20)
    ax.set_ylabel("Longest contiguous island (aa)")
    ax.set_title("Contiguous Core Island Span Growth")
    ax.set_ylim(0, max(l_dp) * 1.18)
    ax.legend(loc="upper right", fontsize=7.5)

    # Panel C: Gap threshold sensitivity curves (g = 0..25)
    ax = axes[2]
    add_panel_label(ax, "C", x=-0.16)
    gaps = [0, 2, 5, 10, 15, 25]
    for c, lbl, col in [("insthoviricetes", "Insthoviricetes", PAL["blue"]),
                        ("duplornaviricota", "Duplornaviricota", PAL["green"]),
                        ("reovirales", "Reovirales", PAL["vermilion"])]:
        y_dp = [avg_abc(by_key[(c, True, g)]) for g in gaps]
        y_df = [avg_abc(by_key[(c, False, g)]) for g in gaps]
        ax.plot(gaps, y_dp, "o-", color=col, lw=1.8, label=f"{lbl} (--drop-private)")
        ax.plot(gaps, y_df, "x--", color=col, lw=1.1, alpha=0.55)
    ax.set_xlabel("max_gap_cols threshold")
    ax.set_ylabel("Mean Motif A/B/C recovery (%)")
    ax.set_title("Gap Sensitivity (solid: --drop-private)")
    ax.set_ylim(0, 114)
    ax.legend(loc="upper left", fontsize=7.4)

    save_fig(fig, "figS5_islands_ablation")


# ---------------------------------------------------------------------------
# Figure S6: Prospective New Feature Prototypes (A, B, C, E)
# ---------------------------------------------------------------------------
def make_fig_s6():
    proto = json.load(open(os.path.join(TABLES_DIR, "05_prototypes_all.json")))
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.4))
    fig.subplots_adjust(wspace=0.32, hspace=0.40)

    # Panel A: Prototype A - Recursive Clade-Splitting Pareto Frontier
    ax = axes[0, 0]
    add_panel_label(ax, "A")
    pa = proto["prototype_a_recursive_split"]
    for coh, lbl, col, mk in [
        ("mixed_5groups_blind", "Mixed 5-group (N=133)", PAL["blue"], "o"),
        ("dark_5clusters_blind", "Dark 5-cluster (N=277)", PAL["green"], "s"),
        ("negarnaviricota", "Negarnaviricota (N=241)", PAL["orange"], "^"),
        ("kitrinoviricota", "Kitrinoviricota (N=435)", PAL["vermilion"], "D"),
    ]:
        sub = [r for r in pa if r["cohort"] == coh]
        # Group identical (num_sets, purity_pct) points so labels never stack
        pts = defaultdict(list)
        for r in sub:
            pts[(r["num_sets"], r["purity_pct"])].append(r["cl_gf_threshold"])
        ordered = sorted(pts.items(), key=lambda kv: kv[0][0])
        xs = [k[0] for k, _ in ordered]
        ys = [k[1] for k, _ in ordered]
        ax.plot(xs, ys, marker=mk, lw=1.7, color=col, label=lbl, markersize=5.5)
        for (px, py), ths in ordered:
            chosen = [t for t in ths if t in ("none", "10x", "5x", "3x")]
            if not chosen:
                continue
            tag = "/".join(chosen[:2])
            dy = -11 if (coh == "dark_5clusters_blind" and px == 3) else 4
            dx = -18 if (px >= 15) else 4
            ax.annotate(tag, (px, py), xytext=(dx, dy),
                        textcoords="offset points", fontsize=6.8, color=col, fontweight="bold")
    ax.set_xlabel("Number of alignable sets produced")
    ax.set_ylabel("Taxonomic purity (%)")
    ax.set_title("Prototype A: Recursive MDL Clade-Splitting Frontier")
    ax.set_ylim(35, 106)
    ax.set_xlim(1.3, 17.5)
    ax.legend(loc="lower right", fontsize=7.5)

    # Panel B: Prototype B - Core Supermatrix Entropy & Gap % vs ClustalO (>=50% occ)
    ax = axes[0, 1]
    add_panel_label(ax, "B")
    pb = [r for r in proto["prototype_b_supermatrix"] if r["min_taxon_frac"] == 0.50]
    cohs = ["birnaviridae", "permutotetraviridae", "insthoviricetes", "dark_clstr295", "amarillovirales", "nidovirales"]
    short = ["Birna", "Permuto", "Instho", "clstr295", "Amarillo", "Nido"]
    pmap = {(r["cohort"], r["method"]): r for r in pb}
    x = np.arange(len(cohs))
    w = 0.36
    h_cl = [pmap[(c, "ClustalO_RdRpScan")]["mean_entropy_bits"] for c in cohs]
    h_sq = [pmap[(c, "SQUINT_islands_drop_private")]["mean_entropy_bits"] for c in cohs]
    ax.bar(x - w / 2, h_cl, w, label="ClustalO (>=50% occ)", color=PAL["orange"], edgecolor="#222", lw=0.5)
    ax.bar(x + w / 2, h_sq, w, label="SQUINT Core Islands (>=50% occ)", color=PAL["blue"], edgecolor="#222", lw=0.5)
    for xi, hc, hs in zip(x, h_cl, h_sq):
        ax.text(xi + w / 2, hs + 0.05, f"{hs:.2f}", ha="center", fontsize=7, fontweight="bold", color=PAL["blue"])
    ax.set_xticks(x)
    ax.set_xticklabels(short, fontsize=8)
    ax.set_ylabel("Mean site Shannon entropy (bits, lower = tighter)")
    ax.set_title("Prototype B: Core Supermatrix Conservation vs. ClustalO")
    ax.set_ylim(0, max(h_cl) * 1.22)
    ax.legend(loc="upper left", fontsize=7.5)

    # Panel C: Prototype C - Circular-Permutation 2-Cut MDL Probe
    ax = axes[1, 0]
    add_panel_label(ax, "C")
    pc = proto["prototype_c_permutation"]
    c_labels = {
        "synth_perm_birna_pair": ("Synth perm: Birna", PAL["blue"], "-"),
        "synth_perm_instho_pair": ("Synth perm: Instho", PAL["green"], "-"),
        "synth_perm_amari_pair": ("Synth perm: Amarillo", PAL["purple"], "-"),
        "real_birna_vs_permu": ("Real: Birna vs Permuto", PAL["orange"], "--"),
        "real_birna_vs_amari": ("Real: Birna vs Amarillo", PAL["vermilion"], ":"),
    }
    for r in pc:
        cid = r["case_id"]
        if cid not in c_labels:
            continue
        lbl, col, ls = c_labels[cid]
        cuts = [pt["cut_pct"] for pt in r["scan_curve"]]
        gains = [pt["gain_nats"] for pt in r["scan_curve"]]
        ax.plot(cuts, gains, marker="o", ms=4, lw=1.6, linestyle=ls, color=col, label=lbl)
    ax.axvline(55, color="#555", linestyle=":", lw=1.0)
    ax.text(56.5, 115, "True un-perm\ncut (~55%)", fontsize=7.2, color="#444")
    ax.set_xlabel("Cyclic query rotation cutpoint (% of length)")
    ax.set_ylabel("Pairwise MDL homology gain (nats)")
    ax.set_title("Prototype C: 2-Cut Circular-Permutation MDL Scan")
    ax.set_ylim(-10, 230)
    ax.legend(loc="center left", bbox_to_anchor=(0.01, 0.38), fontsize=7.0)

    # Panel D: Prototype E - Ancestral-Root MDL Recruitment
    ax = axes[1, 1]
    add_panel_label(ax, "D")
    pe = proto["prototype_e_recruitment"]
    stats = {}
    for m in ("ancestral_root", "extant_rep"):
        sub = [r for r in pe if r["profile_mode"] == m]
        real = [r for r in sub if r["true_group"] != "DECOY"]
        dec = [r for r in sub if r["true_group"] == "DECOY"]
        acc = 100.0 * sum(1 for r in real if r["predicted_group"] == r["true_group"]) / max(1, len(real))
        spec = 100.0 * sum(1 for r in dec if r["predicted_group"] == "UNASSIGNED") / max(1, len(dec))
        mg = np.mean([r["true_group_gain_nats"] for r in real])
        stats[m] = (acc, spec, mg)

    metrics = ["Held-out\nAccuracy (%)", "Decoy\nSpecificity (%)"]
    xm = np.arange(2)
    v_anc = [stats["ancestral_root"][0], stats["ancestral_root"][1]]
    v_ext = [stats["extant_rep"][0], stats["extant_rep"][1]]
    ax.bar(xm - w / 2, v_anc, w, label=f"Ancestral root (mean +{stats['ancestral_root'][2]:.0f} nats)", color=PAL["blue"], edgecolor="#222", lw=0.5)
    ax.bar(xm + w / 2, v_ext, w, label=f"Extant medoid (mean +{stats['extant_rep'][2]:.0f} nats)", color=PAL["orange"], edgecolor="#222", lw=0.5)
    for xi, va, ve in zip(xm, v_anc, v_ext):
        ax.text(xi - w / 2, va + 2, f"{va:.1f}%", ha="center", fontsize=8.5, fontweight="bold", color=PAL["blue"])
        ax.text(xi + w / 2, ve + 2, f"{ve:.1f}%", ha="center", fontsize=8.5, fontweight="bold", color=PAL["dark"])
    ax.set_xticks(xm)
    ax.set_xticklabels(metrics, fontsize=8.5)
    ax.set_ylabel("Percentage (%)")
    ax.set_title("Prototype E: Ancestral-Root MDL Recruitment (squint recruit)")
    ax.set_ylim(0, 118)
    ax.legend(loc="lower right", fontsize=7.5)

    save_fig(fig, "figS6_new_feature_prototypes")


def main():
    make_fig_s1()
    make_fig_s2()
    make_fig_s3()
    make_fig_s4()
    make_fig_s5()
    make_fig_s6()
    print("\nAll 6 publication-grade figures generated cleanly!", flush=True)


if __name__ == "__main__":
    main()
