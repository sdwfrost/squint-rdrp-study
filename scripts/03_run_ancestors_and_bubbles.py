#!/usr/bin/env python3
"""Run scale-aware marginal ASR (`squint ancestors`) and Coarse Horizon Bubble biophysical analysis."""
import csv
import json
import os
import subprocess
import time
from collections import Counter

from common import (
    TABLES_DIR,
    WORK_DIR,
    find_squint_bin,
    load_motif_db,
    match_seq_to_motif_acc,
)

SQUINT = find_squint_bin()
THREADS = os.environ.get("SQUINT_THREADS", "8")
os.makedirs(TABLES_DIR, exist_ok=True)


def run_ancestors(name: str, no_opt_bl: bool = False):
    hnex = os.path.join(WORK_DIR, f"{name}.hnex")
    suf = "noopt" if no_opt_bl else "ml"
    out_fa = os.path.join(WORK_DIR, f"{name}.anc_{suf}.fa")
    out_tsv = os.path.join(WORK_DIR, f"{name}.anc_{suf}.tsv")
    out_json = os.path.join(WORK_DIR, f"{name}.anc_{suf}.json")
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
    """Map alignment column index -> motif tag ('Amotif'/'Bmotif'/'Cmotif') by majority consensus across matched taxa."""
    motifs = load_motif_db(motif_files)
    j = json.load(open(ledger_path))
    comp = j["components"][0]
    aln = {pair[0]: pair[1] for pair in comp["aligned_fasta"]}
    col_votes = {mt: Counter() for mt in ("Amotif", "Bmotif", "Cmotif")}
    motif_lens = {mt: Counter() for mt in ("Amotif", "Bmotif", "Cmotif")}
    for sid, aseq in aln.items():
        macc = match_seq_to_motif_acc(sid, motifs)
        if not macc:
            continue
        ungapped, cols = [], []
        for ci, ch in enumerate(aseq):
            if ch != "-":
                ungapped.append(ch)
                cols.append(ci)
        u_str = "".join(ungapped)
        for mt in ("Amotif", "Bmotif", "Cmotif"):
            mseq = motifs[macc].get(mt, "")
            if len(mseq) < 3:
                continue
            pos = u_str.find(mseq)
            if pos >= 0:
                motif_lens[mt][len(mseq)] += 1
                for c in cols[pos : pos + len(mseq)]:
                    col_votes[mt][c] += 1
    # Keep columns supported by >= 30% of max motif hits
    col_to_motif = {}
    motif_spans = {}
    for mt in ("Amotif", "Bmotif", "Cmotif"):
        if not col_votes[mt]:
            continue
        mx = col_votes[mt].most_common(1)[0][1]
        thresh = max(2, int(0.3 * mx))
        chosen = sorted(c for c, cnt in col_votes[mt].items() if cnt >= thresh)
        for c in chosen:
            col_to_motif[c] = mt
        if chosen:
            motif_spans[mt] = chosen
    return col_to_motif, motif_spans


def main():
    asr_cohorts = [
        ("birnaviridae", ["Birnaviridae.RdRp_motifs.fasta"]),
        ("permutotetraviridae", []),
        ("insthoviricetes", ["Insthoviricetes.RdRp_motifs.fasta"]),
        ("dark_clstr295", []),
    ]

    asr_summary = []
    asr_site_stats = []
    print("=== 1. SCALE-AWARE MARGINAL ANCESTRAL RECONSTRUCTION (`squint ancestors`) ===", flush=True)
    for name, mfiles in asr_cohorts:
        dt_ml, rep_ml_list, tsv_ml = run_ancestors(name, no_opt_bl=False)
        dt_no, rep_no_list, _ = run_ancestors(name, no_opt_bl=True)
        rep_ml = rep_ml_list[0]
        rep_no = rep_no_list[0]
        delta_lnl = rep_ml["log_likelihood"] - rep_no["log_likelihood"]

        col_to_motif, motif_spans = (
            locate_motif_cols(os.path.join(WORK_DIR, f"{name}.ledger.json"), mfiles)
            if mfiles
            else ({}, {})
        )

        # Parse per-site posteriors from tsv_ml (Comp Node Site Scale State p_max H_bits ...)
        root_label = rep_ml["nodes"][-1]["label"] if rep_ml["nodes"] else ""
        # Identify root node (max descendant_leaves)
        root_nd = max(rep_ml["nodes"], key=lambda n: len(n["descendant_leaves"]))
        root_label = root_nd["label"]

        buckets = {
            "Motif_ABC": {"p": [], "h": []},
            "GlobalFine_nonMotif": {"p": [], "h": []},
            "CladeLocalFine": {"p": [], "h": []},
        }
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
                if nd == root_label:
                    root_state_by_site[site] = st
                    root_pmax_by_site[site] = pm
                if site in col_to_motif and sc == "GlobalFine":
                    buckets["Motif_ABC"]["p"].append(pm)
                    buckets["Motif_ABC"]["h"].append(hb)
                elif sc == "GlobalFine":
                    buckets["GlobalFine_nonMotif"]["p"].append(pm)
                    buckets["GlobalFine_nonMotif"]["h"].append(hb)
                elif sc == "CladeLocalFine":
                    buckets["CladeLocalFine"]["p"].append(pm)
                    buckets["CladeLocalFine"]["h"].append(hb)

        # Extract reconstructed root motif strings
        root_motifs = {}
        for mt, cols in motif_spans.items():
            # Sites in TSV are 1-based or 0-based? Check:
            # Check whether col_idx or col_idx+1 is in root_state_by_site
            offset = 0 if (cols[0] in root_state_by_site) else 1
            seq_str = "".join(root_state_by_site.get(c + offset, "-") for c in cols)
            p_vals = [root_pmax_by_site[c + offset] for c in cols if (c + offset) in root_pmax_by_site]
            root_motifs[mt] = {
                "reconstructed_root_seq": seq_str,
                "mean_root_pmax": round(sum(p_vals) / max(1, len(p_vals)), 4),
                "cols": cols,
            }

        row = {
            "cohort": name,
            "num_internal_nodes": len(rep_ml["nodes"]),
            "root_label": root_label,
            "runtime_ml_s": round(dt_ml, 3),
            "runtime_noopt_s": round(dt_no, 3),
            "lnL_noopt": round(rep_no["log_likelihood"], 2),
            "lnL_ml": round(rep_ml["log_likelihood"], 2),
            "delta_lnL": round(delta_lnl, 2),
            "tree_length_noopt": round(rep_no["tree_length"], 3),
            "tree_length_ml": round(rep_ml["tree_length"], 3),
            "root_motifs": root_motifs,
        }
        asr_summary.append(row)
        print(
            f"  {name:20s}: ML={dt_ml:5.2f}s | lnL {row['lnL_noopt']:.1f} -> {row['lnL_ml']:.1f} "
            f"(dlnL={delta_lnl:+.1f}) | TL {row['tree_length_noopt']:.2f} -> {row['tree_length_ml']:.2f}",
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
            print(f"    {bname:20s}: n={len(vals['p']):5d} | mean p_max={mp:.3f} | mean H={mh:.3f} bits", flush=True)
        for mt, info in root_motifs.items():
            print(f"    Root {mt}: '{info['reconstructed_root_seq']}' (mean p_max={info['mean_root_pmax']:.3f})", flush=True)

    # 2. Coarse Horizon Bubbles biophysical analysis across all cohorts
    print("\n=== 2. COARSE HORIZON BUBBLES & MACRO-PRIME BIOPHYSICAL LANDSCAPE ===", flush=True)
    bubble_rows = []
    bubble_summary = []
    for name in [
        "birnaviridae", "permutotetraviridae", "insthoviricetes", "dark_clstr295",
        "amarillovirales", "nidovirales", "reovirales",
        "duplornaviricota", "negarnaviricota", "kitrinoviricota",
    ]:
        jp = os.path.join(WORK_DIR, f"{name}.ledger.json")
        if not os.path.exists(jp):
            continue
        j = json.load(open(jp))
        hbs = []
        class_counts = Counter()
        for comp in j["components"]:
            for hb in comp["horizon_bubbles"]:
                cls = hb.get("dominant_biophys_class") or "unclassified"
                class_counts[cls] += 1
                hbs.append(hb)
                bubble_rows.append({
                    "cohort": name,
                    "comp_id": comp["component_id"],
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
        pos_gain = [h["macro_biophys_gain_nats"] for h in hbs if h["macro_biophys_gain_nats"] > 0]
        mean_gain = sum(h["macro_biophys_gain_nats"] for h in hbs) / max(1, len(hbs))
        max_gain = max((h["macro_biophys_gain_nats"] for h in hbs), default=0.0)
        mean_dh = sum(abs(h["delta_hydropathy"]) for h in hbs) / max(1, len(hbs))
        mean_dc = sum(abs(h["delta_charge"]) for h in hbs) / max(1, len(hbs))
        bubble_summary.append({
            "cohort": name,
            "num_bubbles": len(hbs),
            "pct_positive_macro_prime": round(100.0 * len(pos_gain) / max(1, len(hbs)), 1),
            "mean_macro_prime_nats": round(mean_gain, 2),
            "max_macro_prime_nats": round(max_gain, 2),
            "mean_abs_dHydro": round(mean_dh, 3),
            "mean_abs_dCharge": round(mean_dc, 3),
            "top_class": class_counts.most_common(1)[0][0] if class_counts else "none",
            "class_counts_json": json.dumps(dict(class_counts)),
        })
        print(
            f"  {name:20s}: {len(hbs):4d} bubbles | +Macro-PRIME={100*len(pos_gain)/max(1,len(hbs)):4.1f}% | "
            f"mean={mean_gain:+5.2f} max={max_gain:+6.2f} nats | top={bubble_summary[-1]['top_class']}",
            flush=True,
        )

    def write_csv(path, rows):
        if not rows:
            return
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    write_csv(os.path.join(TABLES_DIR, "03_asr_site_stats.csv"), asr_site_stats)
    write_csv(os.path.join(TABLES_DIR, "03_horizon_bubbles_summary.csv"), bubble_summary)
    write_csv(os.path.join(TABLES_DIR, "03_horizon_bubbles_all.csv"), bubble_rows)
    with open(os.path.join(TABLES_DIR, "03_asr_and_bubbles.json"), "w") as f:
        json.dump(
            {
                "asr_summary": asr_summary,
                "asr_site_stats": asr_site_stats,
                "bubble_summary": bubble_summary,
            },
            f,
            indent=2,
        )


if __name__ == "__main__":
    main()
