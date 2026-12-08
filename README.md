# SQUINT × RdRp-scan: Multi-Scale MDL Homology Partitioning, Known-Ancestor & Empirical ASR, and Alignable-Island Discovery Across Viral RdRps

**Author:** Simon D. W. Frost *et al.*  
**Supplementary Study Repository for:** [SQUINT (`veg/squint`)](https://github.com/veg/squint) — *Scale-Quotiented Unaligned-Interval Network Transducer*

This repository contains the complete supplementary manuscript, pinned datasets, external UniProt non-*Riboviria* decoys, benchmark scripts, CSV/JSON result tables, showcase `.hdb` SQLite archives, exported alignable islands, and publication-grade figures (Figures S1–S7) evaluating SQUINT against both `RdRp-scan`'s Clustal Omega alignments and **MAFFT v7.526 (`--auto` and L-INS-i)** on divergent viral RNA-dependent RNA polymerase (RdRp) sequences from [`JustineCharon/RdRp-scan`](https://github.com/JustineCharon/RdRp-scan), together with a **three-regime simulated known-ancestor RdRp ASR benchmark**, five prospective SQUINT feature prototypes, and the **PR #7/PR #8 speed & accuracy overhaul (4-lane NEON SIMD transducer, biophysical profile-to-profile corridor rescue, mechanistic `SymLogOdds` WSP DP, and Bayes/MEA sensitivity frontier)**.

---

## Key Empirical & Simulation Highlights (v2)

1. **Zero-loss data sanitization & controlled MAFFT v7.526 benchmark (`--trim-terminal-x`):**
   - Auditing all 14 raw `RdRp-scan` alignments uncovered **15.7%–77.8% terminal `X`-padding** (13/14 files) and **49 first-token whitespace header collisions** (0 exact full-header duplicates), all preserved losslessly via deterministic header sanitization (**856 phylum sequences, zero dropped**).
   - Scored on the **identical terminal-`X`-masked Clustal Omega reference**, `--trim-terminal-x` accelerates SQUINT **1.6–4.0×** (*Nidovirales*: 19.28 → 4.86 s) and shrinks sparse matrices by **22–79%**.
   - Head-to-head against **MAFFT v7.526 L-INS-i**, SQUINT achieves **92.7–99.3% Pair Precision (+6 to +34 percentage points higher than MAFFT L-INS-i)**, reflecting SQUINT's refusal to force-align hypervariable twilight flanks.
2. **Blind whole-phylum partitioning across *Orthornavirae* & 88-seq decoy calibration (SQUINT vs. MAFFT):**
   - **dsRNA *Duplornaviricota* ($N=160$):** **100.0% order purity (ARI = +0.873, NMI = 0.838)** across 6 components, independently separating *Spinareoviridae*, core *Sedoreoviridae*, and the divergent genus *Seadornavirus*.
   - **−ssRNA *Negarnaviricota* ($N=242$):** **98.8% ICTV subphylum purity (239/242, ARI = +0.878)** across 3 components (class purity 86.4%, ARI = +0.753).
   - **Upgraded 88-sequence decoy calibration (44 real RdRps + 15 real UniProt non-*Riboviria* structural viral proteins + 14 held-out reversed RdRps + 15 shuffled controls):** SQUINT achieves **0/44 real-vs-decoy false merges (100.0% specificity)** in **11.93 s**, whereas **MAFFT L-INS-i took 21.54 s (1.8× slower) and force-aligned all 88/88 sequences**—herpesvirus glycoproteins, phage capsids, and shuffled decoys included—into a single 2,206-column MSA.
3. **Horizon Bubble biophysical conservation null (4,706 bubbles):**
   - 75.8–85.4% of Coarse Horizon Bubbles (77.8% overall) carry positive Macro-PRIME gain (`Hydrophobic(AVILM)` 69.6%).
   - Against a 30-draw length-matched random-window null, sister clades across horizon bubbles have **consistently lower $|\Delta\text{Hydropathy}|$ (0.71–0.96× of null)** across all 10 cohorts ($p = 8.9 \times 10^{-16}$ in *Kitrinoviricota*, $1.3 \times 10^{-9}$ in *Negarnaviricota*, $3.5 \times 10^{-6}$ in *Duplornaviricota*).
4. **Empirical & simulated known-ancestor RdRp ASR (`squint ancestors`):**
   - Exact canonical ancestral root motifs recovered with strict 1-based coordinate alignment: *Birnaviridae* Motif C = **`ADN`** ($p_{\max}=0.972$), Motif A = **`SLDLEKGEAN`** ($0.918$); *Insthoviricetes* Motif C = **`SDD`** ($p_{\max}=\mathbf{1.000}$), validated against 1-to-1 occupancy/entropy-matched non-motif `GlobalFine` controls.
   - **Simulated known-ancestor RdRp benchmark (16-taxon blind evaluation on unaligned leaves, independent LG+BLOSUM62 model):** confirms strict monotonic ground-truth accuracy (**Motif A/B/C 98.5–100.0% > GlobalFine 71.1–92.7% > CladeLocalFine 41.1–79.1%**) and tight posterior calibration (**Expected Calibration Error ECE = 0.015–0.058**) across Moderate (41.5% ID), Deep (22.8% ID), and Twilight (19.2% ID) regimes.
5. **Byte-for-byte lossless hierarchical storage (`.hnex`/`.hdb`) & sub-20 ms indexed subsetting:**
   - **100% byte-for-byte SHA-256 lossless round-trip parity** across all 12 archives; on *Kitrinoviricota* ($N=454$), `.hdb` is **1.9× smaller than flat sparse FASTA (11.25 MiB vs. 21.82 MiB)** with **14.9–19.6 ms** indexed scale, clade, and region queries.
6. **Contiguous alignable islands (`squint islands --drop-private`) across all 8 motif cohorts:**
   - At strictly matched $g=15$ with `pos=start..end` coordinate verification, `--drop-private` lifts *Insthoviricetes* Motif A **0.0% → 90.9%** and Motif B **0.0% → 81.8%** ($63 \rightarrow 200$ aa max island), *Duplornaviricota* Motif A **6.2% → 63.1%**, and *Reovirales* Motif C **7.4% → 64.8%**, with full $g=0\dots 35$ recovery-vs-gappiness curves mapped.
7. **Five prospective feature prototypes (with ARI, top-$K$, rotation null, & 5-split Wilcoxon controls):**
   - **Prototype A (`squint partition --max-cl-gf-ratio`):** Pure $\text{CL/GF} > \tau$ splitting lifts `dark_5clusters_blind` ARI **+0.141 → +0.915** (5 sets, 0 singletons) and *Negarnaviricota* ARI **+0.753 → +0.899** ($\tau=10\times$).
   - **Prototype B (`--min-taxon-frac` supermatrix):** Lower Miller–Madow entropy than full ClustalO & MAFFT L-INS-i, with oracle top-$K$ controls isolating automatic MDL flank excision.
   - **Prototype C (`--allow-permutations` 2-cut probe):** Peaks sharply at exact inverse cut $k=55\%$ (`+103.3 nats` on *Birnaviridae*, `+10.1 nats` on *Insthoviricetes*) with **0/8 false merges** across an 11-cut shuffled null.
   - **Prototype D (`--sanitize-ids`):** Disambiguates all 49 whitespace header collisions losslessly.
   - **Prototype E (`squint recruit`, 5 stratified splits, 100 real + 125 decoy queries):** True ancestral root (`1×`) significantly beats median-length extant (`+141.4` vs. `+123.0 nats`, paired Wilcoxon $p = 6.29 \times 10^{-3}$), while `best-of-3` extant (`3×`) reaches **99.0% ± 2.2% accuracy** and **100.0% decoy specificity**, motivating profile-based multi-clade `.hdb` recruitment.
8. **PR #7/PR #8 Speed & Accuracy Overhaul (SIMD Transducer, Mechanistic `SymLogOdds` WSP DP, & Sensitivity Frontier `--sensitivity`, `--horizon`):**
   - **2.1–2.8× faster end-to-end:** 4-lane NEON `f32` SIMD forward/backward transducer kernels + 2-row streaming backward DP + chunked parallel speculative refinement cut 6-cohort runtime from 18.8–19.9 s to **7.8–10.0 s**, 88-seq decoy calibration from 13.3–14.7 s to **5.0–5.4 s** (>4× faster than MAFFT's 21.5 s), and full-phylum *Kitrinoviricota* ($N=454$) from 55.8 s to **25.7 s (`max-f1`) / 27.2 s (`strict`)** (81/81 Rust unit tests passing; exact `-T 1` vs. `-T 8` determinism).
   - **Zero-regression default (`--sensitivity strict`):** Boosts *Amarillovirales* conserved consensus recall **55.9% → 77.7% (+21.8 pts)** at **0.967** Precision and **0/44** decoy FP.
   - **MEA + Mechanistic `SymLogOdds` WSP DP (`--sensitivity max-f1`, $h=0.15$):** Lifts 6-cohort mean Pair F1 **0.603 → 0.795** (+19.3 pts, closing 97% of the gap to MAFFT's 0.801), **more than triples TC (0.103 → 0.327, +218%)**, recovers **98.2%** of conserved consensus columns (**94.2%** all-consensus), **outperforms MAFFT L-INS-i on both F1 and TC on 3/6 cohorts** (*Amarillovirales* 0.758 vs. 0.732, `dark_clstr295` 0.939 vs. 0.937, *Permutotetraviridae* 0.910 vs. 0.910), and maintains **0/44 real-vs-decoy FP (15/15 shuffled singletons)** at every operating point.

---

## Repository Structure

```text
squint-rdrp-study/
├── Makefile                                  # End-to-end deterministic pipeline (`make all`)
├── manuscript/
│   ├── supplementary_rdrp_study.tex          # Publication LaTeX manuscript (Tables S1–S8)
│   ├── supplementary_rdrp_study.md           # GitHub-readable Markdown twin
│   ├── supplementary_rdrp_study.html         # Self-contained HTML5 manuscript (MathML + embedded PNGs)
│   ├── supplementary_rdrp_study.pdf          # Publication-typeset PDF (via Pandoc + headless Chrome)
│   ├── references.bib                        # BibTeX bibliography
│   ├── style.css & pdf_to_png.lua            # HTML5/PDF rendering assets
│   └── figures/                              # Figures S1–S7 in PDF, SVG, and 300-DPI PNG
├── data/
│   ├── manifest.json                         # Pinned RdRp-scan commit + SHA-256 + audit stats
│   ├── raw/                                  # 27 pinned RdRp-scan FASTAs + 15 UniProt non-RdRp decoys
│   └── cohorts/                              # Sanitized MSAs, masked refs, blind pools & 88-seq decoy pool
├── scripts/
│   ├── common.py                             # Shared I/O, ARI/NMI/V-measure, Miller–Madow, provenance
│   ├── 00_fetch_rdrp_scan.py                 # Fetch/verify pinned cohorts & build blind/decoy pools
│   ├── 01_run_core_benchmarks.py             # Controlled SQUINT vs MAFFT, 3 phyla, 88-seq decoy pool
│   ├── 02_run_storage_and_subset.py          # SHA-256 lossless .hnex/.hdb storage & indexed queries
│   ├── 03_run_ancestors_and_bubbles.py       # Empirical ASR + bubble null + simulated known-ancestor ASR
│   ├── 04_run_islands_ablation.py            # All-8-cohort g=0..35 islands ablation + pos= verification
│   ├── 05_prototype_new_features.py          # Prototypes A–E with ARI, top-K, rotation null & 5-split tests
│   ├── 05b_run_sensitivity_pareto.py         # PR #7/PR #8 profile/WSP rescue & Bayes/MEA Pareto frontier
│   ├── 06_make_figures.py                    # Generate Figures S1–S7 (PDF/SVG/PNG)
│   ├── 07_render_manuscript.py               # Render .tex -> standalone HTML5 & PDF
│   └── 08_verify_numbers.py                  # Automated CSV-vs-manuscript numerical verification
└── results/
    ├── tables/                               # All raw CSV & JSON benchmark outputs
    ├── archives/                             # Showcase compact .hdb SQLite archives
    └── islands/                              # Showcase exported island FASTAs, TSVs, and BED files
```

---

## Quick Reproduction

### Prerequisites
- **SQUINT** ([`veg/squint`](https://github.com/veg/squint), Kosakovsky Pond *et al.* 2026), built with our fork improvements from [`sdwfrost/squint`](https://github.com/sdwfrost/squint) (PR #5 commit `f6288e1`, PR #7 `8a5bbed`, and PR #8 `f5192ed`, supporting `--trim-terminal-x`, `islands --drop-private`, and `--sensitivity`). Set `SQUINT_BIN=/path/to/squint` if not on `PATH`.
- **MAFFT** v7.526+ (`mafft` on `PATH` or `MAFFT_BIN=/path/to/mafft`).
- **Python 3.9+** and **[`uv`](https://docs.astral.sh/uv/)** (for `numpy`, `scipy`, and `matplotlib`).
- **Pandoc 3+** and **Google Chrome / Chromium** (only required for `make render` HTML5/PDF generation).

### Run everything end-to-end
```bash
export SQUINT_BIN=/path/to/squint
export MAFFT_BIN=/path/to/mafft
make all
```

Or run individual stages (`make fetch`, `make core`, `make storage`, `make asr`, `make islands`, `make prototypes`, `make figures`, `make verify`, `make render`).

---

## Citation

If you use this study, scripts, or benchmark cohorts, please cite:
- **SQUINT:** Kosakovsky Pond, S. L. *et al.* (2026). *SQUINT: Lossless compression resolves a multi-scale hierarchy of sequence homology.* https://github.com/veg/squint (fork optimization PR #5/#7/#8 commits `f6288e1`/`8a5bbed`/`f5192ed`: https://github.com/sdwfrost/squint)
- **RdRp-scan:** Charon, J., Buchmann, J. P., Sadiq, S., & Holmes, E. C. (2022). *RdRp-scan: A bioinformatic resource to identify and annotate divergent RNA viruses in metagenomic sequence data.* Virus Evolution, 8(2), veac082. https://doi.org/10.1093/ve/veac082
- **MAFFT:** Katoh, K., & Standley, D. M. (2013). *MAFFT multiple sequence alignment software version 7: improvements in performance and usability.* Molecular Biology and Evolution, 30(4), 772–780. https://doi.org/10.1093/molbev/mst010
