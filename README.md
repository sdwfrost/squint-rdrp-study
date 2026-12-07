# SQUINT × RdRp-scan Supplementary Study

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Reproducible dataset, analysis pipeline, publication-grade figures, and supplementary manuscript evaluating **[SQUINT](https://github.com/veg/squint)** (*Scale-Quotiented Unaligned-Interval Network Transducer*) across divergent viral RNA-dependent RNA polymerases (RdRps) from **[JustineCharon/RdRp-scan](https://github.com/JustineCharon/RdRp-scan)** (Charon et al., *Virus Evolution* 2022).

**Author:** Simon D. W. Frost *et al.*

---

## Manuscript & Figures

- **Rendered PDF Manuscript:** [manuscript/supplementary_rdrp_study.pdf](manuscript/supplementary_rdrp_study.pdf)
- **Self-Contained HTML5 Manuscript (offline, embedded 300-DPI figures & MathML):** [manuscript/supplementary_rdrp_study.html](manuscript/supplementary_rdrp_study.html)
- **GitHub-readable Markdown Edition:** [manuscript/supplementary_rdrp_study.md](manuscript/supplementary_rdrp_study.md)
- **LaTeX Source & Bibliography:** [manuscript/supplementary_rdrp_study.tex](manuscript/supplementary_rdrp_study.tex) | [manuscript/references.bib](manuscript/references.bib)
- **Six Multi-Panel Figures (PDF, SVG, 300-DPI PNG):** [manuscript/figures/](manuscript/figures/)
  - **Fig. S1:** Terminal `X`-padding prevalence & `--trim-terminal-x` ablation ([PNG](manuscript/figures/figS1_trimx_ablation.png))
  - **Fig. S2:** Blind partitioning across *Riboviria* phyla, decoy calibration & `CL/GF` diagnostic ([PNG](manuscript/figures/figS2_phylum_partitioning.png))
  - **Fig. S3:** Multi-scale stratigraphy, catalytic Motifs A/B/C & 4,690 Coarse Horizon Bubbles ([PNG](manuscript/figures/figS3_stratigraphy_and_bubbles.png))
  - **Fig. S4:** Scale-aware marginal ASR (`squint ancestors`) & hierarchical `.hnex`/`.hdb` storage scaling ([PNG](manuscript/figures/figS4_asr_and_storage.png))
  - **Fig. S5:** Contiguous alignable islands (`squint islands`) & `--drop-private` ablation ([PNG](manuscript/figures/figS5_islands_ablation.png))
  - **Fig. S6:** Empirical evaluation of five prospective new SQUINT features ([PNG](manuscript/figures/figS6_new_feature_prototypes.png))

---

## Key Highlights

1. **Whole-Phylum Blind Partitioning Across All 3 RNA Virus Genome Classes (825 unique RdRps):**
   - **dsRNA *Duplornaviricota* (149 seqs, 34 s):** **100.0% order-level purity (149/149)** and automatic rediscovery of the ICTV family split of *Reovirales* (*Spinareoviridae* 33, *Sedoreoviridae* 17, *Seadornavirus*-like 3).
   - **−ssRNA *Negarnaviricota* (241 seqs, 43 s):** Automatically recovered official ICTV subphyla (*Polyploviricotina* vs. *Haploviricotina* + sister classes *Chunqiuviricetes*/*Yunchangviricetes*); recursive `CL/GF <= 5×` splitting lifted class purity to **94.6% (228/241)**.
   - **+ssRNA *Kitrinoviricota* (435 seqs, 78 s):** Formed a cross-order super-component flagged by `CL/GF = 18.1×`; recursive splitting raised purity from **40.2% -> 74.7%** (`10×`) and **91.0%** (`3×`) while tripling `GlobalFine` columns.
2. **100% Decoy Specificity (`0/30` Real-vs-Decoy False Merges):** Across 42 real RdRps + 15 reversed + 15 composition-matched shuffled decoys, zero decoys merged with any forward RdRp and 15/15 shuffled decoys remained isolated singletons.
3. **Scale-Aware Marginal ASR (`squint ancestors`):** Root reconstructions recovered canonical active-site triads with extreme certainty (*Birnaviridae* C–A–B Motif C **`YAD`** at `p_max = 0.970`; *Insthoviricetes* Motif C **`SSD`** at `p_max = 1.000`, `ΔlnL = +186.0`), with a strict `Motif A/B/C > GlobalFine > CladeLocalFine` certainty gradient.
4. **RdRp-Motivated Enhancements Integrated into SQUINT PR #5:**
   - `--trim-terminal-x`: eliminates 16–78% PalmDB `X`-padding artifacts, delivering **1.3–3.3× speedups**, **22–79% fewer sparse columns**, and uniform `--eval-ref` F1 gains (92.7–99.2% Pair Precision vs. Clustal Omega).
   - `squint islands --drop-private`: per-taxon insertion bridging boosted *Insthoviricetes* Motif A/B recovery from **0%/0% -> 88%/81%** (max island `33 -> 225 aa`) and *Duplornaviricota* Motif A/C from **5%/5% -> 54%/62%**.
5. **Five Prospective Feature Prototypes Evaluated:** Recursive MDL clade-splitting (`--max-cl-gf-ratio`), relative-occupancy core supermatrices (19–52% lower site Shannon entropy than Clustal Omega), 2-cut circular-permutation MDL probing, pre-flight `--dedup-ids` sanitization, and ancestral-root MDL recruitment (`squint recruit`: **1.82×** true-group MDL gain).

---

## Repository Structure

```text
squint-rdrp-study/
├── Makefile                    # End-to-end reproducible pipeline
├── pyproject.toml              # Python / uv environment (matplotlib, numpy, scipy)
├── data/
│   ├── README.md               # RdRp-scan provenance & cohort descriptions
│   ├── manifest.json           # Pinned commit SHA, SHA-256 hashes & X-padding audit
│   ├── raw/                    # 27 pinned RdRp-scan alignments & Motif_db files
│   └── cohorts/                # Deduplicated MSAs & blind/decoy test pools
├── scripts/
│   ├── common.py               # Shared binary discovery, FASTA, .hnex & motif helpers
│   ├── 00_fetch_rdrp_scan.py   # Fetch pinned files, audit manifest & build cohorts
│   ├── 01_run_core_benchmarks.py
│   ├── 02_run_storage_and_subset.py
│   ├── 03_run_ancestors_and_bubbles.py
│   ├── 04_run_islands_ablation.py
│   ├── 05_prototype_new_features.py
│   └── 06_make_figures.py
├── results/
│   ├── summary_tables.json     # Master machine-readable results
│   ├── tables/                 # CSV & JSON summary tables for every experiment
│   ├── archives/               # Representative .hnex & .hdb SQLite archives
│   └── islands/                # Showcase extracted Motif A/B/C islands (FASTA/TSV/BED)
└── manuscript/
    ├── supplementary_rdrp_study.tex
    ├── supplementary_rdrp_study.md
    ├── references.bib
    └── figures/                # Figures S1–S6 in PDF, SVG, and 300-DPI PNG
```

---

## Reproducing the Study

### Prerequisites
- A compiled `squint` binary including PR #5 (`squint islands`, `--drop-private`, `--trim-terminal-x`; e.g., from [`sdwfrost/squint@pr/5-alignable-islands-feature`](https://github.com/sdwfrost/squint/tree/pr/5-alignable-islands-feature)).
- Python 3.9+ and [`uv`](https://docs.astral.sh/uv/) (for `matplotlib`, `numpy`, `scipy` figure generation).

### Run the Full Pipeline

```bash
export SQUINT_BIN=/path/to/squint
make all
```

Or run individual stages (`make core`, `make storage`, `make asr`, `make islands`, `make prototypes`, `make figures`).

---

## Citation & Attribution

- **RdRp-scan dataset:** Charon, J., Buchmann, J. P., Sadiq, S., & Holmes, E. C. (2022). *RdRp-scan: A bioinformatic resource to identify and annotate divergent RNA viruses in metagenomic sequence data.* Virus Evolution, 8(2), veac082. https://doi.org/10.1093/ve/veac082
- **SQUINT software:** https://github.com/veg/squint
