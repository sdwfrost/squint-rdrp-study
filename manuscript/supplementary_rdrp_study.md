# Supplementary Study: Multi-Scale MDL Homology Partitioning, Ancestral Reconstruction, and Alignable-Island Discovery Across Divergent Viral RNA-Dependent RNA Polymerases

**Simon D. W. Frost *et al.***  
*Supplementary Case Study for SQUINT (Scale-Quotiented Unaligned-Interval Network Transducer)*  
*Reproducible code, datasets, archives, and figures:* https://github.com/sdwfrost/squint-rdrp-study

> **Companion formats:** LaTeX source in [supplementary_rdrp_study.tex](supplementary_rdrp_study.tex) | BibTeX in [references.bib](references.bib) | Machine-readable master metrics in [../results/summary_tables.json](../results/summary_tables.json)

---

## Abstract

The RNA-dependent RNA polymerase (RdRp) is the sole universal hallmark gene of realm *Riboviria*, yet extreme sequence divergence (often <15–20% amino-acid identity across orders and phyla), variable flanking polyprotein regions, and circularly permuted palm domains (Motif order C–A–B in *Birnaviridae* and *Permutotetraviridae*) make automated curation of alignable RdRp sets one of the hardest challenges in viral bioinformatics. Existing workflows such as **RdRp-scan** (Charon et al., *Virus Evolution* 2022) rely on heuristic sequence-identity cutoffs (CD-HIT 30–40%), force-alignment with Clustal Omega, and manual trimming.

Here we evaluate **SQUINT**—a lossless Minimum Description Length (MDL) sequence-homology framework—across **14 curated cohorts**, **three complete *Riboviria* phyla spanning all three RNA genome classes** (dsRNA *Duplornaviricota*, −ssRNA *Negarnaviricota*, +ssRNA *Kitrinoviricota*; 825 unique sequences), **two blind multi-group pools** (`mixed_5groups_blind`, `dark_5clusters_blind`), and a **72-sequence decoy specificity benchmark** derived from pinned `RdRp-scan` commit `06b514d7`. We demonstrate every major SQUINT capability—blind homology partitioning, multi-scale column stratigraphy, Coarse Horizon Bubbles with Macro-PRIME biophysical scoring, lossless `.hnex`/`.hdb` SQLite storage with sub-25 ms indexed subsetting, scale-aware marginal ancestral reconstruction (`squint ancestors`), contiguous alignable islands (`squint islands`), and two RdRp-motivated enhancements (`--trim-terminal-x` and `--drop-private`)—and empirically prototype **five prospective new feature additions** to guide future SQUINT development.

---

## S1. Introduction & Biological Motivation

RNA viruses of realm *Riboviria* span dsRNA, −ssRNA, and +ssRNA genomes united by the conserved catalytic palm domain of RdRp (Motifs A, B, and C), yet flanking finger/thumb domains and inter-motif loops rapidly diverge past the site-homology horizon, and two ancient lineages (*Birnaviridae*, *Permutotetraviridae*) exhibit circularly permuted C–A–B active sites. Heuristic identity clustering plus progressive force-alignment suffers from two failure modes:

1. **Over-splitting** genuinely alignable viral families whose pairwise identity drops below a fixed cutoff (e.g., 30% CD-HIT).
2. **Over-aligning** non-homologous loops, flanking domains, or contaminants into shared columns, inflating site entropy and biasing downstream HMM profiles and trees.

SQUINT resolves both failure modes via lossless compression (`L_0 -> L_prov` in nats): pairs are merged only when a Kraft-tight evolutionary alignment compresses them relative to an independent null model (`M0`), columns are stratified into `GlobalFine`, `CladeLocalFine`, and `LineagePrivate`, divergent loops with retained biophysical composition are recorded as `CoarseHorizon` bubbles (Macro-PRIME), and downstream tools (`convert`, `subset`, `ancestors`, `islands`) operate directly on lossless `.hnex`/`.hdb` archives.

---

## S2. Datasets, Provenance & Pre-Flight Data Audit

All 27 source files were pinned to `JustineCharon/RdRp-scan` commit `06b514d79c77d34b240bfab74f04ed42d89808f8` (2022-03-25; full SHA-256 checksums in [`data/manifest.json`](../data/manifest.json)):
- **7 curated 40%-clustered cohorts:** *Birnaviridae* (8), *Permutotetraviridae* (11), *Insthoviricetes* (25 raw / 23 unique), `dark_clstr295` (39 / 34 unique), *Amarillovirales* (44), *Nidovirales* (47), *Reovirales* (56).
- **3 complete *Riboviria* phyla:** *Duplornaviricota* (dsRNA, 149 unique), *Negarnaviricota* (−ssRNA, 241 unique), *Kitrinoviricota* (+ssRNA, 435 unique).
- **4 extra unclassified dark-matter clusters** (`clstr_134`, `197`, `297`, `378`) + **13 Motif A/B/C reference databases** (`Motif_db/`).
- **3 constructed blind benchmarks:** `mixed_5groups_blind` (133 seqs), `dark_5clusters_blind` (277 seqs), and `decoy_calibration_pool` (72 seqs: 42 real RdRps + 15 reversed + 15 composition-matched shuffled decoys).

### Key Pre-Flight Findings & `--trim-terminal-x` Ablation

Auditing the raw `RdRp-scan` files revealed **15.7% to 77.8% terminal `X` padding** across 13 of 14 alignment files (e.g., 51.2% in *Duplornaviricota*, 59.6% in *Nidovirales*, 77.8% in `clstr_134`) plus **48 duplicate FASTA headers** across 7 raw files. Integrating `--trim-terminal-x` directly into SQUINT (PR #5) delivered 1.3–3.3× speedups, 22–79% fewer sparse columns, and uniform `--eval-ref` F1 gains while preserving 92.7–99.2% Pair Precision vs. Clustal Omega:

| Cohort | $N$ (uniq) | Raw `% X` | Time Raw -> TrimX | Sparse Cols Raw -> TrimX | Pair Prec (TrimX) | Pair F1 Raw -> TrimX |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| *Birnaviridae* (C–A–B) | 8 | 15.7% | 0.75 s -> **0.56 s** | 2,665 -> **2,082** | 0.963 | 0.621 -> **0.680** |
| *Permutotetraviridae* (C–A–B) | 11 | 25.1% | 1.30 s -> **0.79 s** | 3,743 -> **2,061** | **0.990** | 0.654 -> **0.796** |
| *Insthoviricetes* (−ssRNA) | 23 | 34.2% | 4.78 s -> **3.13 s** | 8,778 -> **3,688** | 0.968 | 0.373 -> **0.566** |
| `dark_clstr295` (unclassified) | 34 | 34.1% | 4.29 s -> **4.24 s** | 9,899 -> **3,580** | **0.992** | 0.644 -> **0.812** |
| *Amarillovirales* (+ssRNA) | 44 | 36.8% | 21.95 s -> **9.79 s** | 16,914 -> **6,238** | 0.961 | 0.248 -> **0.399** |
| *Nidovirales* (+ssRNA) | 47 | 59.6% | 33.28 s -> **10.06 s** | 29,524 -> **6,256** | 0.927 | 0.134 -> **0.347** |
| *Reovirales* (dsRNA) | 56 | 35.5% | 40.08 s -> **15.28 s** | 24,743 -> **10,245** | *3 comps* | *3 comps* |

![Figure S1: Terminal X-padding prevalence and --trim-terminal-x ablation](figures/figS1_trimx_ablation.png)
*Figure S1: Prevalence of terminal `X` padding across 14 `RdRp-scan` cohorts (A), runtime speedups (B), sparse column reduction (C), and blind `--eval-ref` Precision/F1 gains (D).*

---

## S3. Blind Multi-Scale Homology Partitioning & Decoy Calibration

Running `squint --mode protein --trim-terminal-x` blind across all three *Riboviria* genome classes, two blind multi-group pools, and the decoy benchmark:

| Cohort | Type / Genome Class | $N$ | Time (s) | Comps | Purity | MDL Saved | Horizon Bubbles | Max CL/GF |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| *Duplornaviricota* | Phylum (dsRNA) | 149 | 34.13 | 6 | **100.0%** | 9.3% | 759 | 10.3× |
| *Negarnaviricota* | Phylum (−ssRNA) | 241 | 43.02 | 3 | 86.7% | 11.3% | 1,148 | 7.5× |
| *Kitrinoviricota* | Phylum (+ssRNA) | 435 | 77.75 | 3 | 40.2% | 11.4% | 1,757 | 18.1× |
| `mixed_5groups_blind` | 5 orders/families | 133 | 25.96 | 5 | 82.7% | 10.7% | 560 | 55.2× |
| `dark_5clusters_blind` | 5 dark clusters | 277 | 7.99 | 2 | 63.5% | 21.1% | 180 | 98.0× |
| `decoy_calibration_pool` | 42 real + 30 decoys | 72 | 12.11 | 20 | **100.0%** | 9.9% | 278 | 3.3× |

- **100.0% order purity on *Duplornaviricota* (149/149):** Automatically separated *Ghabrivirales* (88 + 1 partial outlier), *Mindivirales* (7), and split *Reovirales* along its exact ICTV families (*Spinareoviridae* 33, *Sedoreoviridae* 17, *Seadornavirus*-like 3).
- **ICTV subphyla recovered in *Negarnaviricota* (241 seqs):** Separated *Polyploviricotina* (Comp #0: 111 *Ellioviricetes* + 19 *Insthoviricetes* + 3 *Monjiviricetes*), core *Haploviricotina* (Comp #1: 90 *Monjiviricetes* + 7 *Milneviricetes*), and sister classes *Chunqiuviricetes* (8) + *Yunchangviricetes* (3).
- **Zero false real-vs-decoy merges (`0/30`):** All 15 shuffled decoys stayed isolated singletons, all 15 reversed RdRps aligned exclusively to other reversed RdRps, and all 42 real RdRps formed their exact 3 pure family components.
- **`CL/GF` super-component signature:** Pure components exhibit `CL/GF ∈ [0.1×, 4.5×]`, whereas mixed super-components jump to `18.1×` (*Kitrinoviricota*), `55.2×` (`mixed_5groups_blind`), and `98.0×` (`dark_5clusters_blind`).

![Figure S2: Blind phylum partitioning, decoy calibration, and CL/GF diagnostic](figures/figS2_phylum_partitioning.png)
*Figure S2: Blind partitioning of dsRNA Duplornaviricota (A), −ssRNA Negarnaviricota (B), decoy specificity calibration (C), and the CL/GF super-component diagnostic scatter (D).*

---

## S4. Column Stratigraphy, Catalytic Motifs A/B/C & Coarse Horizon Bubbles

- **Exact catalytic motif placement:** In circularly permuted *Birnaviridae*, SQUINT aligned Motif C (col 767, 7/7) < Motif A (col 855, 6/7) < Motif B (col 931, 7/7) inside `GlobalFine`. In *Insthoviricetes*, Motifs A (16/16), B (16/16), and C (14/16) aligned in canonical A < B < C order. In *Amarillovirales*, 38/39 Motif C (`GDD`) instances aligned to col 3,203 (`GlobalFine`).
- **4,690 Coarse Horizon Bubbles:** Across 10 cohorts, **76.2–85.4%** of detected horizon bubbles carried positive Macro-PRIME biophysical gain (up to `+10.15 nats` in *Duplornaviricota*), overwhelmingly dominated by `Hydrophobic(AVILM)` (69.2%), followed by `Polar(STNQ)` (16.1%), `Basic(KRH)` (6.4%), and `Acidic(DE)` (3.5%).

![Figure S3: Multi-scale column stratigraphy and Coarse Horizon Bubbles](figures/figS3_stratigraphy_and_bubbles.png)
*Figure S3: Column-scale profiles and Motif A/B/C locations for Birnaviridae (A) and Insthoviricetes (B), Macro-PRIME gain across 4,690 bubbles (C), and biophysical shift landscape (D).*

---

## S5. Scale-Aware Ancestral Reconstruction (`squint ancestors`) & Hierarchical Storage

Running `squint ancestors` (ML branch-length optimization vs. `--no-opt-bl`) produced large likelihood gains ($\Delta\ln L = +22.8$ to $+186.0$) and a clean certainty gradient across homology scales:

| Cohort | ML Time (s) | $\Delta\ln L$ | Motif A/B/C ($p_{\max}$ / $H$) | GlobalFine other ($p_{\max}$ / $H$) | CladeLocalFine ($p_{\max}$ / $H$) | Root Motif C ($p_{\max}$) |
| :--- | ---: | ---: | :---: | :---: | :---: | :--- |
| *Birnaviridae* | 1.28 | `+22.8` | **0.919 / 0.365 b** | 0.772 / 1.018 b | 0.605 / 1.676 b | **`YAD` (0.970)** |
| *Insthoviricetes* | 13.85 | `+186.0` | **0.930 / 0.317 b** | 0.725 / 1.196 b | 0.616 / 1.652 b | **`SSD` (1.000)** |
| *Permutotetraviridae* | 2.23 | `+60.1` | — | 0.758 / 1.060 b | 0.632 / 1.558 b | — |
| `dark_clstr295` | 15.10 | `+100.0` | — | 0.899 / 0.435 b | 0.687 / 1.285 b | — |

On hierarchical storage (`squint convert` & `squint subset`), all 12 cohorts achieved **100% lossless `.hnex` <-> `.hdb` round-trip parity**. Above $N \approx 250$, indexed `.hdb` SQLite archives overtake flat sparse FASTA in compactness (**1.3× smaller** on `dark_5clusters_blind`, **1.9× smaller** on *Kitrinoviricota*: 11.3 MB vs. 21.4 MB) while serving `--scale global-core`, `--clade`, and `--region` queries in **14.8–21.7 ms**.

![Figure S4: Scale-aware marginal ASR and hierarchical storage scaling](figures/figS4_asr_and_storage.png)
*Figure S4: ASR certainty (A) and entropy/likelihood gain (B) stratified by homology scale; storage scaling of flat FASTA vs. .hnex/.hdb (C); sub-25 ms indexed SQLite query latency (D).*

---

## S6. Contiguous Alignable Islands (`squint islands`) & `--drop-private` Ablation

Because SQUINT's sparse MSA allocates each taxon's `LineagePrivate` insertion to non-overlapping columns, default sparse gap counting (`max_gap_cols = 2`) breaks conserved motifs whenever several taxa carry short 1–3 aa private loops. Per-taxon `--drop-private` bridging (folded into PR #5) bounds bridging by max per-taxon insertion length and strips sparse private columns from rendered island MSAs:

| Cohort (matched) | Mode | Islands | Max Island | Total Core | Motif A | Motif B | Motif C |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| *Insthoviricetes* (16) | default (`g<=2`) | 42 | 33 aa | 738 aa | 0% | 0% | 88% |
| | **`--drop-private` (`g<=15`)** | **26** | **225 aa** | **1,211 aa** | **88%** | **81%** | **88%** |
| *Reovirales* (54) | default (`g<=2`) | 50 | 67 aa | 922 aa | 68% | 0% | 7% |
| | **`--drop-private` (`g<=15`)** | **35** | **155 aa** | **1,532 aa** | **68%** | **24%** | **67%** |
| *Duplornaviricota* (138) | default (`g<=2`) | 74 | 67 aa | 1,357 aa | 5% | 12% | 5% |
| | **`--drop-private` (`g<=15`)** | **79** | **103 aa** | **2,687 aa** | **54%** | **33%** | **62%** |
| *Negarnaviricota* (215) | default (`g<=2`) | 50 | 33 aa | 732 aa | 0% | 0% | 0% |
| | **`--drop-private` (`g<=15`)** | **104** | **111 aa** | **2,505 aa** | **38%** | **3%** | **20%** |

![Figure S5: Contiguous alignable islands ablation](figures/figS5_islands_ablation.png)
*Figure S5: Motif A/B/C recovery (A), longest contiguous core island span (B), and max_gap_cols sensitivity curves comparing --drop-private vs. default sparse gap counting (C).*

---

## S7. Empirical Evaluation of Five Prospective New Features

| Prototype | Candidate SQUINT Feature | Key Quantitative Result on `RdRp-scan` |
| :--- | :--- | :--- |
| **A** | `squint partition --max-cl-gf-ratio` | Lifted purity on `mixed_5groups_blind` (**82.7% -> 99.2%** at `5×`), *Negarnaviricota* (**86.7% -> 94.6%** at `5×`), *Kitrinoviricota* (**40.2% -> 74.7%** at `10×`, **91.0%** at `3×`), and `dark_5clusters_blind` (**63.5% -> 83.4%**, unifying over-split `clstr_197+295+297` across `875` `GlobalFine` cols). |
| **B** | `squint islands --min-taxon-frac --concatenate` | Reduced mean column Shannon entropy by **19–52%** across all 6 curated cohorts vs. Clustal Omega at `>=50%` occupancy (e.g., *Amarillovirales* `2.77 -> 1.32 bits`, *Nidovirales* `2.80 -> 1.38 bits`). |
| **C** | `squint --allow-permutations` (2-cut probe) | Rescued synthetic C–A–B permutations (**+100.9 nats / 2× GlobalFine** on *Birnaviridae*, **6.2× GlobalFine** on *Insthoviricetes*), while proving real cross-phylum C–A–B vs. A–B–C pairs exceed the pairwise primary-sequence horizon even after un-permuting. |
| **D** | `squint --dedup-ids` & pre-flight audit | Cleanly handles the **48 duplicate headers** found across 7 raw `RdRp-scan` files without silent `--eval-ref` skips. |
| **E** | `squint recruit` (ancestral-root MDL) | Ancestral roots delivered **1.82× higher true-group MDL gain** (`+147.3` vs. `+80.8 nats`) with **0 misclassifications**, showing that native recruitment should align queries against full probabilistic `.hdb` profiles rather than hard MAP strings to retain 100% decoy specificity. |

![Figure S6: Empirical evaluation of five prospective SQUINT features](figures/figS6_new_feature_prototypes.png)
*Figure S6: Recursive clade-splitting Pareto frontier (A), core supermatrix Shannon entropy vs. Clustal Omega (B), 2-cut circular-permutation MDL scan (C), and ancestral-root vs. extant medoid recruitment (D).*

---

## S8. Practical Workflow & Reproducibility

```bash
# 1. Align and partition an RdRp cohort, stripping PalmDB terminal X padding
squint --mode protein --trim-terminal-x -T 8 cohort.fasta --hdb cohort.hdb

# 2. Inspect components & check CL/GF ratios; split super-components (CL/GF > 10x) if present
squint inspect cohort.hdb
squint subset cohort.hdb --component <id> --clade <node> -o subclade.fa

# 3. Extract dense, motif-preserving core islands for hmmbuild or phylogenetics
squint islands cohort.hdb --scale global-core --drop-private --max-gap-cols 15 \
  --min-cols 10 --min-taxa 3 --out-dir islands_core/

# 4. Run scale-aware marginal ancestral reconstruction
squint ancestors cohort.hdb -o ancestors.fa --profiles ancestors_profiles.tsv
```

To reproduce all analyses, tables, and figures end-to-end: `make all` (see [`README.md`](../README.md)).
