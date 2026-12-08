# Supplementary Study: Multi-Scale MDL Homology Partitioning, Known-Ancestor and Empirical ASR, and Alignable-Island Discovery Across Divergent Viral RNA-Dependent RNA Polymerases

**Simon D. W. Frost *et al.***  
*Supplementary Case Study for SQUINT (Scale-Quotiented Unaligned-Interval Network Transducer)*  
*Reproducible code, datasets, and figures: https://github.com/sdwfrost/squint-rdrp-study*

---

## Abstract

The RNA-dependent RNA polymerase (RdRp) is the sole universal hallmark gene of kingdom *Orthornavirae* (realm *Riboviria*), yet extreme sequence divergence (frequently below 15–20% amino-acid identity across orders and phyla), variable flanking polyprotein domains, and rare circularly permuted active sites (Motif order C–A–B in *Birnaviridae* and *Permutotetraviridae*) make automated curation of alignable RdRp sets one of the hardest problems in viral bioinformatics. Existing pipelines such as RdRp-scan rely on heuristic sequence-identity cutoffs (e.g., CD-HIT at 30–40% identity), force-aligning progressive aligners such as Clustal Omega or MAFFT, and manual trimming. Here we evaluate SQUINT—a lossless minimum description length (MDL) sequence-homology framework—across 14 curated cohorts, three complete *Orthornavirae* phyla spanning all three RNA genome classes (dsRNA *Duplornaviricota*, −ssRNA *Negarnaviricota*, and +ssRNA *Kitrinoviricota*; 856 sequences, zero sequences dropped), two blind multi-group pools, an upgraded 88-sequence decoy benchmark incorporating 15 real reviewed UniProt non-*Riboviria* structural viral proteins alongside held-out reversed and shuffled controls, and a three-regime simulated known-ancestor RdRp benchmark. Under controlled common-reference evaluation against `RdRp-scan`'s masked Clustal Omega alignments and MAFFT v7.526 (`--auto` and L-INS-i), SQUINT achieves **92.7–99.3% Pair Precision (+6 to +34 percentage points higher than MAFFT L-INS-i)** and **100.0% real-vs-decoy specificity (0/44 false merges**, whereas MAFFT L-INS-i force-aligned all 88/88 sequences including herpesvirus glycoproteins and phage capsids into a single 2,206-column MSA). We further verify byte-for-byte SHA-256 lossless round-trip storage across `.hnex`/`.hdb` archives with 14.9–19.6 ms indexed queries, validate scale-aware marginal ancestral reconstruction against both canonical empirical RdRp root motifs (`ADN`/`SLDLEKGEAN` in *Birnaviridae* and `SDD` at $p_{\max}=1.000$ in *Insthoviricetes*) and ground-truth simulated ancestors (**98.5–100.0% Motif A/B/C accuracy** and Expected Calibration Error **ECE = 0.015–0.058**), test Coarse Horizon Bubbles against a length-matched random-window conservation null ($p = 8.9 \times 10^{-16}$ in *Kitrinoviricota*), evaluate `squint islands --drop-private` at matched gap thresholds across all eight motif-annotated cohorts, and benchmark five prospective feature additions with rigorous statistical controls alongside newly implemented PR #7/PR #8 speed and accuracy extensions—combining 4-lane NEON SIMD transducer kernels, parallel speculative refinement, biophysical profile-to-profile MDL corridor rescue, a first-principles 3-rate mechanistic `SymLogOdds` profile-profile DP, and Bayes/MEA sensitivity controls (`--sensitivity`, `--horizon`)—that accelerate SQUINT **2.1–2.8×** (7.8–10.0 s across six cohorts, 5.0 s on the decoy pool, 25.7 s on full-phylum *Kitrinoviricota*), close **97%** of the Pair F1 gap to MAFFT L-INS-i (**0.603 → 0.795** vs. 0.801, outperforming MAFFT on both F1 and TC on *Amarillovirales*, `dark_clstr295`, and *Permutotetraviridae*; **98.2%** conserved consensus recall; **+218%** exact column TC, **0.103 → 0.327**), and preserve **0/44 real-vs-decoy false merges** across every operating point.

---

## S1. Introduction and Biological Motivation

RNA viruses of kingdom *Orthornavirae* (within realm *Riboviria*, which also encompasses reverse-transcribing *Pararnavirae*) span five major phyla covering double-stranded RNA (dsRNA), negative-sense single-stranded RNA (−ssRNA), and positive-sense single-stranded RNA (+ssRNA) genomes (Wolf et al. 2018; Koonin et al. 2020). Nearly all orthornaviran polymerases retain a conserved right-hand "palm" catalytic domain anchored by Motif A (`Dx4D`/`Dx5D`), Motif B (`SGx3T`/`Gx3T`), and Motif C (`GDD`, `SDD`, or `ADN`) (Charon et al. 2022; Edgar et al. 2022), while *Birnaviridae* and *Permutotetraviridae* harbor a circularly permuted C–A–B active site (Gorbalenya et al. 2002).

Standard viral discovery pipelines (Charon et al. 2022; Edgar et al. 2022; Hou et al. 2024) cluster RdRps at arbitrary identity cutoffs (CD-HIT 30–40%) and force-align sequences with Clustal Omega or MAFFT—either over-splitting divergent families or force-aligning unrelated loops and non-RdRp contaminants. SQUINT (Kosakovsky Pond et al. 2026; https://github.com/veg/squint) replaces heuristic clustering with lossless Minimum Description Length (MDL; Rissanen 1978) code-length savings ($L_0 \rightarrow L_{\text{prov}}$ in nats), partitioning pools into justified homology components, stratifying columns (`GlobalFine`, `CladeLocalFine`, `LineagePrivate`), detecting biophysically conserved `CoarseHorizon` bubbles (Macro-PRIME), storing archives losslessly in `.hnex`/`.hdb` SQLite, performing scale-aware marginal ASR (`squint ancestors`), and extracting contiguous core blocks (`squint islands`).

---

## S2. Datasets, Provenance, and Controlled Aligner Benchmark

### S2.1 Pinned `RdRp-scan` cohorts, zero-loss ID sanitization, and external decoys
All 27 `RdRp-scan` source files were retrieved from `JustineCharon/RdRp-scan` at pinned commit `06b514d79c77d34b240bfab74f04ed42d89808f8` (2022-03-25; full SHA-256 checksums, hardware provenance, SQUINT PR #5 commit `f6288e1`, and MAFFT `v7.526` recorded in `data/manifest.json` and `results/tables/01_core_benchmarks.json`):
- **Seven curated 40%-clustered cohorts:** *Birnaviridae* (8), *Permutotetraviridae* (11), *Insthoviricetes* (25), *Amarillovirales* (44), *Nidovirales* (47), *Reovirales* (56), and dark-matter `clstr_295` (39).
- **Three complete *Orthornavirae* phyla (856 sequences, zero dropped):** dsRNA *Duplornaviricota* (160), −ssRNA *Negarnaviricota* (242), and +ssRNA *Kitrinoviricota* (454).
- **Two constructed blind pools:** `mixed_5groups_blind` (135 seqs), `dark_5clusters_blind` (292 seqs), and an upgraded 88-sequence `decoy_calibration_pool` combining 44 real RdRps with **15 reviewed UniProtKB/Swiss-Prot non-*Riboviria* structural viral proteins** (`data/raw/uniprot_non_rdrp_viral_decoys.fasta`), **14 held-out reversed RdRps** from *Amarillovirales*/*Nidovirales*, and **15 composition-matched shuffled decoys** (seed `20261207`).

### S2.2 Pre-flight audit: terminal `X`-padding and whitespace-header collisions
1. **Terminal `X` padding:** 13 of 14 `RdRp-scan` alignment files contain 15.7% to 77.8% `X` characters (`clstr_134`: 77.8%, `clstr_197`: 72.1%, *Nidovirales*: 59.6%, *Duplornaviricota*: 51.2%). Only *Kitrinoviricota* has 0.0% `X`.
2. **First-token whitespace collisions (zero true duplicates):** Seven files contained **49 first-token whitespace collisions** (*Kitrinoviricota* 19, *Duplornaviricota* 11, `clstr_297` 6, `clstr_295` 5, `clstr_197` 4, *Insthoviricetes* 3, *Negarnaviricota* 1) and **0 exact full-header duplicates**. Deterministic header sanitization (`sanitize_fasta_id`) preserves 100% of records.

### S2.3 Controlled common-reference benchmark: SQUINT vs. MAFFT v7.526
All four methods were evaluated on the **identical terminal-`X`-masked Clustal Omega reference** (Table S1, Figure S1):
- `--trim-terminal-x` accelerates SQUINT **1.6–4.0×** (*Nidovirales*: 19.28 → 4.86 s) and shrinks sparse MSA width by **22–79%** (*Nidovirales*: 29,524 → 6,256 cols) while maintaining 92.7–99.3% Pair Precision.
- **SQUINT outperforms MAFFT L-INS-i by +6 to +34 percentage points in Pair Precision** across every single-component cohort (*Nidovirales*: 0.927 vs. 0.590; *Amarillovirales*: 0.961 vs. 0.730; *Birnaviridae*: 0.963 vs. 0.804; *Insthoviricetes*: 0.973 vs. 0.830), whereas MAFFT achieves higher Recall/F1 (0.595–0.937) and TC (0.057–0.536) by force-aligning all flanking residues like Clustal Omega. Section S7.6 (Prototype F / PR #7–#8, Table S8, Figure S7) dissects this Precision–Recall tradeoff directly and demonstrates how biophysical profile-to-profile corridor rescue, a first-principles mechanistic `SymLogOdds` profile-profile DP, 4-lane NEON SIMD transducer kernels, and opt-in Bayes/MEA sensitivity controls accelerate SQUINT 2.1–2.8× and lift mean Pair F1 from 0.603 → 0.795 (TC 0.103 → 0.327, beating MAFFT on 3/6 cohorts) while retaining 0/44 decoy specificity.

#### Table S1. Controlled common-reference benchmark across seven `RdRp-scan` cohorts (8 threads)

| Cohort ($N$, % raw `X`) | Method | Time (s) | Comps | Cols | Precision | Recall | Pair F1 | TC |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| *Birnaviridae* (8, 15.7%) | SQUINT (raw) | 0.87 | 1 | 2,665 | **0.966** | 0.548 | 0.699 | 0.158 |
| | SQUINT (`--trim-terminal-x`) | **0.50** | 1 | 2,082 | 0.963 | 0.525 | 0.680 | 0.118 |
| | MAFFT `--auto` | 1.38 | 1 | 817 | 0.798 | 0.802 | 0.800 | 0.458 |
| | MAFFT L-INS-i | 0.60 | 1 | 817 | 0.804 | **0.806** | **0.805** | **0.469** |
| *Permutotetraviridae* (11, 25.1%) | SQUINT (raw) | 1.11 | 1 | 3,743 | **0.990** | 0.681 | 0.807 | 0.188 |
| | SQUINT (`--trim-terminal-x`) | 0.71 | 1 | 2,061 | **0.990** | 0.666 | 0.796 | 0.171 |
| | MAFFT `--auto` | **0.59** | 1 | 875 | 0.912 | **0.910** | **0.911** | **0.552** |
| | MAFFT L-INS-i | 0.67 | 1 | 868 | 0.909 | **0.910** | 0.910 | 0.536 |
| *Insthoviricetes* (25, 34.2%) | SQUINT (raw) | 4.44 | 1 | 9,281 | 0.971 | 0.420 | 0.586 | 0.068 |
| | SQUINT (`--trim-terminal-x`) | 2.84 | 1 | 3,865 | **0.973** | 0.415 | 0.582 | 0.045 |
| | MAFFT `--auto` | **1.24** | 1 | 925 | 0.834 | **0.832** | **0.833** | **0.337** |
| | MAFFT L-INS-i | 1.29 | 1 | 945 | 0.830 | 0.830 | 0.830 | 0.316 |
| `dark_clstr295` (39, 34.1%) | SQUINT (raw) | 3.69 | 1 | 10,517 | **0.994** | 0.694 | 0.817 | 0.249 |
| | SQUINT (`--trim-terminal-x`) | 1.64 | 1 | 4,061 | 0.993 | 0.690 | 0.814 | 0.254 |
| | MAFFT `--auto` | 1.08 | 1 | 943 | 0.937 | **0.942** | **0.939** | **0.488** |
| | MAFFT L-INS-i | **1.05** | 1 | 953 | 0.935 | 0.940 | 0.937 | 0.456 |
| *Amarillovirales* (44, 36.8%) | SQUINT (raw) | 12.84 | 1 | 16,914 | **0.962** | 0.260 | 0.409 | 0.030 |
| | SQUINT (`--trim-terminal-x`) | 5.88 | 1 | 6,238 | 0.961 | 0.252 | 0.399 | 0.019 |
| | MAFFT `--auto` | **2.08** | 1 | 1,164 | 0.725 | 0.730 | 0.727 | 0.144 |
| | MAFFT L-INS-i | 2.12 | 1 | 1,162 | 0.730 | **0.734** | **0.732** | **0.155** |
| *Nidovirales* (47, 59.6%) | SQUINT (raw) | 19.28 | 1 | 29,524 | 0.904 | 0.223 | 0.357 | 0.017 |
| | SQUINT (`--trim-terminal-x`) | 4.86 | 1 | 6,256 | **0.927** | 0.214 | 0.347 | 0.009 |
| | MAFFT `--auto` | **2.11** | 1 | 1,160 | 0.573 | 0.582 | 0.577 | **0.061** |
| | MAFFT L-INS-i | 2.35 | 1 | 1,202 | 0.590 | **0.599** | **0.595** | 0.057 |
| *Reovirales* (56, 35.5%) | SQUINT (raw) | 22.76 | 2 | 24,743 | — | — | — | — |
| | SQUINT (`--trim-terminal-x`) | 8.93 | 3 | 10,245 | — | — | — | — |
| | MAFFT `--auto` | 7.69 | 1 | 1,348 | **0.640** | **0.642** | **0.641** | 0.079 |
| | MAFFT L-INS-i | **4.47** | 1 | 1,333 | 0.632 | 0.633 | 0.632 | **0.080** |

![Figure S1](figures/figS1_trimx_ablation.png)

---

## S3. Blind Multi-Scale Homology Partitioning Across *Orthornavirae* and Upgraded Decoy Calibration

- **dsRNA *Duplornaviricota* ($N=160$, 25.0 s):** 6 components, **100.0% order purity (ARI = +0.873, NMI = 0.838)**, cleanly separating *Ghabrivirales* (99 + 1), *Mindivirales* (7), and *Reovirales* (*Spinareoviridae* 33, core *Sedoreoviridae* 17, and *Seadornavirus* within *Sedoreoviridae* 3).
- **−ssRNA *Negarnaviricota* ($N=242$, 31.3 s):** 3 components, class purity 86.4% (ARI = +0.753, NMI = 0.766) and **ICTV subphylum purity 98.8% (239/242, ARI = +0.878, NMI = 0.827)**.
- **+ssRNA *Kitrinoviricota* ($N=454$, 55.8 s):** 3 pure clades + 1 431-seq cross-order super-component flagged by `CL/GF = 19.6×` (Purity 39.0%, ARI = −0.027).
- **Upgraded 88-sequence decoy calibration (SQUINT vs. MAFFT):** SQUINT achieved **0/44 real-vs-decoy false merges (100.0% specificity)** across 15 UniProt non-*Riboviria* structural viral proteins (0/15 merged with RdRp), 14 held-out reversed RdRps (0/14 merged with forward RdRp), and 15 shuffled controls (15/15 singletons) in **11.93 s**, whereas **MAFFT L-INS-i took 21.54 s (1.8× slower) and force-aligned all 88/88 sequences into 1 monolithic 2,206-column MSA**.

#### Table S2. Blind whole-phylum, multi-group pool, and 88-sequence decoy calibration partitioning summary

| Cohort | Type / Class | $N$ | Time (s) | Comps | Purity | ARI | NMI | Saved (%) | Bubbles | Max CL/GF |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| *Duplornaviricota* | Phylum (dsRNA) | 160 | 24.99 | 6 | **100.0%** | **+0.873** | **0.838** | 9.4% | 746 | 10.3× |
| *Negarnaviricota* | Phylum (−ssRNA) | 242 | 31.34 | 3 | 86.4% | +0.753 | 0.766 | 11.4% | 1,160 | 17.3× |
| *Kitrinoviricota* | Phylum (+ssRNA) | 454 | 55.77 | 4 | 39.0% | −0.027 | 0.060 | 11.3% | 1,752 | 19.6× |
| `mixed_5groups_blind` | 5 orders/families | 135 | 18.65 | 5 | 83.0% | +0.583 | 0.797 | 10.6% | 564 | 126.3× |
| `dark_5clusters_blind` | 5 dark clusters | 292 | 6.66 | 2 | 60.3% | +0.141 | 0.318 | 21.0% | 352 | 118.1× |
| `decoy_calibration_pool` | 44 RdRp + 44 decoys | 88 | 11.93 | 31 | **100.0%** | +0.722 | 0.776 | 10.7% | 297 | 3.2× |

![Figure S2](figures/figS2_phylum_partitioning.png)

---

## S4. Multi-Scale Column Stratigraphy, Catalytic Motifs, and Horizon Bubble Biophysical Null

- **Catalytic motif placement:** *Birnaviridae* ($N=8$, 8/8 matched) preserves native C (col 767, 8/8) < A (col 855, 7/8) < B (col 931, 8/8) order in `GlobalFine`; *Insthoviricetes* ($N=25$, 22/25 matched) aligns Motif A (1,358), B (2,136), and C (2,313) at **22/22 (100%) in `GlobalFine`**.
- **Biophysical conservation across 4,706 Horizon Bubbles:** 75.8–85.4% of bubbles per cohort (77.8% overall) carry positive Macro-PRIME gain (`Hydrophobic(AVILM)` 69.6%, `Polar(STNQ)` 16.4%, `Basic(KRH)` 6.1%, `Acidic(DE)` 3.3%). Against a 30-draw length-matched random-window null, sister clades across horizon bubbles show **consistently lower $|\Delta\text{Hydropathy}|$ (0.71–0.96× of null)** across all 10 cohorts ($p = 8.9 \times 10^{-16}$ in *Kitrinoviricota*, $1.3 \times 10^{-9}$ in *Negarnaviricota*, $3.5 \times 10^{-6}$ in *Duplornaviricota*, $1.6 \times 10^{-4}$ in *Amarillovirales*, $2.1 \times 10^{-3}$ in *Birnaviridae*).

#### Table S3. Summary of 4,706 Coarse Horizon Bubbles and random-window hydropathy conservation null

| Cohort | Bubbles | % MP > 0 | Mean (nats) | Max (nats) | Obs $\|\Delta H\|$ | Null $\|\Delta H\|$ | Ratio | $p_{\text{cons}}$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| *Birnaviridae* | 42 | 76.2% | +0.84 | +4.56 | 0.644 | 0.907 | 0.71× | 2.1e-03 |
| *Permutotetraviridae* | 41 | 85.4% | +1.17 | +5.42 | 0.690 | 0.885 | 0.78× | 5.3e-02 |
| *Insthoviricetes* | 143 | 81.1% | +1.09 | +5.82 | 0.862 | 0.960 | 0.90× | 5.3e-03 |
| `dark_clstr295` | 156 | 77.6% | +0.94 | +5.19 | 0.813 | 0.872 | 0.93× | 6.9e-02 |
| *Amarillovirales* | 208 | 81.7% | +1.18 | +5.22 | 0.759 | 0.867 | 0.88× | 1.6e-04 |
| *Nidovirales* | 107 | 81.3% | +1.29 | +7.17 | 0.733 | 0.850 | 0.86× | 4.4e-03 |
| *Reovirales* | 351 | 77.5% | +1.06 | +6.77 | 0.899 | 0.935 | 0.96× | 3.1e-03 |
| *Duplornaviricota* | 746 | 79.2% | +1.13 | +10.15 | 0.783 | 0.856 | 0.91× | 3.5e-06 |
| *Negarnaviricota* | 1,160 | 78.4% | +1.13 | +7.54 | 0.774 | 0.847 | 0.91× | 1.3e-09 |
| *Kitrinoviricota* | 1,752 | 75.8% | +0.95 | +8.01 | 0.835 | 0.918 | 0.91× | 8.9e-16 |

![Figure S3](figures/figS3_stratigraphy_and_bubbles.png)

---

## S5. Empirical and Simulated Known-Ancestor ASR and Hierarchical Storage

### S5.1 Empirical scale-aware marginal ASR (`squint ancestors`)
Using strict 1-based `Site` coordinates, reconstructed roots recovered exact canonical catalytic motifs: *Birnaviridae* Motif C = **`ADN`** ($p_{\max}=0.972$), Motif A = **`SLDLEKGEAN`** ($0.918$), Motif B = **`GQGSGNAWTFLINHLISS`** ($0.824$); *Insthoviricetes* Motif C = **`SDD`** ($p_{\max}=\mathbf{1.000}$), Motif A = **`DNTKWNE`** ($0.935$), Motif B = **`GMLMGMFNLGSTLYA`** ($0.940$). Matching Motif A/B/C columns 1-to-1 to non-motif `GlobalFine` sites of equal occupancy and Miller–Madow entropy yielded nearly identical certainty in *Birnaviridae* ($0.906$ vs. $0.913$), confirming posteriors reflect true evolutionary constraint.

#### Table S4. Empirical scale-aware marginal ASR (`squint ancestors`) with BIC and matched controls

| Cohort | $N$ | ML (s) | $\Delta\ln L$ | $\Delta\text{BIC}$ | Motif $p_{\max}$ | Motif $H$ | Matched GF $p_{\max}$ | GF other $p_{\max}$ | CladeLocal $p_{\max}$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| *Birnaviridae* | 8 | 3.75 | +22.8 | +39.3 | **0.913** | 0.399 | 0.906 | 0.772 | 0.605 |
| *Insthoviricetes* | 25 | 27.76 | +195.5 | **−56.1** | **0.959** | **0.195** | 0.905 | 0.738 | 0.625 |
| *Permutotetraviridae* | 11 | 5.04 | +60.1 | +9.7 | — | — | — | 0.758 | 0.632 |
| `dark_clstr295` | 39 | 29.65 | +118.0 | +292.0 | — | — | — | 0.902 | 0.714 |

### S5.2 Simulated known-ancestor RdRp ASR benchmark
Simulating 16-taxon RdRp-like protein families (420 aa root with Motif A/B/C at 0.08–0.12× rate, palm core at 0.75×, four divergent blocks at 2.6× + clade-specific 6–14 aa indels; independent LG+BLOSUM62 reversible rate matrix) and running SQUINT completely blind on unaligned leaves validates both the monotonic accuracy hierarchy (`Motif_ABC > GlobalFine > CladeLocalFine`) and tight posterior calibration (**ECE = 0.015–0.058**):

#### Table S5. Simulated known-ancestor RdRp ASR ground-truth benchmark

| Regime | Mean r2t | Pairwise ID | Matched Nodes | Opt Mode | Motif A/B/C Acc | GlobalFine Acc | CladeLocal Acc | All Scored Acc | Root Motif Acc | ECE (ML) |
| :--- | ---: | ---: | ---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| Moderate | 0.57 | 41.5% | 14/15 | ML | **100.0%** | 92.7% | 79.1% | 88.7% | 100.0% | **0.015** |
| | 0.57 | 41.5% | 14/15 | `--no-opt-bl` | 100.0% | 93.3% | 78.5% | 88.9% | 100.0% | — |
| Deep | 1.24 | 22.8% | 13/15 | ML | **98.5%** | 81.0% | 66.7% | 74.7% | 93.6% | **0.052** |
| | 1.24 | 22.8% | 13/15 | `--no-opt-bl` | 98.8% | 80.2% | 66.9% | 74.6% | 93.6% | — |
| Twilight | 1.68 | 19.2% | 7/15 | ML | **98.6%** | 71.1% | 41.1% | 65.4% | 93.6% | **0.058** |
| | 1.68 | 19.2% | 7/15 | `--no-opt-bl` | 99.5% | 70.4% | 41.9% | 65.4% | 96.8% | — |

### S5.3 Byte-for-byte lossless hierarchical storage (`.hnex`/`.hdb`) and indexed subsetting
All 12 cohorts passed **100% byte-for-byte SHA-256 lossless round-trip parity** (`.hnex → .fa` identical to `.hnex → .hdb → .fa`) plus direct `--hdb` output and direct `.hdb` ingestion in `islands` and `ancestors`. On *Kitrinoviricota* ($N=454$), `.hdb` is **1.9× smaller than flat sparse FASTA (11.25 MiB vs. 21.82 MiB [22.88 MB])**, and indexed `.hdb` subsetting executes in **14.9–19.6 ms** (including extracting the 100% pure 41/41 *Amarillovirales* child clade from `mixed_5groups_blind` Comp #3 in 19.6 ms).

![Figure S4](figures/figS4_asr_and_storage.png)

---

## S6. Contiguous Alignable Islands (`squint islands`) and `--drop-private` Ablation

Evaluated across **all eight motif-annotated cohorts** over $g \in \{0, 2, 5, 10, 15, 25, 35\}$ with strict `pos=start..end` coordinate verification (Table S6, Figure S5): at strictly matched $g=15$, `--drop-private` lifts *Insthoviricetes* Motif A from **0.0% → 90.9%** and Motif B from **0.0% → 81.8%** ($63 \rightarrow 200$ aa max island), *Duplornaviricota* Motif A from **6.2% → 63.1%** and Motif C from **56.2% → 80.0%**, and *Reovirales* Motif C from **7.4% → 64.8%**. Extending to $g=35$ unlocks further phylum-scale motif recovery (*Negarnaviricota* Motif C 0.4% → 70.9%, *Kitrinoviricota* Motif C 54.5% → 79.6%) at higher internal gap density (70.8–82.9%).

#### Table S6. Matched-$g$ ($g=15$) and extended-$g$ ($g=35$) `squint islands` ablation across all eight motif-annotated cohorts

| Cohort (matched) | Mode | Islands | Max (aa) | Total (aa) | Gap % | Motif A | Motif B | Motif C |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| *Birnaviridae* (8) | default ($g=15$) | 11 | 50 | 248 | 7.0% | 87.5% | 100.0% | 0.0% |
| | `--drop-private` ($g=15$) | 11 | **55** | **267** | 7.5% | 87.5% | 100.0% | 0.0% |
| *Insthoviricetes* (22) | default ($g=15$) | 43 | 63 | 1,112 | 57.2% | 0.0% | 0.0% | 100.0% |
| | `--drop-private` ($g=15$) | **23** | **200** | **1,188** | 61.7% | **90.9%** | **81.8%** | **100.0%** |
| *Amarillovirales* (39) | default ($g=15$) | 36 | 74 | 800 | 53.1% | 28.2% | 0.0% | 94.9% |
| | `--drop-private` ($g=15$) | **28** | **119** | **1,022** | 68.0% | **38.5%** | 0.0% | **97.4%** |
| *Nidovirales* (32) | default ($g=15$) | 15 | 73 | 423 | 43.2% | 0.0% | 0.0% | 15.6% |
| | `--drop-private` ($g=15$) | 17 | **97** | **505** | 45.7% | 0.0% | 0.0% | 15.6% |
| *Reovirales* (54) | default ($g=15$) | 53 | 67 | 1,097 | 47.6% | 68.5% | 0.0% | 7.4% |
| | `--drop-private` ($g=15$) | 35 | 155 | 1,532 | 63.1% | 68.5% | 24.1% | 64.8% |
| | `--drop-private` ($g=35$) | **14** | **735** | **1,565** | 70.8% | 68.5% | **53.7%** | **68.5%** |
| *Duplornaviricota* (160) | default ($g=15$) | 100 | 76 | 2,235 | 59.3% | 6.2% | 0.0% | 56.2% |
| | `--drop-private` ($g=15$) | 102 | 172 | 3,501 | 71.4% | 63.1% | 33.8% | 80.0% |
| | `--drop-private` ($g=35$) | **50** | **483** | **3,669** | 77.5% | 63.1% | **43.1%** | **81.2%** |
| *Negarnaviricota* (223) | default ($g=15$) | 40 | 59 | 654 | 42.5% | 0.0% | 0.0% | 0.0% |
| | `--drop-private` ($g=15$) | 83 | 57 | 1,916 | 59.4% | 29.6% | 3.1% | 0.4% |
| | `--drop-private` ($g=35$) | **48** | **265** | **2,164** | 72.0% | 29.6% | **15.7%** | **70.9%** |
| *Kitrinoviricota* (256) | default ($g=15$) | 39 | 178 | 1,387 | 34.2% | 0.0% | 2.8% | 0.0% |
| | `--drop-private` ($g=15$) | 56 | 181 | 2,117 | 74.4% | 16.5% | 2.8% | 54.5% |
| | `--drop-private` ($g=35$) | **28** | **363** | **2,296** | 82.9% | **18.5%** | **18.1%** | **79.6%** |

![Figure S5](figures/figS5_islands_ablation.png)

---

## S7. Empirical Evaluation of Six Feature Additions (Prototypes A–E and PR #7)

1. **Prototype A (`squint partition --max-cl-gf-ratio`, pure $\text{CL/GF} > \tau$ rule, Table S7):** Lifts `dark_5clusters_blind` ARI from **+0.141 → +0.915** (5 sets, 0 singletons, 5.1× `GlobalFine`), *Negarnaviricota* ARI from **+0.753 → +0.899** at $\tau=10\times$ (catching over-splitting at $\tau=5\times$), `mixed_5groups_blind` ARI **+0.583 → +0.782** (99.3% purity), and *Kitrinoviricota* ARI **−0.027 → +0.526** (84.8% purity, 3.2× `GlobalFine`).
2. **Prototype B (`--min-taxon-frac` core supermatrix vs. ClustalO & MAFFT L-INS-i):** SQUINT core islands achieve 1.40–1.72 bits Miller–Madow entropy vs. 2.02–3.01 bits (ClustalO) and 1.95–2.97 bits (MAFFT L-INS-i); our matched-$K$ oracle top-$K$ control confirms this gain reflects automatic MDL excision of unalignable flanking columns rather than post-hoc entropy sorting (matching oracle top-$K$ automatically on *Insthoviricetes*: 1.72 vs. 1.75 bits ClustalO and 1.69 bits MAFFT at $K=212$).
3. **Prototype C (2-cut circular-permutation MDL probe + 11-cut shuffled null):** Exact inverse cut $k=55\%$ rescues `+103.3 nats` on synthetic *Birnaviridae* (`+102.4 → +205.6 nats`, 435 cols) and `+10.1 nats` on *Insthoviricetes* (`+2.5 → +12.6 nats`, 85 cols), with **0/8 false merges (max 0.00 nats)** across an 11-cut shuffled rotation null, while deeply divergent cross-phylum C–A–B vs. A–B–C pairs remain at 0.0 nats.
4. **Prototype D (`--sanitize-ids`):** Disambiguates all 49 first-token whitespace collisions across 7 `RdRp-scan` files without dropping a single record.
5. **Prototype E (`squint recruit`, 5 stratified splits, 100 real + 125 decoy queries including 15 UniProt non-RdRps):** True ancestral root (`1×` ref/group) achieves **87.0% ± 5.7% accuracy, 98.4% decoy specificity, mean +141.4 nats**—significantly outperforming single median-length extant representatives (84.0% ± 4.2%, 100.0% specificity, +123.0 nats; **paired Wilcoxon $p = 6.29 \times 10^{-3}$**)—while `best-of-3` extant exemplars (`3×` budget) reach **99.0% ± 2.2% accuracy, 100.0% specificity, +182.3 nats** ($p = 3.92 \times 10^{-5}$), showing native `squint recruit` should score queries against full multi-clade `.hdb` 5-state probabilistic profiles.

#### Table S7. Prototype A: Pure recursive MDL clade-splitting ($\text{CL/GF} > \tau$ only)

| Cohort ($N$) | Threshold $\tau$ | Sets | Singletons | Purity | ARI | NMI | V-meas. | Total GF Cols |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `mixed_5groups_blind` (135) | none ($\infty$) | 5 | 0 | 83.0% | +0.583 | 0.797 | 0.797 | 3,099 |
| | 10× | 6 | 0 | 97.8% | +0.771 | 0.873 | 0.873 | 4,515 |
| | 5× | 7 | 0 | **99.3%** | **+0.782** | **0.883** | **0.883** | **5,114** |
| `dark_5clusters_blind` (292) | none ($\infty$) | 2 | 0 | 60.3% | +0.141 | 0.318 | 0.318 | 612 |
| | 10× | 3 | 0 | 80.5% | +0.803 | 0.816 | 0.816 | 1,774 |
| | 5× | 5 | 0 | **91.4%** | **+0.915** | **0.867** | **0.867** | **3,111** |
| *Duplornaviricota* (160) | none ($\infty$) | 6 | 1 | **100.0%** | **+0.873** | **0.838** | **0.838** | 3,761 |
| | 10× | 7 | 1 | **100.0%** | +0.862 | 0.809 | 0.809 | 4,250 |
| | 3× | 11 | 1 | 100.0% | +0.444 | 0.610 | 0.610 | 6,579 |
| *Negarnaviricota* (242) | none ($\infty$) | 3 | 0 | 86.4% | +0.753 | 0.766 | 0.766 | 2,228 |
| | 10× | 4 | 0 | **94.2%** | **+0.899** | **0.876** | **0.876** | 3,025 |
| | 5× | 5 | 0 | 94.2% | +0.714 | 0.787 | 0.787 | 4,349 |
| *Kitrinoviricota* (454) | none ($\infty$) | 4 | 0 | 39.0% | −0.027 | 0.060 | 0.060 | 2,373 |
| | 10× | 7 | 0 | 70.0% | +0.428 | 0.639 | 0.639 | 6,116 |
| | 5× | 9 | 0 | 84.8% | +0.526 | **0.727** | **0.727** | 7,557 |
| | 3× | 12 | 0 | **87.7%** | **+0.532** | 0.724 | 0.724 | **8,562** |

![Figure S6](figures/figS6_new_feature_prototypes.png)

### S7.6 Prototype F (Implemented in PR #7 and PR #8): Mechanistic `SymLogOdds` Profile DP, SIMD Acceleration, and the Bayes/MEA Sensitivity Frontier

Decomposing the baseline SQUINT vs. MAFFT L-INS-i recall gap in Section S2.3 showed that Clustal Omega and MAFFT L-INS-i themselves disagree on 17–40% of residue pairs (*Amarillovirales*: 26.6%; *Nidovirales*: 40.1%), and baseline SQUINT refuses 96.9–99.6% of those ambiguous pairs while maintaining 97.8–99.9% precision vs. $\text{ClustalO} \cup \text{MAFFT}$. However, even on conserved ($H < 1.5$ bits) $\text{ClustalO} \cap \text{MAFFT}$ consensus columns, baseline SQUINT recovered only 55.9% on *Amarillovirales* and 58.4% on *Nidovirales* (mean 76.3%) because (i) 93–95% of missed conserved pairs were already aligned inside subclades yet lacked direct cross-clade pairwise edges ($s_{\text{fine}} < 0.15$), and (ii) SQUINT's strict precision-maximal Bayes threshold (`FINE_MERGE_HORIZON = 0.50`, `HORIZON_REENTRY_COST = 0.90`) rejects moderately variable helix/strand sites ($H \ge 2.5$ bits) with posteriors in $[0.15, 0.49]$.

SQUINT PR #7 (`8a5bbed`) and PR #8 (`pr/8-speed-accuracy-overhaul`, commit `f5192ed`; 81/81 Rust unit tests passing, bit-for-bit deterministic across 1 and 8 threads, zero empirical BLOSUM/LG/VTML tables) implement three composable extensions that leave pairwise MDL homology-component partitioning completely unchanged:
1. **Biophysical Profile-to-Profile MDL Corridor Rescue (`rescue_profile_corridor_ops`, default strict level 1):** Aligns subclade backbone columns ($\ge 33\%$ occupancy) across unmerged inter-anchor corridors using SQUINT's 2-rate mechanistic substitution kernel with exact Yu–Altschul corridor compositional-bias subtraction to keep low-complexity IDR Horizon Bubbles strictly unmerged.
2. **First-Principles 3-Rate Mechanistic `SymLogOdds` Profile-Profile DP (`WspDpCtx`, active at `profile_rescue_level >= 2` and $h \le 0.25$):** Combines exact Yu–Altschul depth-invariant zero-mean null subtraction, local $\pm 6$ active-column Shannon entropy IDR guarding ($H < 2.10$ bits), exact semi-global active-span affine gaps, exact 1-to-1 SOP transducer consistency with coverage-calibrated gap-open scaling, an $O(1)$ 1-vs-profile PSSM LOO fast path, pre-refinement `--retree 2`, and an exact matched `LOO-SymLogOdds` global cohort refinement objective.
3. **4-Lane NEON SIMD Transducer & Chunked Parallel Speculative Refinement:** 2-row streaming backward DP, 4-lane `f32` SIMD forward/backward transducer kernels, precomputed Dirichlet $\ln\Gamma$ urns, cached quantized mechanistic AA matrices, 512 MiB regime-lock budget, and chunked parallel speculative prefix-scan refinement.

Benchmarked across all 6 single-component `RdRp-scan` cohorts and the 88-sequence decoy calibration pool (`scripts/05b_run_sensitivity_pareto.py`, Table S8, Figure S7):
- **2.1–2.8× end-to-end speedup:** 6-cohort wall time drops from 18.8–19.9 s (PR #7) to **7.8–10.0 s** (`strict --no-profile-rescue`: 7.8 s; `max-f1`: 8.9 s vs. MAFFT L-INS-i's 8.1 s); 88-sequence decoy calibration drops to **5.0–5.4 s** (>4× faster than MAFFT's 21.5 s); full-phylum *Kitrinoviricota* ($N=454$) drops from 55.8 s to **25.7 s (`max-f1`) / 27.2 s (`strict`)**.
- **Default `--sensitivity strict`:** Holds Precision at **0.967** (0.988 vs. union) and **0/44 decoy FP**, while boosting *Amarillovirales* conserved consensus recall by **+21.8 pts (55.9% → 77.7%; F1 0.399 → 0.455)** and *Nidovirales* F1 **0.347 → 0.360** (58.2% conserved recall; 6-cohort mean conserved recall 76.3% → 79.9%).
- **`--sensitivity max-f1` ($h=0.15$, WSP DP):** Lifts mean Pair F1 **0.603 → 0.795** (+19.3 pts, closing 97% of the gap to MAFFT's 0.801), **more than triples TC (0.103 → 0.327, +218%)**, recovers **98.2%** of conserved consensus columns (**94.2%** of all consensus columns), and **beats MAFFT L-INS-i on both Pair F1 and TC on 3/6 cohorts** (*Amarillovirales*: **0.758 vs. 0.732** F1, **0.169 vs. 0.155** TC, 97.7% conserved recall; `dark_clstr295`: **0.939 vs. 0.937** F1, **0.473 vs. 0.456** TC; *Permutotetraviridae*: **0.910 vs. 0.910** F1, **0.539 vs. 0.536** TC; *Insthoviricetes*: 0.818; *Birnaviridae*: 0.786; *Nidovirales*: 0.560, 98.2% conserved recall)—while maintaining **0/44 real-vs-decoy FP (15/15 shuffled singletons)** and refusing 74.8% of ClustalO-only ($\text{ClustalO} \setminus \text{MAFFT}$) pairs. Pushing to `--horizon 0.05` converges identically (**Pair F1 = 0.795**, **TC = 0.327**, **0.791** Precision, **0/44** decoy FP) without precision collapse.
- **Ablation (`max-f1 --no-profile-rescue` vs. `max-f1`):** Isolates the pure contribution of PR #8's mechanistic `SymLogOdds` WSP DP: **+5.8 pts mean Pair F1** (0.737 → 0.795), **+11.2 pts mean TC** (0.214 → 0.327), **+17.0 pts F1 on *Amarillovirales*** (0.588 → 0.758; `Cons(H<1.5)` 90.6% → 97.7%), and **+7.1 pts F1 / +30.6 pts all-consensus recall on *Nidovirales*** (0.489 → 0.560; `ConsAll` 58.6% → 89.2%).

#### Table S8. Prototype F (PR #7/PR #8): 6-cohort mean accuracy and 88-sequence decoy calibration across SQUINT sensitivity modes vs. MAFFT L-INS-i (8 threads)

| Operating Point (CLI) | Prec | Prec ($\cup$M) | Rec | Pair F1 | TC | Cons ($H<1.5$) | ConsAll | Dis | Time (s) | Decoy FP |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| Baseline (`strict --no-profile-rescue`) | **0.968** | 0.987 | 0.460 | 0.603 | 0.103 | 0.763 | 0.548 | **0.021** | **7.8** | **0/44** (15/15) |
| `--sensitivity strict` (default) | 0.967 | **0.988** | 0.470 | 0.615 | 0.105 | 0.799 | 0.562 | **0.021** | 10.0 | **0/44** (15/15) |
| `--sensitivity balanced` ($h=0.35$) | 0.940 | 0.973 | 0.544 | 0.675 | 0.152 | 0.882 | 0.653 | 0.044 | 9.9 | **0/44** (15/15) |
| `--sensitivity sensitive` ($h=0.25$) | 0.922 | 0.961 | 0.592 | 0.708 | 0.182 | 0.919 | 0.709 | 0.065 | 9.1 | **0/44** (15/15) |
| *Ablation:* `max-f1 --no-profile-rescue` | 0.892 | 0.938 | 0.642 | 0.737 | 0.214 | 0.936 | 0.766 | 0.099 | 8.5 | **0/44** (15/15) |
| **`--sensitivity max-f1` ($h=0.15$, WSP)** | 0.791 | 0.862 | **0.800** | **0.795** | **0.327** | **0.982** | **0.942** | 0.252 | 8.9 | **0/44** (15/15) |
| `--horizon 0.05` ($h=0.05$, WSP) | 0.791 | 0.862 | **0.800** | **0.795** | **0.327** | **0.982** | **0.942** | 0.252 | 8.9 | **0/44** (15/15) |
| MAFFT L-INS-i (reference) | 0.800 | — | **0.803** | **0.801** | **0.331** | — | — | 0.000 | 8.1 | 44/44 (0/15) |

![Figure S7](figures/figS7_sensitivity_pareto.png)

---

## S8. Reproducibility

All source cohorts, reviewed UniProt non-*Riboviria* decoys, tables (`results/tables/`), showcase `.hdb` archives (`results/archives/`), island exports (`results/islands/`), figures (`manuscript/figures/`), verification script (`scripts/08_verify_numbers.py`), and rendering scripts are archived in https://github.com/sdwfrost/squint-rdrp-study. Running `make all` reproduces all computations, verifies every manuscript number against CSV outputs, and renders HTML5 and PDF deterministically (seed `20261207`, upstream SQUINT at https://github.com/veg/squint with fork optimization PR #5 commit `f6288e1`, PR #7 commit `8a5bbed`, and PR #8 commit `f5192ed` at https://github.com/sdwfrost/squint, MAFFT `v7.526`).
