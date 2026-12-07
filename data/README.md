# Data Provenance & Attribution

All viral RNA-dependent RNA polymerase (RdRp) protein alignments and curated catalytic Motif A/B/C reference sets in `data/raw/` originate from the open-access **RdRp-scan** repository:

- **Repository:** https://github.com/JustineCharon/RdRp-scan
- **Pinned commit SHA:** `06b514d79c77d34b240bfab74f04ed42d89808f8` (2022-03-25)
- **Citation:** Charon, J., Buchmann, J. P., Sadiq, S., & Holmes, E. C. (2022). *RdRp-scan: A bioinformatic resource to identify and annotate divergent RNA viruses in metagenomic sequence data.* **Virus Evolution**, 8(2), veac082. https://doi.org/10.1093/ve/veac082

See `manifest.json` for exact source paths, SHA-256 checksums, sequence counts, duplicate-identifier counts, and terminal `X`-padding statistics across all 27 files.

## Generated Cohorts (`data/cohorts/`)

Produced deterministically by `scripts/00_fetch_rdrp_scan.py`:

- **`mixed_5groups_blind.fasta`** (`133` unique sequences): Blind cross-phylum pool combining *Birnaviridae* (dsRNA, C–A–B), *Permutotetraviridae* (+ssRNA, C–A–B), *Insthoviricetes* (-ssRNA), *Amarillovirales* (+ssRNA), and *Nidovirales* (+ssRNA).
- **`dark_5clusters_blind.fasta`** (`277` unique sequences): Blind metagenomic dark-matter pool combining 5 unclassified PalmDB 30%-identity clusters (`clstr_134`, `197`, `295`, `297`, `378`).
- **`decoy_calibration_pool.fasta`** (`72` sequences): Specificity benchmark combining `23` *Insthoviricetes* + `11` *Permutotetraviridae* + `8` *Birnaviridae* real RdRps with `15` reversed real RdRps and `15` amino-acid-composition-matched shuffled decoys (fixed seed `20261207`).
- **`*.dedup.msa.fasta`**: Duplicate-ID-sanitized versions of raw `.CLUSTALO` reference alignments (preserving terminal `X`s so `--trim-terminal-x` can be tested natively on them with `--eval-ref`).
