# Datasets and Provenance (`data/`)

All primary RdRp sequence datasets in `data/raw/` were retrieved from [`JustineCharon/RdRp-scan`](https://github.com/JustineCharon/RdRp-scan) at pinned commit **`06b514d79c77d34b240bfab74f04ed42d89808f8`** (2022-03-25), supplemented by 15 reviewed Swiss-Prot strictly non-*Riboviria* structural viral proteins downloaded from UniProtKB (`data/raw/uniprot_non_rdrp_viral_decoys.fasta`). Complete byte sizes, SHA-256 checksums, first-token collision audits, and terminal-`X` fractions are recorded in [`manifest.json`](manifest.json).

## Contents

- **`data/raw/`** (28 files):
  - 7 curated 40%-clustered order/family/dark-matter Clustal Omega alignments (`Profile_db_and_alignments/`)
  - 4 additional unclassified dark-matter clusters (`clstr_134`, `clstr_197`, `clstr_297`, `clstr_378`)
  - 3 complete *Orthornavirae* phylum alignments (`Duplornaviricota`, `Negarnaviricota`, `Kitrinoviricota`; 856 sequences total, zero dropped)
  - 13 curated Motif A/B/C reference FASTAs (`Motif_db/`)
  - `uniprot_non_rdrp_viral_decoys.fasta`: 15 reviewed UniProtKB/Swiss-Prot non-*Riboviria* viral structural proteins (herpesvirus glycoproteins, baculovirus fusion proteins, bacteriophage P22/T5/M13/fd capsids, bocaparvovirus VP1; 400–680 aa)
- **`data/cohorts/`**:
  - `*.sanitized_msa.fasta`: zero-loss header-sanitized alignments preserving 100% of records (`sanitize_fasta_id` strips UTF-8 BOMs and replaces whitespace/unsafe characters so none of the 49 first-token whitespace collisions are lost)
  - `*.masked_ref_msa.fasta`: identical terminal-`X`-masked reference alignments used as the common denominator for SQUINT vs. MAFFT benchmarking
  - `mixed_5groups_blind.fasta` ($N=135$): blind multi-group benchmark combining *Birnaviridae* (8), *Permutotetraviridae* (11), *Insthoviricetes* (25), *Amarillovirales* (44), and *Nidovirales* (47)
  - `dark_5clusters_blind.fasta` ($N=292$): blind pool of 5 unclassified dark-matter clusters (`clstr_134`, `197`, `295`, `297`, `378`)
  - `decoy_calibration_pool.fasta` ($N=88$, deterministic seed `20261207`): 44 real RdRps (*Birnaviridae* 8, *Permutotetraviridae* 11, *Insthoviricetes* 25) + 15 UniProt non-*Riboviria* structural viral proteins + 14 held-out reversed RdRps (*Amarillovirales*/*Nidovirales*, absent in forward orientation) + 15 composition-matched shuffled decoys.
