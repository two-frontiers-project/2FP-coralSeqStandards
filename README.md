# 2FP-coralSeqStandards

Analysis code for **"Assessing biases induced by DNA extraction and sequencing approach in reef holobiont metagenomics"**.

We extracted DNA from 45 fragments of five reef-associated hosts (*Acropora* sp., *Stylophora pistillata*, *Millepora dichotoma*, *Pocillopora favosa*, *Sclerophytum leptoclados*) with four commercial kits:
- QIAGEN DNeasy Blood & Tissue
- QIAGEN DNeasy PowerSoil
- QIAGEN AllPrep DNA/RNA Micro
- MolYsis Microbiome

We sequenced 135 extracts by shotgun metagenomics and 23 of them by 16S rRNA gene amplicon sequencing. This repository holds the R pipeline that turns the processed sequencing outputs into every figure and table in the paper.

## Quick start

```sh
git clone https://github.com/two-frontiers-project/2FP-coralSeqStandards.git
cd 2FP-coralSeqStandards
# download the processed data into data_packet/ (see "Data" below)
Rscript scripts/generate_figures.R
```

The run writes:
- every panel to `plots/`
- the publication figures and tables to `FIGURES_AND_TABLES/`:
  - `Figure_1.pdf` … `Figure_5.pdf`
  - `Table_1.csv`
  - `SUPPFIG1` … `SUPPFIG7`
  - `Supplementary_Table_1.xlsx` and `Supplementary_Table_2.xlsx`

The pipeline stops with an error on any missing input, failed join or unexpected count; nothing falls back silently. Final figures are assembled only from panels written in the same run.

**Requirements:** R ≥ 4.5 with ape, circlize, ComplexHeatmap, data.table, decontam, dendextend, dplyr, ggbeeswarm, ggnewscale, ggplot2, ggrepel, ggtree, ggtreeExtra, gridExtra, openxlsx, patchwork, permute, png, readxl, scales, stringr, tibble, tidyr, tidyverse and vegan.

## Data

Raw reads and processed data are available at [caldera.twofrontiers.org](http://caldera.twofrontiers.org) under Project ID **2FP-Coral1-Extraction-Comparison**. Upstream processing is described in the paper's Methods:
- read QC with Shi7
- XTree alignment to GTDB r232 and ReefGenomics
- assembly and binning with MAGUS
- GTDB-Tk classification
- QIIME 2/DADA2 for the 16S data

### Included in this repository

| File | Contents |
|---|---|
| `data_packet/metadata/sample_metadata.csv` | One row per DNA extract (160): library ID, host, kit, colony, fragment, extraction record and DNA yield. The only sample metadata used by the pipeline. |
| `data_packet/decontam/protected_genera.csv` | Marine, coral- and sponge-associated genera never removed as contaminants |
| `data_packet/decontam/manual_curation_references.csv` | Evidence (literature or genome record) for each manually curated genus |
| `data_packet/metadata/gram_type_rules.csv` | Rules assigning Gram type from GTDB lineage |

`sample_metadata.csv` columns:

| Column | Description |
|---|---|
| `library_id` | Extract ID; the final letter is the kit (A Blood & Tissue, B PowerSoil, C AllPrep, D MolYsis) |
| `tube_id` | Tube label |
| `host` | Host taxon |
| `kit` | Extraction kit |
| `colony_id`, `fragment_id` | Colony and fragment of origin. Every fragment was split into aliquots for the different kits. Blank where the fragment of origin is unknown; those libraries are left out of within-fragment tests. |
| `fragment_mass_g`, `crushed_mass_g` | Fragment mass before and after homogenisation |
| `input_mass_mg` | Homogenate mass extracted |
| `extraction_date`, `technician`, `elution_volume_ul` | Extraction record |
| `dna_conc_ng_ul`, `total_dna_ng`, `library_input_dna_ng` | DNA yield and library input |
| `note` | Free-text notes |

### Downloaded into `data_packet/`

```
data_packet/
  R1_read_counts.tsv                                     read pairs per library
  alignment/
    xtree_r232_2026/bacteria_merged.csv.gz               XTree alignments to GTDB r232
    xtree_r232_2026/euk_merged.csv.gz                    XTree alignments to coral and Symbiodiniaceae genomes
    xtree_r232_2026/rarefaction_xtree_r232_mincov_gt0.csv.gz   alignments of rarefaction subsamples
    mag_coral_symbiont_alignment.tsv                     MAG alignment to coral/Symbiodiniaceae genomes
  16S/gtdb_r232_reps_clean/genus_abundance_table.tsv     16S genus counts (with PCR negative controls)
  16S_vs_shotgun/sample_matching.csv                     16S sample to shotgun library matching
  assembly/                                              assembly statistics
  mags/                                                  CheckM, dereplication and GTDB-Tk outputs
  references/gtdb_r232/bac120_r232.tree.gz               GTDB r232 bacterial tree
  decontam/shotgun_removed_contaminant_rows_annotated.csv   manual curation calls per taxon
```

## Pipeline

`scripts/generate_figures.R` runs these steps in order:

| # | Script | Purpose |
|---|---|---|
| 1 | `run_decontam.R` | The only place contaminants are defined and removed. decontam (prevalence method, threshold 0.25) against extraction blanks (shotgun) and PCR negatives (16S), plus manual curation. Protected genera are never removed. |
| 2 | `figure_pipeline.R` | Shotgun and MAG panels (Figures 1, 4A/C/F and 5; Supplementary Figures 1-3 and 7A-D) |
| 3 | `plot_rarefaction.R` | Richness and bacterial reads against sequencing depth (Figure 2B) |
| 4 | `plot_euk_threshold_heatmaps.R` | Eukaryotic reference coverage at increasing thresholds (exploratory) |
| 5 | `plot_bacterial_reads_decontam.R` | Bacterial reads before and after decontamination (Figure 2A) |
| 6 | `build_16s_shotgun_comparison.R` | 16S vs shotgun genus tables across coverage cutoffs; checks the Jaccard-optimal cutoff |
| 7 | `plot_16s_*.R`, `build_16s_overlap_xlsx.R` | Figure 3 panels, Supplementary Figure 4, Jaccard workbook |
| 8 | `kit_comparisons.R` | Pairwise PERMANOVA, UpSet plots, abundance classes, pan-kit recovery (Figure 4B/D/E; Supplementary Figures 5, 6 and 7E) |
| 9 | `permanova_design.R` | Kit PERMANOVA permuted within matched fragments; multivariate dispersion |
| 10 | `decontam_sensitivity.R` | Key results with no decontamination, decontam only, and decontam plus high-confidence curation |
| 11 | `table1_design.R` | Table 1 |
| 12 | `build_main_figures.R`, `build_supp_figures.R` | Assemble the final figures |
| 13 | `build_abundance_workbook.R` | Supplementary Tables 1 and 2 |

Shared helpers:
- `config.R`: every analysis constant, including the shotgun detection cutoff `min_cov > 0.0005` (0.05% unique genomic coverage, the genus-level Jaccard optimum against 16S).
- `read_sample_metadata.R`: reads and validates `sample_metadata.csv`.
- `euk_refs.R`: coral vs algal references.
- `gram_type.R`: Gram type assignment.
- `mag_clusters.R`: keeps bacterial MAG clusters.
- `figure1_raw_data.R`: Figure 1 calculations.
- `figure_assembly.R`: figure layout.

## Citation

Please cite the paper (in submission). Questions: The Two Frontiers Project, [twofrontiers.org](https://twofrontiers.org).
