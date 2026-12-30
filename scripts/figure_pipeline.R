#!/usr/bin/env Rscript
# ============================================================
# Coral Metagenome Extraction Kit Comparison – Figure Generation
# Run from project root:
#   Rscript scripts/run_decontam.R   (once, or after data changes)
#   Rscript scripts/generate_figures.R
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(vegan)
  library(permute)
  library(ape)
  library(ggbeeswarm)
  library(ComplexHeatmap)
  library(circlize)
  library(ggtree)
  library(ggtreeExtra)
  library(scales)
  library(ggnewscale)
  library(patchwork)
  library(ggrepel)
  library(dendextend)
  library(grid)
  library(gridExtra)
  library(png)
})

# ============================================================
# PATHS
# ============================================================
data_dir <- "data_packet"
plot_dir <- "plots"
dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

# Analysis constants (single source of truth).
source("scripts/config.R")

save_gg <- function(fname, p, w = 7, h = 5) {
  path <- file.path(plot_dir, paste0(fname, ".pdf"))
  ggsave(path, p, width = w, height = h, device = cairo_pdf)
  # PNG copy for composite figure assembly (scripts/generate_fig_*.R).
  ggsave(file.path(plot_dir, paste0(fname, ".png")), p, width = w, height = h, dpi = 300)
  cat("  Saved:", fname, "\n")
}

read_raster_panel <- function(path, tag) {
  img <- png::readPNG(path, native = FALSE)
  g <- grid::rasterGrob(img, width = grid::unit(1, "npc"),
                        height = grid::unit(1, "npc"), interpolate = TRUE)
  grid::grobTree(g, grid::textGrob(tag, x = grid::unit(0.012, "npc"),
    y = grid::unit(0.985, "npc"), just = c("left", "top"),
    gp = grid::gpar(fontface = "bold", fontsize = 11)))
}

# ============================================================
# PALETTE & THEME
# ============================================================
kit_colors <- c(A = "#2C5F8A", B = "#5BA3D9", C = "#91C4E8", D = "#8C9DAD")

kit_order_full <- c("MolYsis Microbiome Kit", "QIAGEN AllPrep Micro DNA Kit",
                    "QIAGEN Blood & Tissue DNA Kit", "QIAGEN PowerSoil DNA Kit")
kit_short_map <- c(
  "MolYsis Microbiome Kit"        = "MolYsis",
  "QIAGEN AllPrep Micro DNA Kit"  = "AllPrep",
  "QIAGEN Blood & Tissue DNA Kit" = "Blood&Tissue",
  "QIAGEN PowerSoil DNA Kit"      = "PowerSoil"
)
kit_order <- unname(kit_short_map[kit_order_full])

kit_fill <- c(
  "MolYsis"      = "#E64B35",
  "AllPrep"      = "#4DBBD5",
  "Blood&Tissue" = "#00A087",
  "PowerSoil"    = "#7E6148"
)

species_shapes <- c(
  `Acropora sp.`        = 16,
  `Pocillopora favosa` = 17,
  `Sclerophytum leptoclados` = 15,
  `Millepora dichotoma`   = 18,
  `Stylophora pistillata` = 8
)

sp_short <- c(
  `Acropora sp.`        = "Acropora sp.",
  `Pocillopora favosa` = "Pocillopora favosa",
  `Sclerophytum leptoclados` = "Sclerophytum leptoclados",
  `Millepora dichotoma`   = "Millepora dichotoma",
  GALA                    = "Stylophora pistillata"
)

species_colors <- c(
  `Acropora sp.` = "#D95F02",
  `Pocillopora favosa` = "#7570B3",
  `Sclerophytum leptoclados` = "#1B9E77",
  `Millepora dichotoma`   = "#E7298A",
  `Stylophora pistillata` = "#66A61E"
)

kit_strip_short <- c(
  "MolYsis"      = "MolYsis",
  "AllPrep"      = "AllPrep",
  "Blood&Tissue" = "Blood&Tissue",
  "PowerSoil"    = "PowerSoil"
)

species_fill <- c(
  "Acropora sp."        = "#D95F02",
  "Stylophora pistillata" = "#66A61E",
  "Millepora dichotoma"   = "#1B9E77",
  "Pocillopora favosa" = "#7570B3",
  "Sclerophytum leptoclados" = "#E7298A"
)

species_order <- c("Acropora sp.", "Stylophora pistillata", "Millepora dichotoma",
                   "Pocillopora favosa", "Sclerophytum leptoclados")

org_colors <- c(algae = "#D95F02", bacteria = "#1B9E77", coral = "#7570B3")

phylum_pal <- c(
  Pseudomonadota  = "#E64B35", Bacillota       = "#4DBBD5",
  Actinomycetota  = "#00A087", Bacteroidota    = "#3C5488",
  Cyanobacteriota = "#F39B7F", Patescibacteriota = "#8491B4",
  Planctomycetota = "#91D1C2", Fusobacteriota  = "#DC0000",
  Deinococcota    = "#7E6148", Acidobacteriota = "#B09C85",
  Spirochaetota   = "#631879", Chlamydiota     = "#E377C2",
  Unclassified    = "#CCCCCC"
)

theme_tfp <- function(base_size = 12) {
  theme_classic(base_size = base_size) %+replace%
    theme(
      strip.background = element_rect(fill = "grey92", color = NA),
      strip.text       = element_text(face = "bold", size = rel(0.85)),
      legend.position  = "right",
      panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3)
    )
}

reorder_within <- function(x, by, within, sep = "___") {
  new_x <- paste(x, within, sep = sep)
  stats::reorder(new_x, by)
}
scale_y_reordered <- function(..., sep = "___") {
  reg <- paste0(sep, ".+$")
  scale_y_discrete(labels = function(x) gsub(reg, "", x), ...)
}

# ============================================================
# LOAD DATA
# ============================================================
cat("Loading data …\n")

source("scripts/read_sample_metadata.R")
meta <- tibble::as_tibble(read_sample_metadata()) %>%
  mutate(
    kit      = str_sub(loccode, -1),
    kit_full = factor(unname(kit_short_map[kit_full]), levels = kit_order),
    species  = factor(species, levels = species_order),
    sp_short = as.character(species)
  )

# DNA yield of every extract (Figure 1A; Table 1 averages the same 160 values).
dna_yield <- tibble::as_tibble(read_dna_yield()) %>%
  inner_join(meta %>% select(loccode, kit_full, species), by = "loccode") %>%
  select(loccode, kit_full, species, dna_conc_ng_ul, dna_input)
stopifnot(nrow(dna_yield) == nrow(meta), !anyDuplicated(dna_yield$loccode),
          !anyNA(dna_yield$dna_conc_ng_ul))
cat("  Loaded DNA yield metadata for", nrow(dna_yield), "extracts\n")

# Read counts (required): fixed project path.
read_counts_path <- file.path(data_dir, "R1_read_counts.tsv")
if (!file.exists(read_counts_path))
  stop("Read-count file not found at: ", read_counts_path)
cat("  Using read-count file:", read_counts_path, "\n")

reads_raw <- read_tsv(read_counts_path, col_names = c("filename", "count"), show_col_types = FALSE)
stopifnot(ncol(reads_raw) >= 2, !anyNA(reads_raw$count))

reads <- reads_raw %>%
  mutate(
    sample_id = str_remove(filename, "\\.R[12]\\.fa\\.gz$"),
    loccode   = str_extract(sample_id, "(?<=_)[A-Z][0-9]+[A-D](?=_)")
  ) %>%
  inner_join(meta, by = "loccode")

depth_by_sample <- reads %>%
  group_by(sample_id) %>%
  summarise(seq_depth = max(count, na.rm = TRUE), .groups = "drop")
depth_by_loc <- reads %>%
  group_by(loccode) %>%
  summarise(seq_depth = max(count, na.rm = TRUE), .groups = "drop")

# ---- New 2026 long-form alignment data (cached via RDS) ----
# Bacteria come from the decontaminated table written by scripts/run_decontam.R.
bac_dir <- file.path(data_dir, "alignment", "xtree_r232_2026")  # GTDB r232 bacteria + eukaryotes
rds_cache <- file.path(data_dir, "alignment", "xtree_r232_2026_decontam_cache.rds")
if (!file.exists(file.path(bac_dir, "bacteria_merged_decontam.csv")))
  stop("Run scripts/run_decontam.R first (bacteria_merged_decontam.csv missing)")

# Rebuild the cache if any input table or the code that reads it is newer.
src_files <- c(file.path(bac_dir, c("bacteria_merged_decontam.csv", "euk_merged.csv.gz")),
               "scripts/figure_pipeline.R", "scripts/read_sample_metadata.R",
               "data_packet/metadata/sample_metadata.csv")
stopifnot(all(file.exists(src_files)))
cache_ok <- file.exists(rds_cache) &&
  all(file.mtime(rds_cache) >= file.mtime(src_files))

if (cache_ok) {
  cat("  Loading cached alignment data …\n")
  .cache <- readRDS(rds_cache)
  bac_long <- .cache$bac_long
  euk_long <- .cache$euk_long
  rm(.cache)
} else {
  cat("  Loading bacteria_merged_decontam.csv (large file — will cache) …\n")
  bac_long <- data.table::fread(file.path(bac_dir, "bacteria_merged_decontam.csv"),
                                 showProgress = FALSE)
  bac_long[, sample_id_raw := sub("\\.cov$", "", sample)]
  bac_long[, pilot_large_filtered := stringr::str_detect(sample_id_raw, "^filtered_")]
  bac_long[, sample_id := sub("^filtered_", "", sample_id_raw)]
  bac_long[, loccode := stringr::str_extract(sample_id,
                          "(?<=_)[A-Z][0-9]+[A-D](?=_)")]

  cat("  Loading euk_merged.csv.gz …\n")
  euk_long <- data.table::fread(file.path(bac_dir, "euk_merged.csv.gz"),
                                 showProgress = FALSE)
  euk_long[, sample_id_raw := sub("\\.cov$", "", sample)]
  euk_long[, pilot_large_filtered := stringr::str_detect(sample_id_raw, "^filtered_")]
  euk_long[, sample_id := sub("^filtered_", "", sample_id_raw)]
  euk_long[, loccode := stringr::str_extract(sample_id,
                          "(?<=_)[A-Z][0-9]+[A-D](?=_)")]

  cat("  Saving RDS cache …\n")
  saveRDS(list(bac_long = bac_long, euk_long = euk_long), rds_cache)
}

# Normalize sample IDs consistently (cache-safe):
# strip .cov and any legacy filtered_ prefix, but keep an annotation flag.
bac_long[, sample_id_raw := sub("\\.cov$", "", sample)]
bac_long[, pilot_large_filtered := stringr::str_detect(sample_id_raw, "^filtered_")]
bac_long[, sample_id := sub("^filtered_", "", sample_id_raw)]
bac_long[, loccode := stringr::str_extract(sample_id, "(?<=_)[A-Z][0-9]+[A-D](?=_)")]

euk_long[, sample_id_raw := sub("\\.cov$", "", sample)]
euk_long[, pilot_large_filtered := stringr::str_detect(sample_id_raw, "^filtered_")]
euk_long[, sample_id := sub("^filtered_", "", sample_id_raw)]
euk_long[, loccode := stringr::str_extract(sample_id, "(?<=_)[A-Z][0-9]+[A-D](?=_)")]

# Reference taxonomy: GTDB r232 lineage columns of the alignment table itself.
gca_tax <- unique(bac_long[, .(reference = Reference, domain,
                               phylum = str_remove(phylum, "^p__"),
                               class = str_remove(class, "^c__"),
                               order = str_remove(order, "^o__"),
                               family = str_remove(family, "^f__"),
                               genus = str_remove(genus, "^g__"),
                               species = str_remove(species, "^s__"))])
if (anyDuplicated(gca_tax$reference)) stop("References with more than one lineage in bacteria_merged_decontam.csv")
gca_tax <- as_tibble(gca_tax) %>%
  mutate(
    across(c(phylum, class, order, family, genus, species), ~ replace_na(., "")),
    phylum = if_else(phylum == "", "Unclassified", phylum),
    genus  = if_else(genus  == "", "Unclassified", genus)
  )
cat("  Reference taxonomy (GTDB r232):", nrow(gca_tax), "references\n")

# GTDB r232 bac120 tree for placing alignment references (tips RS_GCF_/GB_GCA_).
gtdb_r232_tree <- read.tree(gzfile(file.path(data_dir, "references", "gtdb_r232", "bac120_r232.tree.gz")))

# Classify euk references (scripts/euk_refs.R; stops on unknown references)
source("scripts/euk_refs.R")
stopifnot(all(euk_long$dataset == "baseline_euk_taxonomy_covs"))
euk_long[, euk_class := euk_class_of(Reference)]

cat("  Euk classification: ",
    sum(euk_long$euk_class == "coral"), "coral rows, ",
    sum(euk_long$euk_class == "algae"), "algae rows\n")

# Split by dataset and apply min_cov presence/absence gate
cat("  Applying min_cov >", MIN_COV_THRESHOLD, "presence filter …\n")

bac_base_raw <- bac_long[dataset == "baseline_bac_taxonomy_covs"]
euk_base_raw <- euk_long[dataset == "baseline_euk_taxonomy_covs"]

cat("  PRE-filter — baseline bac:", nrow(bac_base_raw), "rows,",
    uniqueN(bac_base_raw$Reference), "refs\n")

bac_base <- bac_base_raw[min_cov > MIN_COV_THRESHOLD]
euk_base <- euk_base_raw[min_cov > MIN_COV_THRESHOLD]

cat("  POST-filter — baseline bac:", nrow(bac_base), "rows,",
    uniqueN(bac_base$sample_id), "samples,",
    uniqueN(bac_base$Reference), "refs\n")
cat("  POST-filter — baseline euk:", nrow(euk_base), "rows,",
    uniqueN(euk_base$sample_id), "samples,",
    uniqueN(euk_base$Reference), "refs\n")

# Build sample annotation from unfiltered baseline bacteria (all samples)
ann <- tibble(sample_id = sort(unique(bac_base_raw$sample_id))) %>%
  mutate(loccode = str_extract(sample_id, "(?<=_)[A-Z][0-9]+[A-D](?=_)")) %>%
  inner_join(meta, by = "loccode")
cat("  Matched", nrow(ann), "samples to metadata\n")

# --- Build wide Coverage_est matrices (for backward compat with diversity etc.) ---
# Baseline bacteria: ref × sample matrix of Coverage_est
bac_wide <- bac_base[sample_id %in% ann$sample_id,
                      .(Reference, sample_id, Coverage_est)]
bac_wide <- data.table::dcast(bac_wide, Reference ~ sample_id,
                               value.var = "Coverage_est", fill = 0)
base_bac_mat <- as.matrix(bac_wide[, -1])
rownames(base_bac_mat) <- bac_wide$Reference


base_bac <- base_bac_mat

asm_post <- read_tsv(
  file.path(data_dir, "assembly", "assembly_stats_postfiltering.tsv"),
  show_col_types = FALSE
) %>%
  mutate(loccode = str_extract(sample, "(?<=_)[A-Z][0-9]+[A-D](?=_)")) %>%
  inner_join(meta, by = "loccode")

asm_pre <- read_tsv(
  file.path(data_dir, "assembly", "assembly_stats_prefiltering.tsv"),
  show_col_types = FALSE
) %>%
  mutate(loccode = str_extract(sample, "(?<=_)[A-Z][0-9]+[A-D](?=_)")) %>%
  inner_join(meta, by = "loccode")

load_checks <- function(path, src) {
  read_tsv(
    path,
    col_names = c("sample_bin","bin","completeness","contamination","strain_het","score"),
    show_col_types = FALSE
  ) %>%
    mutate(
      source    = src,
      sample_id = str_remove(sample_bin, "_[0-9]+\\.[0-9]+$"),
      loccode   = str_extract(sample_id, "(?<=_)[A-Z][0-9]+[A-D](?=_)")
    ) %>%
    inner_join(meta, by = "loccode")
}

mags_post <- load_checks(file.path(data_dir, "mags", "checks_postfiltering.tsv"), "filtered")
mags_pre  <- load_checks(file.path(data_dir, "mags", "checks_prefiltering.tsv"),  "baseline")
mags_co   <- load_checks(file.path(data_dir, "mags", "checks_coassembly.tsv"),    "coassembly")
all_mags  <- bind_rows(mags_post, mags_pre, mags_co) %>%
  mutate(
    # MIMAG draft-quality thresholds (Bowers et al., 2017):
    # High-quality draft: completeness >= 90 and contamination <= 5
    # Medium-quality draft: completeness >= 50 and contamination <= 10
    quality = case_when(
      completeness >= 90 & contamination <= 5  ~ "High",
      completeness >= 50 & contamination <= 10 ~ "Medium",
      TRUE ~ "Low"
    ),
    quality = factor(quality, levels = c("High", "Medium", "Low"))
  )

derep_clus <- read_tsv(
  file.path(data_dir, "mags", "dereplication", "clus.tsv"), show_col_types = FALSE
)
derep_map <- read_tsv(
  file.path(data_dir, "mags", "dereplication", "map_input_to_reps.tsv"),
  col_names = c("input_mag","representative","dist_to_rep","next_nearest_rep","dist_to_next"),
  show_col_types = FALSE
) %>%
  mutate(
    source  = str_extract(input_mag, "^[^-]+(?=--)"),
    loccode = str_extract(input_mag, "(?<=_)[A-Z][0-9]+[A-D](?=_)")
  ) %>%
  inner_join(meta, by = "loccode")

gtdbtk <- bind_rows(
  read_tsv(file.path(data_dir, "mags", "gtdbtk.bac120.summary.tsv"), show_col_types = FALSE),
  read_tsv(file.path(data_dir, "mags", "gtdbtk.ar53.summary.tsv"),   show_col_types = FALSE)
) %>%
  mutate(
    gtdb_phylum = case_when(
      str_starts(classification, "Unclassified") | is.na(classification) ~ "Unclassified",
      TRUE ~ str_extract(classification, "(?<=p__)[^;]+")
    ),
    gtdb_species = case_when(
      str_starts(classification, "Unclassified") | is.na(classification) ~ NA_character_,
      TRUE ~ str_extract(classification, "(?<=s__)[^;]*")
    ),
    gtdb_phylum  = if_else(is.na(gtdb_phylum)  | gtdb_phylum  == "", "Unclassified", gtdb_phylum),
    gtdb_species = if_else(is.na(gtdb_species)  | gtdb_species == "", NA_character_, gtdb_species)
  )

# Keep only bacterial MAG clusters (scripts/mag_clusters.R): clusters GTDB-Tk
# could not classify (no bacterial/archaeal marker genes) are host-derived bins.
source("scripts/mag_clusters.R")
mag_clusters <- mag_cluster_table(data_dir)
bac_inputs <- mag_clusters[bacterial == TRUE, input_mag]
n_before <- c(nrow(mags_post), nrow(all_mags), n_distinct(derep_map$representative))
mags_post <- mags_post %>% filter(paste0("filtered--", sample_bin) %in% bac_inputs)
all_mags  <- all_mags %>% filter(paste0(source, "--", sample_bin) %in% bac_inputs)
derep_map <- derep_map %>% filter(input_mag %in% bac_inputs)
gtdbtk    <- gtdbtk %>% filter(user_genome %in% mag_clusters[bacterial == TRUE, representative])
cat("  Bacterial MAG clusters kept:", n_distinct(derep_map$representative), "of", n_before[3],
    "| post-filter bins kept:", nrow(mags_post), "of", n_before[1], "\n")

cat("Data loaded.\n")

# ============================================================
# CONTAMINANTS
# Removed upstream by scripts/run_decontam.R; bac_long is already decontaminated.
# ============================================================

# Copy before the global prevalence filter; the Figure 4 heatmap applies its
# own host x kit prevalence rule to this.
bac_base_noprev <- data.table::copy(bac_base)

# ============================================================
# TAXON PREVALENCE FILTER (no explicit contaminant blacklist)
# ============================================================
taxa_prev <- bac_base[
  , .(n_samples = uniqueN(sample_id)),
  by = .(species, Reference)
]
keep_taxa <- taxa_prev[n_samples >= MIN_TAXA_SAMPLE_PREVALENCE]
keep_species <- unique(keep_taxa$species)
keep_refs <- unique(keep_taxa$Reference)

cat("  Applying taxa prevalence filter: keep taxa in >=", MIN_TAXA_SAMPLE_PREVALENCE,
    "samples (", length(keep_species), "species)\n")

# Filter wide matrices by retained references
base_bac <- base_bac[rownames(base_bac) %in% keep_refs, , drop = FALSE]

# Filter long-form bacteria tables by retained species
bac_base <- bac_base[species %chin% keep_species]
# Unfiltered baseline (no min_cov, no prevalence filter) for the panels that are
# meant to show every detection: Supp Fig 3 sweep and the all-coverage tables.
bac_base_unfiltered <- data.table::copy(bac_base_raw)
bac_base_raw <- bac_base_raw[species %chin% keep_species]
bac_long <- bac_long[species %chin% keep_species]

# ============================================================
# DERIVED DATA — 3-way RA from Coverage_est
# ============================================================
cat("Computing derived metrics …\n")

# --- 3-way RA: bacteria / coral / algae per sample (baseline) ---
# Sum Coverage_est per sample for each organism class
bac_per_samp <- bac_base[sample_id %in% ann$sample_id,
                          .(cov_bac = sum(Coverage_est, na.rm = TRUE)),
                          by = sample_id]

euk_per_samp <- euk_base[sample_id %in% ann$sample_id,
                          .(cov = sum(Coverage_est, na.rm = TRUE)),
                          by = .(sample_id, euk_class)]
euk_wide_samp <- data.table::dcast(euk_per_samp, sample_id ~ euk_class,
                                    value.var = "cov", fill = 0)
# Ensure columns exist
for (col in c("coral", "algae", "other_euk"))
  if (!col %in% names(euk_wide_samp)) euk_wide_samp[, (col) := 0]

org_3way <- merge(bac_per_samp, euk_wide_samp, by = "sample_id", all.x = TRUE)
org_3way[is.na(coral), coral := 0]
org_3way[is.na(algae), algae := 0]
org_3way[is.na(other_euk), other_euk := 0]
org_3way[, total_3way := cov_bac + coral + algae]
org_3way[, ra_bac   := cov_bac / total_3way]
org_3way[, ra_coral := coral   / total_3way]
org_3way[, ra_algae := algae   / total_3way]
org_3way <- as_tibble(org_3way) %>%
  mutate(loccode = str_extract(sample_id, "(?<=_)[A-Z][0-9]+[A-D](?=_)")) %>%
  inner_join(meta, by = "loccode")

# Also get read counts per category
bac_reads <- bac_base[sample_id %in% ann$sample_id,
                       .(reads_bac = sum(Num_reads_est, na.rm = TRUE)),
                       by = sample_id]
euk_reads <- euk_base[sample_id %in% ann$sample_id,
                       .(reads = sum(Num_reads_est, na.rm = TRUE)),
                       by = .(sample_id, euk_class)]
euk_reads_w <- data.table::dcast(euk_reads, sample_id ~ euk_class,
                                  value.var = "reads", fill = 0)
for (col in c("coral", "algae", "other_euk"))
  if (!col %in% names(euk_reads_w)) euk_reads_w[, (col) := 0]
setnames(euk_reads_w, c("coral", "algae", "other_euk"),
         c("reads_coral", "reads_algae", "reads_other_euk"))

org_reads <- merge(bac_reads, euk_reads_w, by = "sample_id", all.x = TRUE)
org_reads[is.na(reads_coral), reads_coral := 0]
org_reads[is.na(reads_algae), reads_algae := 0]
org_reads[is.na(reads_other_euk), reads_other_euk := 0]
org_reads <- as_tibble(org_reads) %>%
  mutate(loccode = str_extract(sample_id, "(?<=_)[A-Z][0-9]+[A-D](?=_)")) %>%
  inner_join(meta, by = "loccode")

cat("  3-way RA (min_cov filtered) for", nrow(org_3way), "samples\n")
cat("  Median RA — bac:", round(median(org_3way$ra_bac, na.rm=TRUE), 4),
    " coral:", round(median(org_3way$ra_coral, na.rm=TRUE), 4),
    " algae:", round(median(org_3way$ra_algae, na.rm=TRUE), 4), "\n")

# --- 3-way RA from ALL coverages (no min_cov filter) ---
bac_per_samp_all <- bac_base_unfiltered[sample_id %in% ann$sample_id,
                                   .(cov_bac = sum(Coverage_est, na.rm = TRUE)),
                                   by = sample_id]
euk_per_samp_all <- euk_base_raw[sample_id %in% ann$sample_id,
                                   .(cov = sum(Coverage_est, na.rm = TRUE)),
                                   by = .(sample_id, euk_class)]
euk_wide_all <- data.table::dcast(euk_per_samp_all, sample_id ~ euk_class,
                                   value.var = "cov", fill = 0)
for (col in c("coral", "algae", "other_euk"))
  if (!col %in% names(euk_wide_all)) euk_wide_all[, (col) := 0]

org_3way_all <- merge(bac_per_samp_all, euk_wide_all, by = "sample_id", all.x = TRUE)
org_3way_all[is.na(coral), coral := 0]
org_3way_all[is.na(algae), algae := 0]
org_3way_all[is.na(other_euk), other_euk := 0]
org_3way_all[, total_3way := cov_bac + coral + algae]
org_3way_all[, ra_bac   := cov_bac / total_3way]
org_3way_all[, ra_coral := coral   / total_3way]
org_3way_all[, ra_algae := algae   / total_3way]
org_3way_all <- as_tibble(org_3way_all) %>%
  mutate(loccode = str_extract(sample_id, "(?<=_)[A-Z][0-9]+[A-D](?=_)")) %>%
  inner_join(meta, by = "loccode")

bac_reads_all <- bac_base_unfiltered[sample_id %in% ann$sample_id,
                                .(reads_bac = sum(Num_reads_est, na.rm = TRUE)),
                                by = sample_id]
euk_reads_all <- euk_base_raw[sample_id %in% ann$sample_id,
                                .(reads = sum(Num_reads_est, na.rm = TRUE)),
                                by = .(sample_id, euk_class)]
euk_reads_w_all <- data.table::dcast(euk_reads_all, sample_id ~ euk_class,
                                      value.var = "reads", fill = 0)
for (col in c("coral", "algae", "other_euk"))
  if (!col %in% names(euk_reads_w_all)) euk_reads_w_all[, (col) := 0]
setnames(euk_reads_w_all, c("coral", "algae", "other_euk"),
         c("reads_coral", "reads_algae", "reads_other_euk"))

org_reads_all <- merge(bac_reads_all, euk_reads_w_all, by = "sample_id", all.x = TRUE)
org_reads_all[is.na(reads_coral), reads_coral := 0]
org_reads_all[is.na(reads_algae), reads_algae := 0]
org_reads_all[is.na(reads_other_euk), reads_other_euk := 0]
org_reads_all <- as_tibble(org_reads_all) %>%
  mutate(loccode = str_extract(sample_id, "(?<=_)[A-Z][0-9]+[A-D](?=_)")) %>%
  inner_join(meta, by = "loccode")

cat("  3-way RA (all coverages) for", nrow(org_3way_all), "samples\n")
cat("  Median RA — bac:", round(median(org_3way_all$ra_bac, na.rm=TRUE), 4),
    " coral:", round(median(org_3way_all$ra_coral, na.rm=TRUE), 4),
    " algae:", round(median(org_3way_all$ra_algae, na.rm=TRUE), 4), "\n")

# --- Diversity metrics (from baseline bacteria Coverage_est) ---
bac_t    <- t(base_bac)
richness <- rowSums(bac_t > 0)
shannon  <- diversity(bac_t, index = "shannon")

div_df <- tibble(sample_id = names(richness), richness, shannon) %>%
  mutate(loccode = str_extract(sample_id, "(?<=_)[A-Z][0-9]+[A-D](?=_)")) %>%
  inner_join(meta, by = "loccode")

# Figure 4 uses the pooled genus-level Jaccard optimum against 16S and one
# library per extract (the six re-sequenced repeat libraries are dropped). The
# global MIN_COV_THRESHOLD remains in force for the other panels.
stopifnot(sum(is_repeat_library(unique(bac_base_raw$sample_id))) == 6L)
bac_opt <- bac_base_raw[
  sample_id %in% ann$sample_id & !is_repeat_library(sample_id) & min_cov > JACCARD_OPTIMAL_CUTOFF
]
opt_wide <- data.table::dcast(
  bac_opt[, .(Reference, sample_id, Coverage_est)],
  Reference ~ sample_id, value.var = "Coverage_est", fill = 0
)
opt_mat <- as.matrix(opt_wide[, -1, drop = FALSE])
rownames(opt_mat) <- opt_wide$Reference
stopifnot(nrow(opt_mat) > 0)
opt_richness <- rowSums(t(opt_mat) > 0)
div_opt_df <- tibble(sample_id = names(opt_richness), richness = as.numeric(opt_richness)) %>%
  mutate(loccode = str_extract(sample_id, "(?<=_)[A-Z][0-9]+[A-D](?=_)")) %>%
  inner_join(meta, by = "loccode")

# Drop empty samples before distances
has_bac <- rowSums(bac_t) > 0
bac_t_nz <- bac_t[has_bac, ]
if (sum(!has_bac) > 0)
  cat("  Dropped", sum(!has_bac), "samples with zero bacterial coverage\n")

bac_hell  <- decostand(bac_t_nz, method = "hellinger")
bray_dist <- vegdist(bac_hell, method = "bray")

pcoa_res <- cmdscale(bray_dist, k = 2, eig = TRUE)
pcoa_var <- pcoa_res$eig[1:2] / sum(pcoa_res$eig[pcoa_res$eig > 0]) * 100

pcoa_df <- tibble(
  sample_id = rownames(pcoa_res$points),
  PC1 = pcoa_res$points[, 1],
  PC2 = pcoa_res$points[, 2]
) %>%
  mutate(loccode = str_extract(sample_id, "(?<=_)[A-Z][0-9]+[A-D](?=_)")) %>%
  inner_join(meta, by = "loccode")

perm_meta <- ann %>%
  filter(sample_id %in% labels(bray_dist)) %>%
  arrange(match(sample_id, labels(bray_dist)))

set.seed(42)
perm_res <- adonis2(bray_dist ~ kit + species, data = perm_meta, permutations = 999)

# ---------- PERMANOVA across all taxonomic ranks ----------
tax_ranks <- c("species", "genus", "family", "order", "class", "phylum")

# Map GCA references to each rank
ref_tax_map <- gca_tax %>%
  select(reference, phylum, class, order, family, genus, species) %>%
  mutate(across(everything(), ~ replace_na(., "Unclassified")))

# Helper: aggregate abundance matrix to a given rank
aggregate_to_rank <- function(bac_mat, rank) {
  if (rank == "species") return(bac_mat)
  mapping <- ref_tax_map %>%
    filter(reference %in% rownames(bac_mat)) %>%
    select(reference, taxon = !!sym(rank))
  agg <- bac_mat[mapping$reference, , drop = FALSE]
  rownames(agg) <- mapping$taxon
  # Sum rows with the same taxon name
  taxa <- unique(mapping$taxon)
  agg_mat <- do.call(rbind, lapply(taxa, function(tx) {
    rows <- which(mapping$taxon == tx)
    if (length(rows) == 1) return(agg[rows, , drop = FALSE])
    colSums(agg[rows, , drop = FALSE])
  }))
  rownames(agg_mat) <- taxa
  agg_mat
}

# Run PERMANOVA at every rank: global (kit + species) + per-species (kit)
all_rank_perm <- map_dfr(tax_ranks, function(rank) {
  agg <- aggregate_to_rank(base_bac, rank)
  agg_t <- t(agg)
  keep <- rowSums(agg_t) > 0
  agg_t <- agg_t[keep, ]
  agg_hell <- decostand(agg_t, method = "hellinger")
  d <- vegdist(agg_hell, method = "bray")

  pmeta <- ann %>%
    filter(sample_id %in% labels(d)) %>%
    arrange(match(sample_id, labels(d)))

  set.seed(42)
  global <- adonis2(d ~ kit + species, data = pmeta, permutations = 999)
  global_df <- tibble(
    rank      = rank,
    coral_sp  = "Global",
    term      = c("kit", "species"),
    R2        = global$R2[1:2],
    F_stat    = global$F[1:2],
    p         = global$`Pr(>F)`[1:2]
  )

  per_sp <- pmeta %>%
    group_by(species) %>%
    group_split() %>%
    map_dfr(function(sp_df) {
      sp_samps <- sp_df$sample_id
      sp_d <- as.dist(as.matrix(d)[sp_samps, sp_samps])
      if (length(sp_samps) < 4 || length(unique(sp_df$kit)) < 2)
        return(tibble(coral_sp = as.character(sp_df$species[1]),
                      term = "kit", R2 = NA_real_,
                      F_stat = NA_real_, p = NA_real_))
      res <- adonis2(sp_d ~ kit, data = sp_df, permutations = 999)
      tibble(coral_sp = as.character(sp_df$species[1]),
             term     = "kit",
             R2       = res$R2[1],
             F_stat   = res$F[1],
             p        = res$`Pr(>F)`[1])
    }) %>%
    mutate(rank = rank)

  bind_rows(global_df, per_sp)
})

cat("  PERMANOVA across taxonomic ranks:\n")
all_rank_perm %>%
  mutate(across(c(R2, F_stat), ~round(., 3)), p = round(p, 4)) %>%
  print(n = 50)

# Keep species-level per-species results as sp_perm for PCoA annotation
sp_perm <- all_rank_perm %>%
  filter(rank == "species", coral_sp != "Global") %>%
  rename(species = coral_sp) %>%
  mutate(species = factor(species, levels = species_order))

# Same for baseline euk
euk_base_wide <- data.table::dcast(
  euk_base[sample_id %in% ann$sample_id, .(Reference, sample_id, Coverage_est)],
  Reference ~ sample_id, value.var = "Coverage_est", fill = 0)
base_euk <- as.matrix(euk_base_wide[, -1])
rownames(base_euk) <- euk_base_wide$Reference

# Figure 4 uses a stricter eukaryotic genomic-coverage threshold than the
# bacterial panels. Host and algal references must cover >10% of their unique
# genomic regions; bacterial references retain the Figure 4 bacterial filter.
euk_10_wide <- data.table::dcast(
  euk_base_raw[sample_id %in% ann$sample_id & min_cov > 0.10,
               .(Reference, sample_id, Coverage_est)],
  Reference ~ sample_id, value.var = "Coverage_est", fill = 0)
euk_10 <- if (nrow(euk_10_wide) > 0) as.matrix(euk_10_wide[, -1]) else
  matrix(0, nrow = 0, ncol = length(ann$sample_id),
         dimnames = list(character(), ann$sample_id))
if (nrow(euk_10_wide) > 0) rownames(euk_10) <- euk_10_wide$Reference
# Retain every sample in Figure 4; samples without a >10% eukaryotic hit have
# zero host/algal signal rather than being removed from the bacterial panel.
missing_euk_samples <- setdiff(ann$sample_id, colnames(euk_10))
if (length(missing_euk_samples) > 0) {
  euk_10 <- cbind(euk_10,
                  matrix(0, nrow = nrow(euk_10), ncol = length(missing_euk_samples),
                         dimnames = list(rownames(euk_10), missing_euk_samples)))
}
euk_10 <- euk_10[, ann$sample_id, drop = FALSE]
cat("  Figure 4 eukaryotic references at min_cov > 10%:", nrow(euk_10), "\n")

# --- Presence/absence sensitivity across 3 coverage metrics ---
cov_cutoffs <- c(0, 0.001, 0.005, 0.01, 0.05, 0.1)
cov_metrics <- c("Proportion_covered", "Unique_proportion_covered", "Adamantium_prop")

pa_sens <- map_dfr(cov_metrics, function(met) {
  map_dfr(cov_cutoffs, function(cutoff) {
    bac_base_unfiltered[sample_id %in% ann$sample_id,
             .(n_detected = sum(get(met) > cutoff, na.rm = TRUE)),
             by = sample_id] %>%
      mutate(metric = met, cutoff = cutoff)
  })
}) %>%
  as_tibble() %>%
  mutate(
    loccode = str_extract(sample_id, "(?<=_)[A-Z][0-9]+[A-D](?=_)"),
    metric_label = case_when(
      metric == "Proportion_covered"        ~ "Genome Coverage",
      metric == "Unique_proportion_covered"  ~ "Unique regions",
      metric == "Adamantium_prop"            ~ "Hyper-unique (Adamantium)"
    ),
    cutoff_label = paste0(">", cutoff * 100, "%")
  ) %>%
  inner_join(meta, by = "loccode")

cat("  Presence/absence sensitivity: ", nrow(pa_sens), "rows across",
    length(cov_metrics), "metrics and", length(cov_cutoffs), "cutoffs\n")
# Console: share of samples left with no detectable bacteria, as quoted in the
# Results for the stringent unique-coverage cutoffs.
cat("  Samples with zero detected bacteria (Unique regions metric):\n")
print(pa_sens %>% filter(metric == "Unique_proportion_covered") %>%
        group_by(cutoff_label) %>%
        summarise(n_samples = n(), pct_zero = round(100 * mean(n_detected == 0), 1),
                  .groups = "drop"))

cat("Derived data ready.\n")


# ======================================================================
# FIGURE 1 — Reference-Based Profiles (8 panels)
# ======================================================================
cat("Figure 1 panels …\n")

source("scripts/figure1_raw_data.R")
figure1_data <- read_figure1_data()
write_figure1_text(figure1_data)
figure1_annotation <- function(x) {
  as_tibble(x) %>% mutate(
    kit_full = factor(unname(kit_short_map[kit_full]), levels = kit_order),
    species = factor(species, levels = species_order))
}
fig1_main <- figure1_annotation(figure1_data$raw)
fig1_decontam <- figure1_annotation(figure1_data$decontam)
dna_yield <- figure1_annotation(figure1_data$yield)
# ---- 01a  Stacked barplot: 3-way RA per sample (baseline) ----
all_combos <- expand.grid(species = levels(meta$species),
                          kit_full = levels(meta$kit_full),
                          stringsAsFactors = FALSE) %>% as_tibble()

ra_bar_df <- fig1_main %>%
  arrange(species, kit_full, sample_id) %>%
  mutate(sample_label = factor(sample_id, levels = unique(sample_id)))

sample_levels_main <- fig1_main %>%
  arrange(species, kit_full, sample_id) %>%
  pull(sample_id) %>%
  unique()

# Find combos with no data
present_combos <- ra_bar_df %>% distinct(species, kit_full)
nd_combos <- anti_join(all_combos, present_combos, by = c("species", "kit_full")) %>%
  mutate(species = factor(species, levels = levels(meta$species)),
         kit_full = factor(kit_full, levels = levels(meta$kit_full)),
         sample_label = paste0("nd_", species, "_", kit_full),
         is_nd = TRUE)
sample_levels_shared <- c(sample_levels_main, unique(nd_combos$sample_label))

ra_bar_long <- ra_bar_df %>%
  select(sample_label, kit_full, species, bacteria = ra_bac,
         coral = ra_coral, algae = ra_algae) %>%
  pivot_longer(c(bacteria, coral, algae),
               names_to = "organism", values_to = "ra") %>%
  mutate(organism = factor(organism, levels = c("coral", "algae", "bacteria")),
         is_nd = FALSE)

# Add n.d. placeholder rows
nd_long <- nd_combos %>%
  crossing(organism = factor(c("coral", "algae", "bacteria"),
                             levels = c("coral", "algae", "bacteria"))) %>%
  mutate(ra = 0)
ra_bar_long <- bind_rows(ra_bar_long, nd_long) %>%
  mutate(sample_label = factor(sample_label, levels = sample_levels_shared))

# n.d. label positions (midpoint of empty panels)
nd_labels <- nd_combos %>%
  select(sample_label, kit_full, species) %>%
  mutate(y_pos = 0.5)

p01a <- ggplot(ra_bar_long, aes(x = sample_label, y = ra, fill = organism)) +
  geom_col(width = 1) +
  geom_text(data = nd_labels, inherit.aes = FALSE,
            aes(x = sample_label, y = y_pos, label = "n.d."),
            size = 2, color = "grey50", fontface = "italic") +
  scale_fill_manual(values = org_colors) +
  scale_y_continuous(labels = percent_format()) +
  facet_grid(~ species + kit_full, scales = "free_x", space = "free_x",
             labeller = labeller(kit_full = as_labeller(kit_strip_short))) +
  labs(x = NULL, y = "Relative abundance", fill = "Organism") +
  theme_tfp() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        strip.text  = element_text(size = 5),
        panel.spacing.x = unit(0.5, "mm"))
save_gg("01a_fig1_stacked_ra", p01a, w = 18, h = 2.5)

# ---- 01b  Stacked barplot: Read counts per sample ----
rc_bar_df <- fig1_main %>%
  arrange(species, kit_full, sample_id) %>%
  mutate(sample_label = factor(sample_id, levels = unique(sample_id)))

rc_bar_long <- rc_bar_df %>%
  select(sample_label, kit_full, species, bacteria = reads_bac,
         coral = reads_coral, algae = reads_algae) %>%
  pivot_longer(c(bacteria, coral, algae),
               names_to = "organism", values_to = "reads") %>%
  mutate(organism = factor(organism, levels = c("coral", "algae", "bacteria")),
         is_nd = FALSE)

# Add same n.d. placeholders for reads
nd_reads <- nd_combos %>%
  crossing(organism = factor(c("coral", "algae", "bacteria"),
                             levels = c("coral", "algae", "bacteria"))) %>%
  mutate(reads = 0)
rc_bar_long <- bind_rows(rc_bar_long, nd_reads) %>%
  mutate(sample_label = factor(sample_label, levels = sample_levels_shared))

# n.d. label positions for reads (use max reads / 2 for centering)
nd_labels_rc <- nd_combos %>%
  select(sample_label, kit_full, species) %>%
  mutate(y_pos = max(rc_bar_df$reads_bac + rc_bar_df$reads_coral +
                     rc_bar_df$reads_algae, na.rm = TRUE) * 0.3)

p01b <- ggplot(rc_bar_long, aes(x = sample_label, y = reads, fill = organism)) +
  geom_col(width = 1) +
  geom_text(data = nd_labels_rc, inherit.aes = FALSE,
            aes(x = sample_label, y = y_pos, label = "n.d."),
            size = 2, color = "grey50", fontface = "italic") +
  scale_fill_manual(values = org_colors) +
  scale_y_continuous(labels = label_comma()) +
  facet_grid(~ species + kit_full, scales = "free_x", space = "free_x",
             labeller = labeller(kit_full = as_labeller(kit_strip_short))) +
  labs(x = NULL, y = "Aligned reads", fill = "Organism") +
  theme_tfp() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        strip.text  = element_blank(),
        panel.spacing.x = unit(0.5, "mm"))
save_gg("01b_fig1_stacked_reads", p01b, w = 18, h = 2.5)

p01 <- p01a / p01b + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
save_gg("01_fig1_organism_bars", p01, w = 18, h = 5)

plot_figure1_vertical <- function(org_reads, org_3way, output_name) {
# ---- 01e  Vertical version: samples down the page, one panel per coral species ----
# Kit tile column | relative abundance | aligned reads; species labels horizontal.
vert_levels <- org_reads %>% arrange(species, kit_full, sample_id) %>% pull(sample_id)
vert_long <- function(df, value_cols, value_name) {
  df %>%
    select(sample_id, kit_full, species, all_of(value_cols)) %>%  # renames to organisms
    pivot_longer(all_of(names(value_cols)), names_to = "organism", values_to = value_name) %>%
    mutate(organism = factor(organism, levels = c("coral", "algae", "bacteria")),
           sample_id = factor(sample_id, levels = vert_levels))
}
vert_ra <- vert_long(org_3way, c(bacteria = "ra_bac", coral = "ra_coral", algae = "ra_algae"), "ra")
vert_rc <- vert_long(org_reads, c(bacteria = "reads_bac", coral = "reads_coral", algae = "reads_algae"), "reads")
vert_theme <- theme_tfp(base_size = 9) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        panel.spacing.y = unit(1, "mm"), panel.grid.major.y = element_blank(),
        strip.text.y.right = element_blank())
vert_facet <- facet_grid(species ~ ., scales = "free_y", space = "free_y")
vert_kits <- vert_ra %>% distinct(sample_id, kit_full, species)
# One label per kit block, at its middle sample; white text on the darker fills.
vert_kit_labels <- vert_kits %>%
  arrange(sample_id) %>%
  group_by(species, kit_full) %>%
  summarise(sample_id = sample_id[ceiling(n() / 2)], .groups = "drop") %>%
  mutate(text_col = if_else(kit_full == "AllPrep", "black", "white"),
         label = if_else(kit_full == "Blood&Tissue", "Blood &\nTissue", as.character(kit_full)))
p01_kit <- ggplot(vert_kits, aes(x = "Kit", y = sample_id, fill = kit_full)) +
  geom_tile(width = 1) +
  geom_text(data = vert_kit_labels, aes(label = label, color = text_col), lineheight = .85,
            size = 1.9, fontface = "bold") +
  vert_facet +
  scale_y_discrete(limits = rev) + scale_x_discrete(expand = c(0, 0)) +
  scale_fill_manual(values = kit_fill, guide = "none") +
  scale_color_identity() +
  labs(x = NULL, y = NULL) + vert_theme
p01a_v <- ggplot(vert_ra, aes(x = ra, y = sample_id, fill = organism)) +
  geom_col(width = 1, orientation = "y") + vert_facet +
  scale_y_discrete(limits = rev) +
  scale_x_continuous(labels = percent_format(), expand = c(0, 0)) +
  scale_fill_manual(values = org_colors, name = "Organism") +
  labs(x = "Relative abundance", y = NULL) + vert_theme +
  theme(plot.margin = margin(5.5, 12, 5.5, 5.5))  # keep "100%" clear of the next axis
p01b_v <- ggplot(vert_rc, aes(x = reads, y = sample_id, fill = organism)) +
  geom_col(width = 1, orientation = "y") + vert_facet +
  scale_y_discrete(limits = rev) +
  scale_x_continuous(labels = label_number(scale = 1e-6, suffix = "M"), expand = c(0, 0)) +
  scale_fill_manual(values = org_colors, name = "Organism") +
  labs(x = "Aligned reads", y = NULL) + vert_theme +
  theme(strip.text.y.right = element_text(angle = 0, hjust = 0, face = "bold.italic", size = 8),
        strip.background = element_blank())
p01_v <- (p01_kit | p01a_v | p01b_v) +
  plot_layout(widths = c(.17, 1, 1), guides = "collect") &
  theme(legend.position = "bottom", legend.box = "vertical",
        legend.box.just = "left", legend.key.size = unit(3, "mm"))
save_gg(output_name, p01_v, w = 7.5, h = 9)

}
plot_figure1_vertical(fig1_main, fig1_main, "fig1b_organism_composition")
plot_figure1_vertical(fig1_decontam, fig1_decontam, "supp1_organism_reads_decontam")
# ---- 01f  DNA yield by kit within each coral species (styled like panel 02) ----
# Log scale: concentrations span ~4 orders of magnitude; values <= 0 are dropped.
dna_pos <- dna_yield %>% filter(!is.na(species), !is.na(kit_full), dna_conc_ng_ul > 0)
cat("  DNA yield panel:", nrow(dna_pos), "samples (",
    sum(!is.na(dna_yield$dna_conc_ng_ul) & dna_yield$dna_conc_ng_ul <= 0), "<= 0 dropped )\n")
p01f <- ggplot(dna_pos, aes(x = kit_full, y = dna_conc_ng_ul, fill = kit_full)) +
  geom_violin(alpha = 0.2, color = NA) +
  geom_quasirandom(size = 1.2, alpha = 0.7, color = "black", width = 0.3) +
  stat_summary(fun = median, geom = "crossbar", width = 0.5, linewidth = 0.5, color = "black") +
  scale_fill_manual(values = kit_fill, guide = "none") +
  scale_x_discrete(drop = FALSE) +
  scale_y_log10(labels = label_number(drop0trailing = TRUE)) +
  facet_wrap(~ species, nrow = 1) +
  labs(x = NULL, y = "DNA (ng/µL)") +
  theme_tfp(base_size = 9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6.5),
        strip.text = element_text(face = "bold.italic", size = 6.2))
save_gg("fig1a_dna_yield", p01f, w = 7.5, h = 2.2)

# ---- 01c/d  All-coverage version (no min_cov filter) ----
ra_bar_all <- org_3way_all %>%
  arrange(species, kit_full, sample_id) %>%
  mutate(sample_label = factor(sample_id, levels = unique(sample_id))) %>%
  select(sample_label, kit_full, species, bacteria = ra_bac,
         coral = ra_coral, algae = ra_algae) %>%
  pivot_longer(c(bacteria, coral, algae),
               names_to = "organism", values_to = "ra") %>%
  mutate(organism = factor(organism, levels = c("coral", "algae", "bacteria")))

p01c <- ggplot(ra_bar_all, aes(x = sample_label, y = ra, fill = organism)) +
  geom_col(width = 1) +
  scale_fill_manual(values = org_colors) +
  scale_y_continuous(labels = percent_format()) +
  facet_grid(~ species + kit_full, scales = "free_x", space = "free_x",
             labeller = labeller(kit_full = as_labeller(kit_strip_short))) +
  labs(x = NULL, y = "Relative abundance (all coverages)", fill = "Organism") +
  theme_tfp() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        strip.text  = element_text(size = 6),
        panel.spacing.x = unit(0.5, "mm"))
save_gg("01c_fig1_stacked_ra_allcov", p01c, w = 18, h = 2.5)

rc_bar_all <- org_reads_all %>%
  arrange(species, kit_full, sample_id) %>%
  mutate(sample_label = factor(sample_id, levels = unique(sample_id))) %>%
  select(sample_label, kit_full, species, bacteria = reads_bac,
         coral = reads_coral, algae = reads_algae) %>%
  pivot_longer(c(bacteria, coral, algae),
               names_to = "organism", values_to = "reads") %>%
  mutate(organism = factor(organism, levels = c("coral", "algae", "bacteria")))

p01d <- ggplot(rc_bar_all, aes(x = sample_label, y = reads, fill = organism)) +
  geom_col(width = 1) +
  scale_fill_manual(values = org_colors) +
  scale_y_continuous(labels = label_comma()) +
  facet_grid(~ species + kit_full, scales = "free_x", space = "free_x",
             labeller = labeller(kit_full = as_labeller(kit_strip_short))) +
  labs(x = NULL, y = "Estimated reads (all coverages)", fill = "Organism") +
  theme_tfp() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        strip.text  = element_text(size = 6),
        panel.spacing.x = unit(0.5, "mm"))
save_gg("01d_fig1_stacked_reads_allcov", p01d, w = 18, h = 2.5)

p01_allcov <- p01c / p01d + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
save_gg("01_allcov_organism_bars", p01_allcov, w = 18, h = 5)

# ---- 02  Richness by kit, faceted by species ----
div_plot <- div_df %>%
  mutate(
    species = factor(species, levels = species_order),
    kit_full = factor(kit_full, levels = kit_order)
  )
present_div <- div_plot %>% distinct(species, kit_full)
nd_div <- anti_join(all_combos, present_div, by = c("species", "kit_full")) %>%
  mutate(species = factor(species, levels = species_order),
         y_pos = min(div_plot$richness, na.rm = TRUE) +
           0.08 * diff(range(div_plot$richness, na.rm = TRUE)))

p02 <- ggplot(div_plot, aes(x = kit_full, y = richness, fill = kit_full)) +
  geom_violin(alpha = 0.2, color = NA) +
  geom_quasirandom(size = 2, alpha = 0.7, color = "black", width = 0.3) +
  stat_summary(fun = median, geom = "crossbar", width = 0.5,
               linewidth = 0.6, color = "black") +
  geom_text(data = nd_div, inherit.aes = FALSE,
            aes(x = kit_full, y = y_pos, label = "n.d."),
            size = 2.3, color = "grey50", fontface = "italic") +
  scale_fill_manual(values = kit_fill, guide = "none") +
  scale_x_discrete(drop = FALSE) +
  facet_wrap(~ species, nrow = 1) +
  labs(x = NULL, y = "Richness (taxa detected)") +
  theme_tfp() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6.5))
save_gg("02_fig1_richness_by_species", p02, w = 16, h = 3.5)
# Figure 3 version: drawn at print width (7.5 in), 8 pt base so no text < 6 pt.
save_gg("02_fig3_richness_print", p02 + theme(text = element_text(size = 8)), w = 7.5, h = 2.4)

# Figure 3C: richness at the pooled Jaccard-optimal coverage cutoff.
div_opt_plot <- div_opt_df %>%
  mutate(
    species = factor(species, levels = species_order),
    kit_full = factor(kit_full, levels = kit_order)
  )
present_opt <- div_opt_plot %>% distinct(species, kit_full)
nd_opt <- anti_join(all_combos, present_opt, by = c("species", "kit_full")) %>%
  mutate(species = factor(species, levels = species_order),
         y_pos = min(div_opt_plot$richness, na.rm = TRUE) +
           0.08 * diff(range(div_opt_plot$richness, na.rm = TRUE)))
cat("  Figure 4C median richness (host x kit):\n")
print(as.data.frame(tidyr::pivot_wider(dplyr::summarise(dplyr::group_by(div_opt_plot, species, kit_full), med = median(richness), .groups = "drop"), names_from = kit_full, values_from = med)))
p02_opt <- ggplot(div_opt_plot, aes(x = kit_full, y = richness, fill = kit_full)) +
  geom_violin(alpha = 0.2, color = NA) +
  geom_quasirandom(size = 2, alpha = 0.7, color = "black", width = 0.3) +
  stat_summary(fun = median, geom = "crossbar", width = 0.5,
               linewidth = 0.6, color = "black") +
  geom_text(data = nd_opt, inherit.aes = FALSE,
            aes(x = kit_full, y = y_pos, label = "n.d."),
            size = 2.3, color = "grey50", fontface = "italic") +
  scale_fill_manual(values = kit_fill, guide = "none") +
  scale_x_discrete(drop = FALSE) +
  facet_wrap(~ species, nrow = 1) +
  labs(x = NULL, y = "Richness (taxa detected)") +
  theme_tfp() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6.5))
save_gg("fig4c_richness",
        p02_opt + theme(text = element_text(size = 8),
                        strip.background = element_rect(fill = "white", color = "black")),
        w = 8.5, h = 2.2)

# ---- 02b  DNA concentration by sample (aligned with stacked panels) ----
dna_plot <- org_reads %>%
  select(sample_id, kit_full, species) %>%
  distinct() %>%
  arrange(species, kit_full, sample_id) %>%
  mutate(
    loccode = str_extract(sample_id, "(?<=_)[A-Z][0-9]+[A-D](?=_)"),
    sample_label = factor(sample_id, levels = sample_levels_main),
    kit_full = factor(kit_full, levels = kit_order),
    species = factor(species, levels = species_order)
  ) %>%
  left_join(dna_yield %>% select(loccode, dna_conc_ng_ul), by = "loccode")

# Add same n.d. placeholders used by stacked panels to keep facet widths aligned.
dna_nd <- nd_combos %>%
  transmute(
    sample_label,
    kit_full = factor(kit_full, levels = kit_order),
    species = factor(species, levels = species_order),
    dna_conc_ng_ul = NA_real_
  )

dna_plot <- bind_rows(dna_plot %>% select(sample_label, kit_full, species, dna_conc_ng_ul),
                      dna_nd) %>%
  mutate(sample_label = factor(sample_label, levels = sample_levels_shared))

min_dna <- min(dna_plot$dna_conc_ng_ul[dna_plot$dna_conc_ng_ul > 0], na.rm = TRUE)
stopifnot(is.finite(min_dna))

nd_dna_labels <- dna_plot %>%
  filter(is.na(dna_conc_ng_ul)) %>%
  distinct(sample_label, kit_full, species) %>%
  mutate(y_pos = min_dna * 1.2)

p02b <- ggplot(dna_plot, aes(x = sample_label, y = dna_conc_ng_ul)) +
  geom_col(width = 1, na.rm = TRUE, fill = "black") +
  geom_text(data = nd_dna_labels, inherit.aes = FALSE,
            aes(x = sample_label, y = y_pos, label = "n.d."),
            size = 2, color = "grey50", fontface = "italic") +
  scale_y_continuous(labels = label_comma()) +
  facet_grid(~ species + kit_full, scales = "free_x", space = "free_x",
             labeller = labeller(kit_full = as_labeller(kit_strip_short))) +
  labs(x = NULL, y = "DNA concentration (ng/uL)") +
  theme_tfp() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        strip.text = element_text(size = 5),
        panel.spacing.x = unit(0.5, "mm"))
save_gg("02b_fig1_dna_yield_by_species", p02b, w = 16, h = 3.5)

# ---- 03  Per-species PCoA (one row), coloured by kit ----
# Annotate each facet with per-species PERMANOVA R² and p
pcoa_perm_labels <- sp_perm %>%
  mutate(label = sprintf("Kit R\u00b2 = %.2f; p = %.3f", R2, p))

p03 <- ggplot(pcoa_df, aes(PC1, PC2, color = kit_full)) +
  geom_point(size = 2.5, alpha = 0.7) +
  stat_ellipse(aes(group = kit_full), type = "t", level = 0.68,
               linewidth = 0.5) +
  geom_text(data = pcoa_perm_labels, inherit.aes = FALSE,
            aes(x = -Inf, y = Inf, label = label),
            hjust = -0.03, vjust = 1.3, size = 2.0, fontface = "plain") +
  scale_color_manual(values = kit_fill) +
  facet_wrap(~ species, nrow = 1) +
  labs(x = sprintf("PCoA 1 (%.1f%%)", pcoa_var[1]),
       y = sprintf("PCoA 2 (%.1f%%)", pcoa_var[2]),
       color = "Kit") +
  theme_tfp()
save_gg("03_fig1_pcoa_by_species", p03, w = 18, h = 3.5)
save_gg("03_fig3_pcoa_print", p03 + theme(text = element_text(size = 8)), w = 7.5, h = 2.4)

# Figure 3B uses the pooled Jaccard-optimal cutoff so the ordination and the
# richness panel use the same 16S-calibrated bacterial table.
opt_bac_t <- t(opt_mat)
opt_keep <- rowSums(opt_bac_t) > 0
opt_bray <- vegdist(decostand(opt_bac_t[opt_keep, , drop = FALSE], method = "hellinger"),
                    method = "bray")
opt_pcoa <- cmdscale(opt_bray, k = 2, eig = TRUE)
opt_var <- opt_pcoa$eig[1:2] / sum(opt_pcoa$eig[opt_pcoa$eig > 0]) * 100
opt_pcoa_df <- tibble(sample_id = rownames(opt_pcoa$points),
                      PC1 = opt_pcoa$points[, 1], PC2 = opt_pcoa$points[, 2]) %>%
  mutate(loccode = str_extract(sample_id, "(?<=_)[A-Z][0-9]+[A-D](?=_)")) %>%
  inner_join(meta, by = "loccode")
opt_ann <- ann %>%
  filter(sample_id %in% labels(opt_bray)) %>%
  arrange(match(sample_id, labels(opt_bray)))
# One PERMANOVA per host, respecting the paired design: aliquots of a fragment
# were extracted with different kits, so kit labels are permuted only within a
# matched fragment (permute::how(blocks = fragment)). One library per extract
# (re-sequenced repeat libraries excluded); the two fragment-unknown libraries
# and fragments with fewer than two kits are excluded. scripts/permanova_design.R
# reports the same model alongside the dispersion and pairwise tests.
frag_meta <- read_sample_metadata(design = TRUE)[, c("loccode", "fragment", "fragment_unknown")]
opt_sp_perm <- opt_ann %>%
  left_join(frag_meta, by = "loccode") %>%
  group_by(species) %>% group_split() %>% map_dfr(function(sp_df) {
    sp_name <- as.character(sp_df$species[1])
    sp_df <- sp_df %>% filter(!fragment_unknown, !is_repeat_library(sample_id)) %>%
      group_by(fragment) %>% filter(n_distinct(kit) >= 2) %>% ungroup()
    if (nrow(sp_df) < 4 || length(unique(sp_df$kit)) < 2)
      return(tibble(species = sp_name, R2 = NA_real_, p = NA_real_))
    ids <- sp_df$sample_id
    dd <- as.dist(as.matrix(opt_bray)[ids, ids])
    set.seed(42)
    z <- adonis2(dd ~ kit, data = sp_df,
                 permutations = permute::how(blocks = factor(sp_df$fragment), nperm = 9999))
    tibble(species = sp_name, R2 = z$R2[1], p = z$`Pr(>F)`[1])
  }) %>% mutate(species = factor(species, levels = species_order))
cat("  Figure 4A kit PERMANOVA by host:\n"); print(as.data.frame(opt_sp_perm), digits = 3)
opt_labels <- opt_sp_perm %>%
  mutate(label = sprintf("Kit R\u00b2 = %.2f; p = %.4f", R2, p))
p03_opt <- ggplot(opt_pcoa_df, aes(PC1, PC2, color = kit_full)) +
  geom_point(size = 2.5, alpha = 0.7) +
  stat_ellipse(aes(group = kit_full), type = "t", level = 0.95, linewidth = 0.5) +
  geom_text(data = opt_labels, inherit.aes = FALSE,
            aes(x = -Inf, y = Inf, label = label),
            hjust = -0.03, vjust = 1.3, size = 2.0) +
  scale_color_manual(values = kit_fill) +
  facet_wrap(~ species, nrow = 1) +
  labs(x = sprintf("PCoA 1 (%.1f%%)", opt_var[1]),
       y = sprintf("PCoA 2 (%.1f%%)", opt_var[2]), color = "Kit") +
  theme_tfp()
save_gg("fig4a_pcoa",
        p03_opt + theme(text = element_text(size = 8),
                        strip.background = element_rect(fill = "white", color = "black"),
                        legend.position = "none"),
        w = 8.5, h = 2.5)
 
# ---- 04  Bray–Curtis distance distributions: within-kit & within-species ----
cat("  Building BC distance plots …\n")
dm_mat <- as.matrix(bray_dist)
dm_ann <- ann %>%
  filter(sample_id %in% rownames(dm_mat)) %>%
  arrange(match(sample_id, rownames(dm_mat)))

pairs_idx <- which(upper.tri(dm_mat), arr.ind = TRUE)
bc_pairs <- tibble(
  s1   = rownames(dm_mat)[pairs_idx[, 1]],
  s2   = colnames(dm_mat)[pairs_idx[, 2]],
  dist = dm_mat[pairs_idx]
) %>%
  mutate(
    loc1 = str_extract(s1, "(?<=_)[A-Z][0-9]+[A-D](?=_)"),
    loc2 = str_extract(s2, "(?<=_)[A-Z][0-9]+[A-D](?=_)")
  ) %>%
  inner_join(meta %>% select(loccode, kit_full, sp_short),
             by = c("loc1" = "loccode")) %>%
  rename(kit1 = kit_full, sp1 = sp_short) %>%
  inner_join(meta %>% select(loccode, kit_full, sp_short),
             by = c("loc2" = "loccode")) %>%
  rename(kit2 = kit_full, sp2 = sp_short)

kit_short_lab <- setNames(kit_order, kit_order)

# Within-kit: same kit, any species
within_kit <- bc_pairs %>%
  filter(kit1 == kit2) %>%
  mutate(group = as.character(kit1))

p04a <- ggplot(within_kit, aes(x = group, y = dist, fill = group)) +
  geom_violin(alpha = 0.15, color = NA, scale = "width") +
  geom_quasirandom(alpha = 0.2, size = 0.8, color = "black", width = 0.3) +
  stat_summary(fun = median, geom = "crossbar", width = 0.5,
               linewidth = 0.6, color = "black") +
  scale_fill_manual(values = kit_fill, guide = "none") +
  scale_x_discrete(labels = kit_short_lab) +
  labs(x = NULL, y = "Bray\u2013Curtis distance",
       title = "Within kit (all species)") +
  theme_tfp() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 8))

# Within-kit, per species: same kit AND same species
within_sp <- bc_pairs %>%
  filter(sp1 == sp2, kit1 == kit2) %>%
  mutate(
    coral_species = factor(sp1, levels = species_order),
    kit1 = factor(kit1, levels = kit_order)
  )

all_sp_kit <- expand.grid(
  coral_species = species_order,
  kit1 = kit_order,
  stringsAsFactors = FALSE
) %>% as_tibble() %>%
  mutate(
    coral_species = factor(coral_species, levels = species_order),
    kit1 = factor(kit1, levels = kit_order)
  )

present_within_sp <- within_sp %>% distinct(coral_species, kit1)
nd_within_sp <- anti_join(all_sp_kit, present_within_sp,
                          by = c("coral_species", "kit1")) %>%
  mutate(y_pos = min(within_sp$dist, na.rm = TRUE) +
           0.08 * diff(range(within_sp$dist, na.rm = TRUE)))

p04b <- ggplot(within_sp, aes(x = kit1, y = dist, fill = kit1)) +
  geom_violin(alpha = 0.15, color = NA, scale = "width") +
  geom_quasirandom(alpha = 0.2, size = 0.8, color = "black", width = 0.3) +
  stat_summary(fun = median, geom = "crossbar", width = 0.5,
               linewidth = 0.6, color = "black") +
  geom_text(data = nd_within_sp, inherit.aes = FALSE,
            aes(x = kit1, y = y_pos, label = "n.d."),
            size = 2.3, color = "grey50", fontface = "italic") +
  scale_fill_manual(values = kit_fill, guide = "none") +
  scale_x_discrete(drop = FALSE) +
  facet_wrap(~ coral_species, nrow = 1) +
  labs(x = NULL, y = "Within-kit Bray\u2013Curtis distance") +
  theme_tfp() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6))

p04 <- p04a | p04b
save_gg("04_fig1_bc_distance_distributions", p04, w = 14, h = 3.5)
save_gg("04a_supp_bc_within_kit", p04a, w = 6, h = 3.5)
save_gg("04b_fig1_bc_within_species", p04b, w = 16, h = 3.5)

# Figure 3D: within-species beta diversity at the same Jaccard-optimal cutoff.
opt_dm <- as.matrix(opt_bray)
opt_pairs_idx <- which(upper.tri(opt_dm), arr.ind = TRUE)
opt_bc_pairs <- tibble(
  s1 = rownames(opt_dm)[opt_pairs_idx[, 1]],
  s2 = colnames(opt_dm)[opt_pairs_idx[, 2]],
  dist = opt_dm[opt_pairs_idx]
) %>%
  mutate(loc1 = str_extract(s1, "(?<=_)[A-Z][0-9]+[A-D](?=_)"),
         loc2 = str_extract(s2, "(?<=_)[A-Z][0-9]+[A-D](?=_)")) %>%
  inner_join(meta %>% select(loccode, kit_full, sp_short), by = c("loc1" = "loccode")) %>%
  rename(kit1 = kit_full, sp1 = sp_short) %>%
  inner_join(meta %>% select(loccode, kit_full, sp_short), by = c("loc2" = "loccode")) %>%
  rename(kit2 = kit_full, sp2 = sp_short)
# One library per extract: re-sequenced (repeat) libraries are left out, so no
# extract is paired with its own second library.
opt_within_sp <- opt_bc_pairs %>%
  filter(!is_repeat_library(s1), !is_repeat_library(s2)) %>%
  filter(sp1 == sp2, kit1 == kit2) %>%
  mutate(coral_species = factor(sp1, levels = species_order),
         kit1 = factor(kit1, levels = kit_order))
opt_all_sp_kit <- expand.grid(coral_species = species_order, kit1 = kit_order,
                              stringsAsFactors = FALSE) %>% as_tibble() %>%
  mutate(coral_species = factor(coral_species, levels = species_order),
         kit1 = factor(kit1, levels = kit_order))
opt_present <- opt_within_sp %>% distinct(coral_species, kit1)
opt_nd <- anti_join(opt_all_sp_kit, opt_present,
                    by = c("coral_species", "kit1")) %>%
  mutate(y_pos = min(opt_within_sp$dist, na.rm = TRUE) +
           0.08 * diff(range(opt_within_sp$dist, na.rm = TRUE)))
cat("  Figure 4F median within-kit Bray-Curtis (host x kit; pooled):\n")
print(as.data.frame(tidyr::pivot_wider(dplyr::summarise(dplyr::group_by(opt_within_sp, coral_species, kit1), med = round(median(dist), 3), .groups = "drop"), names_from = kit1, values_from = med)))
print(as.data.frame(dplyr::summarise(dplyr::group_by(opt_within_sp, kit1), med = round(median(dist), 3))))
p04b_opt <- ggplot(opt_within_sp, aes(x = kit1, y = dist, fill = kit1)) +
  geom_violin(alpha = 0.15, color = NA, scale = "width") +
  geom_quasirandom(alpha = 0.2, size = 0.8, color = "black", width = 0.3) +
  stat_summary(fun = median, geom = "crossbar", width = 0.5,
               linewidth = 0.6, color = "black") +
  geom_text(data = opt_nd, inherit.aes = FALSE,
            aes(x = kit1, y = y_pos, label = "n.d."),
            size = 2.3, color = "grey50", fontface = "italic") +
  scale_fill_manual(values = kit_fill, guide = "none") +
  scale_x_discrete(drop = FALSE) +
  facet_wrap(~ coral_species, nrow = 1) +
  labs(x = NULL, y = "Within-kit Bray\u2013Curtis distance") +
  theme_tfp() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6))
save_gg("fig4f_within_kit_distance",
        p04b_opt + theme(text = element_text(size = 8),
                         strip.background = element_rect(fill = "white", color = "black")),
        w = 8.5, h = 2.2)

# ---- 05  Coverage heatmap — full-page standalone figure ----
cat("  Building coverage heatmaps …\n")

# Load GTDB reference tree once for use in heatmaps
gtdb_ref_tree <- gtdb_r232_tree

build_relabund_heatmap <- function(bac_mat, euk_mat, ann_df, meta_df,
                                    gca_tax_df, fname,
                                    title_suffix = "",
                                    ref_tree = NULL,
                                    keep_refs = NULL,
                                    split_by = c("kit", "species"),
                                    row_groups = NULL,
                                    include_euk = TRUE,
                                    show_row_names = TRUE,
                                    fig_w = 8, row_in = 0.07, row_font = NULL) {
  # split_by = "species": columns grouped by coral species, kits ordered within,
  # so kit effects are read within each coral species.
  split_by <- match.arg(split_by)
  hm_samps <- intersect(colnames(bac_mat), colnames(euk_mat))
  hm_ann <- ann_df %>%
    filter(sample_id %in% hm_samps)
  hm_ann <- if (split_by == "kit") arrange(hm_ann, kit_full, sp_short, sample_id) else
    arrange(hm_ann, sp_short, kit_full, sample_id)
  hm_samps <- hm_ann$sample_id

  # Normalize to RA first for filtering purposes
  bm <- bac_mat[, hm_samps]
  em <- euk_mat[, hm_samps]
  bm_cs <- colSums(bm); bm_cs[bm_cs == 0] <- 1
  em_cs <- colSums(em); em_cs[em_cs == 0] <- 1
  bm_ra <- sweep(bm, 2, bm_cs, "/")
  em_ra <- sweep(em, 2, em_cs, "/")
  keep_b <- apply(bm_ra, 1, max) > 0.001 & rowSums(bm > 0) >= 2
  # An explicit bacterial row set (keep_refs) replaces the default rule.
  if (!is.null(keep_refs)) keep_b <- rownames(bm) %in% keep_refs
  keep_e <- apply(em_ra, 1, max) > 0.001 & rowSums(em > 0) >= 2
  bac_sub <- bac_mat[keep_b, hm_samps]
  euk_sub <- euk_mat[keep_e, hm_samps]

  # Bacterial labels — drop Unclassified
  btax <- gca_tax_df %>%
    filter(reference %in% rownames(bac_sub)) %>%
    arrange(match(reference, rownames(bac_sub)))
  miss_b <- setdiff(rownames(bac_sub), btax$reference)
  if (length(miss_b) > 0)
    btax <- bind_rows(btax, tibble(reference = miss_b, phylum = "Unclassified",
                                   genus = "Unclassified", species = "")) %>%
      arrange(match(reference, rownames(bac_sub)))
  has_name <- !(btax$genus == "Unclassified" &
                  (btax$species == "" | is.na(btax$species)))
  bac_sub <- bac_sub[has_name, ]
  btax    <- btax[has_name, ]
  bac_lbl <- if_else(btax$species == "" | is.na(btax$species),
                     btax$genus, btax$species)

  # Eukaryotic labels — species-level only
  euk_sp <- sapply(str_split(rownames(euk_sub), "_"), function(p) {
    if (length(p) >= 2 && grepl("^[a-z]+$", p[2]) && p[2] != "sp")
      paste(p[1], p[2]) else NA_character_
  })
  euk_keep <- !is.na(euk_sp)
  euk_sub  <- euk_sub[euk_keep, ]
  euk_lbl  <- euk_sp[euk_keep]

  # Organism type
  is_algae <- euk_class_of(rownames(euk_sub)) == "algae"
  row_org  <- factor(
    c(rep("Bacteria", nrow(bac_sub)),
      if_else(is_algae, "Algae", "Host")),
    levels = c("Host", "Algae", "Bacteria")
  )

  # ---- Build phylogenetic dendrogram for bacteria rows ----
  use_tree <- FALSE
  bac_dend <- TRUE
  if (!is.null(ref_tree)) {
    bac_refs <- rownames(bac_sub)
    gca_r <- bac_refs[grepl("^GCA_", bac_refs)]
    gcf_r <- bac_refs[grepl("^GCF_", bac_refs)]
    tree_ids <- c(setNames(paste0("GB_", gca_r), gca_r),
                  setNames(paste0("RS_", gcf_r), gcf_r))
    in_tree <- tree_ids[tree_ids %in% ref_tree$tip.label]
    cat("    Tree: matched", length(in_tree), "of", length(bac_refs), "bacteria\n")
    if (length(in_tree) >= 3) {
      # Subset to only tree-matched bacteria (drop eukaryotes for tree version)
      keep_in_tree <- bac_refs %in% names(in_tree)
      bac_sub  <- bac_sub[keep_in_tree, ]
      btax     <- btax[keep_in_tree, ]
      bac_lbl  <- bac_lbl[keep_in_tree]
      bac_refs <- rownames(bac_sub)
      tree_ids <- tree_ids[names(tree_ids) %in% bac_refs]
      in_tree  <- tree_ids[tree_ids %in% ref_tree$tip.label]

      ptree <- keep.tip(ref_tree, unname(in_tree))
      tip_ids <- ptree$tip.label
      tip_to_ref <- setNames(names(in_tree), unname(in_tree))
      ref_order <- unname(tip_to_ref[tip_ids])
      ref_order <- ref_order[!is.na(ref_order)]

      # Sort matrix rows by GTDB tree tip order.
      bac_sub <- bac_sub[ref_order, , drop = FALSE]
      btax <- btax[match(ref_order, btax$reference), , drop = FALSE]
      bac_lbl <- bac_lbl[match(ref_order, bac_refs)]
      bac_lbl <- make.unique(bac_lbl, sep = " ")
      rownames(bac_sub) <- bac_lbl
      ptree$tip.label <- bac_lbl

      # ComplexHeatmap dendrograms require an hclust-like object; GTDB trees are
      # not ultrametric, so convert while preserving topology.
      ultra <- suppressWarnings(chronos(ptree))
      bac_dend <- as.dendrogram(as.hclust(ultra))

      # Color dendrogram branches by phylum
      tip_phy <- setNames(btax$phylum, bac_lbl)
      phy_cols <- c(phylum_pal, Unclassified = "#CCCCCC")
      get_leaf_labels <- function(d) {
        if (is.leaf(d)) return(attr(d, "label"))
        unlist(lapply(d, get_leaf_labels), use.names = FALSE)
      }
      color_dend_recursive <- function(d, grp, cols) {
        desc_lbls <- get_leaf_labels(d)
        desc_phy <- unique(grp[desc_lbls])
        desc_phy <- desc_phy[!is.na(desc_phy)]
        edge_col <- if (length(desc_phy) == 1 && desc_phy %in% names(cols)) {
          cols[desc_phy]
        } else {
          "grey60"
        }
        attr(d, "edgePar") <- list(col = edge_col, lwd = 1.2)
        if (is.leaf(d)) {
          attr(d, "nodePar")  <- list(pch = NA)
          return(d)
        }
        for (i in seq_along(d)) {
          d[[i]] <- color_dend_recursive(d[[i]], grp, cols)
        }
        d
      }
      bac_dend <- color_dend_recursive(bac_dend, tip_phy, phy_cols)
      use_tree <- TRUE
    }
  }

  # When tree is provided: bacteria-only (tree can't split by organism type)
  if (use_tree) {
    hm_all  <- bac_sub
    row_lbl <- bac_lbl
    row_org <- NULL
  } else {
    if (!include_euk) {
      euk_sub <- euk_sub[0, , drop = FALSE]; euk_lbl <- character(0); is_algae <- logical(0)
    }
    hm_all  <- rbind(bac_sub, euk_sub)
    row_lbl <- c(bac_lbl, euk_lbl)
    # Bacterial rows form one block, or several when row_groups (a factor named
    # by reference) assigns them to groups.
    bac_grp <- if (is.null(row_groups)) rep("Bacteria", nrow(bac_sub)) else
      as.character(row_groups[rownames(bac_sub)])
    bac_levels <- if (is.null(row_groups)) "Bacteria" else levels(row_groups)
    row_org <- factor(
      c(bac_grp, if_else(is_algae, "Algae", "Host")),
      levels = c("Host", "Algae", bac_levels)
    )
    row_org <- droplevels(row_org)
  }

  keep_s <- colSums(hm_all) > 0
  hm_all <- hm_all[, keep_s]
  hm_ann <- hm_ann[hm_ann$sample_id %in% colnames(hm_all), ]
  hm_ann <- hm_ann[match(colnames(hm_all), hm_ann$sample_id), ]
  depth_vec <- depth_by_loc$seq_depth[match(hm_ann$loccode, depth_by_loc$loccode)]
  if (anyNA(depth_vec)) stop("No sequencing depth for: ", paste(hm_ann$loccode[is.na(depth_vec)], collapse = ", "))
  # Normalize Coverage_est to RA per sample (sum to 1)
  col_totals <- colSums(hm_all)
  col_totals[col_totals == 0] <- 1
  hm_ra  <- sweep(hm_all, 2, col_totals, "/")
  hm_log <- log10(hm_ra + 1e-6)

  # ---- Prevalence barplots (stacked, left side) ----
  prev_kit <- sapply(kit_order, function(k) {
    s <- intersect(hm_ann$sample_id[hm_ann$kit_full == k], colnames(hm_all))
    if (length(s) == 0) return(rep(0, nrow(hm_all)))
    rowMeans(hm_all[, s, drop = FALSE] > 0)
  })
  sp_lvls <- sort(unique(hm_ann$sp_short))
  prev_sp <- sapply(sp_lvls, function(sp) {
    s <- intersect(hm_ann$sample_id[hm_ann$sp_short == sp], colnames(hm_all))
    if (length(s) == 0) return(rep(0, nrow(hm_all)))
    rowMeans(hm_all[, s, drop = FALSE] > 0)
  })

  ha_left <- rowAnnotation(
    `Kit prev.` = anno_barplot(
      prev_kit, beside = FALSE,
      gp = gpar(fill = unname(kit_fill[kit_order]), col = NA),
      width = unit(1.2, "cm"),
      axis_param = list(gp = gpar(fontsize = 6)),
      border = FALSE
    ),
    `Species prev.` = anno_barplot(
      prev_sp, beside = FALSE,
      gp = gpar(fill = unname(species_colors[sp_lvls]), col = NA),
      width = unit(1.2, "cm"),
      axis_param = list(gp = gpar(fontsize = 6)),
      border = FALSE
    ),
    annotation_name_gp = gpar(fontsize = 6),
    annotation_name_rot = 90
  )
  kit_prev_lgd <- Legend(
    labels = kit_order,
    title = "Kit prev.",
    legend_gp = gpar(fill = unname(kit_fill[kit_order]), col = NA),
    ncol = 2
  )

  depth_anno <- anno_barplot(
    depth_vec,
    gp = gpar(fill = "#666666", col = NA),
    border = FALSE,
    axis_param = list(gp = gpar(fontsize = 6))
  )
  if (split_by == "kit") {
    ha_top <- HeatmapAnnotation(
      Species = hm_ann$sp_short, `Seq depth` = depth_anno,
      col = list(Species = species_colors), show_annotation_name = TRUE
    )
    # Short kit headers prevent overlapping split labels.
    col_split <- factor(as.character(hm_ann$kit_full), levels = kit_order,
                        labels = unname(kit_strip_short[kit_order]))
    # Low-alpha species tint over each column to improve sample-species readability.
    species_bg_cols <- grDevices::adjustcolor(
      unname(species_colors[as.character(hm_ann$sp_short)]), alpha.f = 0.12)
  } else {
    ha_top <- HeatmapAnnotation(
      Kit = as.character(hm_ann$kit_full), `Seq depth` = depth_anno,
      col = list(Kit = kit_fill), show_annotation_name = TRUE
    )
    # Genus-only headers: the five hosts are distinct genera and full names collide.
    col_split <- factor(word(as.character(hm_ann$sp_short), 1),
                        levels = word(species_order, 1))
    species_bg_cols <- grDevices::adjustcolor(
      unname(kit_fill[as.character(hm_ann$kit_full)]), alpha.f = 0.12)
  }

  col_fn <- colorRamp2(c(-6, -3, 0), c("#F7F7F7", "#91C4E8", "#2C5F8A"))

  # Phylum strip on the right: this is especially useful for the Figure 4
  # reference heatmap, where bacterial clades form visually distinct blocks.
  row_phylum <- if (use_tree) {
    x <- btax$phylum
    names(x) <- bac_lbl
    x[rownames(hm_log)]
  } else {
    c(btax$phylum, rep("Eukaryote", nrow(euk_sub)))
  }
  names(row_phylum) <- rownames(hm_log)
  row_phylum[is.na(row_phylum) | row_phylum == ""] <- "Unclassified"
  phy_ext <- c(phylum_pal, Eukaryote = "#7570B3", Unclassified = "#CCCCCC")
  extra_phy <- setdiff(unique(row_phylum), names(phy_ext))
  if (length(extra_phy) > 0)
    phy_ext <- c(phy_ext, setNames(rep("#CCCCCC", length(extra_phy)), extra_phy))
  # Gram column only when the caller supplies a gram column in gca_tax_df;
  # eukaryotic rows are left blank.
  if ("gram" %in% names(btax)) {
    if (anyNA(btax$gram)) stop("Missing Gram type for heatmap rows")
    row_gram <- if (use_tree) {
      x <- btax$gram; names(x) <- bac_lbl; x[rownames(hm_log)]
    } else {
      c(btax$gram, rep(NA_character_, nrow(euk_sub)))
    }
    names(row_gram) <- rownames(hm_log)
    ha_right <- rowAnnotation(
      Phylum = row_phylum, Gram = row_gram,
      col    = list(Phylum = phy_ext, Gram = gram_colors),
      na_col = "white",
      show_annotation_name = TRUE,
      annotation_name_gp   = gpar(fontsize = 7),
      simple_anno_size     = unit(3, "mm")
    )
  } else {
    ha_right <- rowAnnotation(
      Phylum = row_phylum,
      col    = list(Phylum = phy_ext),
      show_annotation_name = TRUE,
      annotation_name_gp   = gpar(fontsize = 7),
      simple_anno_size     = unit(3, "mm")
    )
  }

  ht <- Heatmap(
    hm_log,
    name = paste0("log10(RA)", title_suffix),
    col              = col_fn,
    top_annotation   = ha_top,
    left_annotation  = ha_left,
    right_annotation = ha_right,
    column_split     = col_split,
    row_split        = if (use_tree) NULL else row_org,
    cluster_columns  = FALSE,
    cluster_rows     = if (use_tree) bac_dend else TRUE,
    cluster_row_slices = FALSE,  # keep row blocks in factor order
    show_row_names   = show_row_names,
    row_labels       = row_lbl,
    row_names_gp     = gpar(fontsize = if (!is.null(row_font)) row_font else if (nrow(hm_all) > 80) 5 else 6.5,
                            fontface = "italic"),
    row_names_max_width = unit(5, "cm"),
    show_column_names = FALSE,
    row_dend_width     = unit(if (use_tree) 2 else 0.6, "cm"),
    row_title_gp     = gpar(fontsize = 8, fontface = "bold"),
    row_title_rot    = 90,
    column_title_gp  = gpar(fontsize = 6, fontface = "bold"),
    border           = TRUE,
    column_gap       = unit(1, "mm"),
    row_gap          = unit(1, "mm"),
    layer_fun = function(j, i, x, y, width, height, fill) {
      grid.rect(
        x = x, y = y, width = width, height = height,
        gp = gpar(fill = species_bg_cols[j], col = NA)
      )
    },
    heatmap_legend_param = list(title_gp = gpar(fontsize = 7),
                                 labels_gp = gpar(fontsize = 6))
  )

  n_rows <- nrow(hm_all)
  fig_h  <- max(8, min(16, 2 + n_rows * row_in))
  pdf(file.path(plot_dir, paste0(fname, ".pdf")), width = fig_w, height = fig_h)
  draw(ht, merge_legend = TRUE,
       heatmap_legend_side = "bottom",
       annotation_legend_side = "bottom",
       legend_gap = unit(8, "mm"),
       # In species-split mode the Kit annotation legend already covers the kit
       # colours, so the left prevalence bars need a species legend instead.
       annotation_legend_list = if (split_by == "kit") list(kit_prev_lgd) else
         list(Legend(labels = sp_lvls, title = "Species prev.",
                     legend_gp = gpar(fill = unname(species_colors[sp_lvls]), col = NA),
                     ncol = 2)))
  invisible(dev.off())
  cat("  Saved:", fname, " (", n_rows, "taxa,", ncol(hm_all), "samples)\n")
}

# Common annotation data for baseline
base_ann_df <- tibble(sample_id = colnames(base_bac)) %>%
  mutate(loccode = str_extract(sample_id, "(?<=_)[A-Z][0-9]+[A-D](?=_)")) %>%
  inner_join(meta, by = "loccode")

# ---- 05c  Figure 4 heatmap: prevalent, abundant taxa ----
# Bacteria above FIG4_MIN_RA relative abundance (among bacteria, min_cov >
# threshold) in >= FIG4_MIN_SAMPLES samples of the same coral species, from any
# kit. Selection is kit-agnostic so kit effects within each coral species are
# not built into the row set. Built before the global prevalence filter; taxa
# named from the alignment table's own GTDB taxonomy.
FIG4_MIN_RA <- 0.004
FIG4_MIN_SAMPLES <- 4
fig4_long <- bac_base_noprev[sample_id %in% base_ann_df$sample_id]
fig4_long[, ra := Coverage_est / sum(Coverage_est), by = sample_id]
fig4_groups <- data.table::as.data.table(base_ann_df)[, .(sample_id, host = sp_short)]
fig4_refs <- merge(fig4_long[ra > FIG4_MIN_RA, .(sample_id, Reference)], fig4_groups,
                   by = "sample_id")[
  , .(n_samp = uniqueN(sample_id)), by = .(Reference, host)][n_samp >= FIG4_MIN_SAMPLES,
                                                             unique(Reference)]
fig4_wide <- data.table::dcast(fig4_long, Reference ~ sample_id, value.var = "Coverage_est", fill = 0)
fig4_bac <- as.matrix(fig4_wide[, -1]); rownames(fig4_bac) <- fig4_wide$Reference
xt_tax <- unique(fig4_long[, .(reference = Reference, domain,
                               phylum = str_remove(phylum, "^p__"),
                               class = str_remove(class, "^c__"),
                               order = str_remove(order, "^o__"),
                               genus = str_remove(genus, "^g__"),
                               species = str_remove(species, "^s__"))])
stopifnot(!anyDuplicated(xt_tax$reference))
# Gram type (scripts/gram_type.R) drawn as a row annotation next to Phylum.
source("scripts/gram_type.R")
xt_tax[, gram := gram_type(domain, phylum, class, order)]
xt_tax[genus == "" | is.na(genus), genus := "Unclassified"]
cat("  Figure 4 taxa (>", FIG4_MIN_RA * 100, "% in >=", FIG4_MIN_SAMPLES,
    "samples of one coral species):", length(fig4_refs), "references\n")

build_relabund_heatmap(
  fig4_bac, euk_10[, intersect(colnames(euk_10), colnames(fig4_bac)), drop = FALSE],
  ann_df = base_ann_df, meta_df = meta, gca_tax_df = as_tibble(xt_tax),
  fname = "fig5_prevalent_taxa_heatmap",
  ref_tree = NULL, keep_refs = fig4_refs, split_by = "species",
  fig_w = 9, row_in = 0.1, row_font = 6.5
)

# ---- 05d  Supp: all contaminants removed by scripts/run_decontam.R ----
# Every removed contaminant detected above the coverage cutoff (min_cov >
# threshold) in any sample, in two row blocks by source (decontam, manual
# curation); species names shown when there are < 100 rows.
contam_rows <- data.table::fread(file.path(data_dir, "decontam", "shotgun_removed_contaminant_rows.csv"))
contam_rows[, sample_id := sub("^filtered_", "", sub("\\.cov$", "", sample))]
contam_rows <- contam_rows[sample_id %in% base_ann_df$sample_id & min_cov > JACCARD_OPTIMAL_CUTOFF]
supp_wide <- data.table::dcast(contam_rows, Reference ~ sample_id, value.var = "Coverage_est",
                               fun.aggregate = sum, fill = 0)
supp_bac <- as.matrix(supp_wide[, -1]); rownames(supp_bac) <- supp_wide$Reference
supp_tax <- unique(contam_rows[, .(reference = Reference,
                                   phylum = str_remove(phylum, "^p__"),
                                   genus = str_remove(genus, "^g__"),
                                   species = str_remove(species, "^s__"))])
supp_tax[genus == "" | is.na(genus), genus := "Unclassified"]
stopifnot(!anyDuplicated(supp_tax$reference), !anyNA(supp_tax$phylum))
supp_tax[phylum == "", phylum := "Unclassified"]
cat("  Supp contaminant heatmap:", nrow(supp_bac), "references above min_cov >",
    JACCARD_OPTIMAL_CUTOFF, "(", paste(names(table(unique(contam_rows[, .(Reference, source)])$source)),
                                  table(unique(contam_rows[, .(Reference, source)])$source),
                                  sep = " = ", collapse = "; "), ")\n")
build_relabund_heatmap(
  supp_bac, base_euk[, intersect(colnames(base_euk), colnames(supp_bac))],
  ann_df = base_ann_df, meta_df = meta, gca_tax_df = as_tibble(supp_tax),
  fname = "supp2_shotgun_contaminants",
  ref_tree = NULL, keep_refs = rownames(supp_bac), split_by = "species",
  row_groups = with(unique(contam_rows[, .(Reference, source)]),
                    factor(setNames(c(decontam = "decontam (blanks)",
                                      curated = "Manual curation")[source], Reference),
                           levels = c("decontam (blanks)", "Manual curation"))),
  include_euk = FALSE, show_row_names = nrow(supp_bac) < 100
)

# Main figure — baseline with phylogenetic tree
build_relabund_heatmap(
  base_bac, base_euk[, intersect(colnames(base_euk), colnames(base_bac))],
  ann_df = base_ann_df, meta_df = meta, gca_tax_df = gca_tax,
  fname = "05_fig1_coverage_heatmap_baseline",
  ref_tree = gtdb_ref_tree
)

# OG version — baseline, no tree (hierarchical clustering + eukaryotes + organism split)
build_relabund_heatmap(
  base_bac, base_euk[, intersect(colnames(base_euk), colnames(base_bac))],
  ann_df = base_ann_df, meta_df = meta, gca_tax_df = gca_tax,
  fname = "05_fig1_coverage_heatmap_baseline_OG",
  ref_tree = NULL
)


# ---- 05b  ggtree version — rectangular tree + gheatmap ----
cat("  Building ggtree heatmap version …\n")
{
  # Prepare bacteria-only data for ggtree version
  bac_refs_gt <- rownames(base_bac)
  btax_gt <- gca_tax %>%
    filter(reference %in% bac_refs_gt) %>%
    arrange(match(reference, bac_refs_gt))
  miss_gt <- setdiff(bac_refs_gt, btax_gt$reference)
  if (length(miss_gt) > 0)
    btax_gt <- bind_rows(btax_gt,
      tibble(reference = miss_gt, phylum = "Unclassified",
             genus = "Unclassified", species = ""))
  btax_gt <- btax_gt %>% arrange(match(reference, bac_refs_gt))
  has_name_gt <- !(btax_gt$genus == "Unclassified" &
                     (btax_gt$species == "" | is.na(btax_gt$species)))
  bac_refs_gt <- bac_refs_gt[has_name_gt]
  btax_gt     <- btax_gt[has_name_gt, ]

  # Keep only taxa above threshold (normalize to RA first)
  base_ann_gt <- tibble(sample_id = colnames(base_bac)) %>%
    mutate(loccode = str_extract(sample_id, "(?<=_)[A-Z][0-9]+[A-D](?=_)")) %>%
    inner_join(meta, by = "loccode")
  gt_cs <- colSums(base_bac); gt_cs[gt_cs == 0] <- 1
  gt_ra <- sweep(base_bac, 2, gt_cs, "/")
  keep_gt <- apply(gt_ra[bac_refs_gt, ], 1, max) > 0.001 &
    rowSums(base_bac[bac_refs_gt, ] > 0) >= 2
  bac_refs_gt <- bac_refs_gt[keep_gt]
  btax_gt     <- btax_gt[keep_gt, ]
  bac_lbl_gt  <- if_else(btax_gt$species == "" | is.na(btax_gt$species),
                          btax_gt$genus, btax_gt$species)

  # Map to tree
  gca_r <- bac_refs_gt[grepl("^GCA_", bac_refs_gt)]
  gcf_r <- bac_refs_gt[grepl("^GCF_", bac_refs_gt)]
  tree_ids_gt <- c(setNames(paste0("GB_", gca_r), gca_r),
                   setNames(paste0("RS_", gcf_r), gcf_r))
  in_tree_gt <- tree_ids_gt[tree_ids_gt %in% gtdb_ref_tree$tip.label]

  if (length(in_tree_gt) >= 10) {
    gt_tree <- keep.tip(gtdb_ref_tree, unname(in_tree_gt))

    # Build explicit tip metadata from GTDB tip IDs so labels, taxonomy, and order
    # stay synchronized with the original phylogenetic tree.
    tip_map <- tibble(
      tip_id = gt_tree$tip.label,
      reference = names(in_tree_gt)[match(gt_tree$tip.label, unname(in_tree_gt))]
    ) %>%
      mutate(
        display_label = bac_lbl_gt[match(reference, bac_refs_gt)],
        phylum = btax_gt$phylum[match(reference, bac_refs_gt)]
      )
    tip_map$display_label <- make.unique(tip_map$display_label, sep = " ")
    tip_map$phylum[is.na(tip_map$phylum) | tip_map$phylum == ""] <- "Unclassified"

    # Color branches by GTDB phylum using original tree tip IDs.
    phy_grps <- split(tip_map$tip_id, tip_map$phylum)
    gt_tree <- groupOTU(gt_tree, phy_grps, group_name = "phylum")
    otu_lvls <- levels(fortify(gt_tree)$phylum)
    otu_cols <- c("0" = "grey70")
    for (ph in setdiff(otu_lvls, "0"))
      otu_cols[ph] <- if (ph %in% names(phylum_pal)) phylum_pal[ph] else "#AAAAAA"
    gt_tree$tip.label <- tip_map$display_label

    # Build full per-sample heatmap matrix, ordered by kit then species
    samp_ord <- base_ann_gt %>%
      arrange(kit_full, sp_short, sample_id) %>%
      pull(sample_id)
    samp_ord <- intersect(samp_ord, colnames(base_bac))

    full_hm <- base_bac[tip_map$reference, samp_ord, drop = FALSE]
    rownames(full_hm) <- tip_map$display_label
    # Enforce tree tip order for heatmap rows.
    full_hm <- full_hm[gt_tree$tip.label, , drop = FALSE]
    # Normalize to RA per sample
    hm_cs <- colSums(full_hm); hm_cs[hm_cs == 0] <- 1
    full_hm <- sweep(full_hm, 2, hm_cs, "/")
    full_hm <- log10(full_hm + 1e-6)
    colnames(full_hm) <- NULL

    n_tips <- length(gt_tree$tip.label)
    p_gt <- ggtree(gt_tree, mapping = aes(color = phylum),
                   layout = "rectangular", linewidth = 0.3) +
      geom_tiplab(size = 2.1, offset = 0.001, fontface = "italic",
                  color = "black") +
      scale_color_manual(values = otu_cols, name = "Phylum",
                         breaks = setdiff(otu_lvls, "0")) +
      hexpand(0.6)

    p_gt2 <- gheatmap(p_gt, full_hm, offset = 0.15, width = 0.6,
                      colnames = FALSE,
                      color = NA) +
      scale_fill_gradient2(low = "#F7F7F7", mid = "#91C4E8", high = "#2C5F8A",
                           midpoint = -3, name = "log10(rel.\nabund.)") +
      theme(legend.position = "right",
            legend.text = element_text(size = 6),
            legend.title = element_text(size = 7),
            legend.key.size = unit(0.4, "cm"))

    fig_h_gt <- max(10, min(30, 2 + n_tips * 0.12))
    ggsave(file.path(plot_dir, "05b_fig1_ggtree_heatmap.pdf"),
           p_gt2, width = 18, height = fig_h_gt, limitsize = FALSE)
    cat("  Saved: 05b_fig1_ggtree_heatmap (",
        n_tips, "tips,", length(samp_ord), "samples )\n")
  }
}


# ---- 07  (removed — genus bars dropped) ----


# ======================================================================
# FIGURE 2 — MAG Recovery (4 panels)
# ======================================================================
cat("Figure 2 panels …\n")

# ---- 09  Assembly quality (logged axes) ----
asm_long <- asm_post %>%
  pivot_longer(c(n_contigs, n50, total_size),
               names_to = "metric", values_to = "value") %>%
  mutate(metric = case_when(
    metric == "n_contigs"  ~ "Number of contigs",
    metric == "n50"        ~ "N50 (bp)",
    metric == "total_size" ~ "Total assembly size (bp)"
  ))

p09 <- ggplot(asm_long, aes(x = kit_full, y = value, fill = kit_full)) +
  geom_violin(alpha = 0.2, color = NA) +
  geom_quasirandom(aes(color = species), size = 2, alpha = 0.7, width = 0.3) +
  stat_summary(fun = median, geom = "crossbar", width = 0.5,
               linewidth = 0.6, color = "black") +
  scale_fill_manual(values = kit_fill, guide = "none") +
  scale_color_manual(values = species_fill) +
  scale_y_log10(labels = label_comma()) +
  facet_wrap(~ metric, scales = "free_y") +
  labs(x = NULL, y = NULL, color = "Species") +
  theme_tfp(base_size = 16) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1, size = 11),
        axis.text.y = element_text(size = 10),
        strip.text = element_text(size = 14),
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 11))
save_gg("supp7a_assembly_quality", p09, w = 14, h = 5)

# ---- 10  MAG recovery rate (one row) ----
mag_locs <- mags_post %>% distinct(loccode)
all_locs <- asm_post %>%
  distinct(loccode, kit, kit_full, species, sp_short) %>%
  mutate(has_mag = loccode %in% mag_locs$loccode)

recovery <- all_locs %>%
  group_by(kit_full, sp_short) %>%
  summarise(pct = mean(has_mag) * 100, n = n(), .groups = "drop") %>%
  mutate(sp_short = factor(sp_short, levels = species_order))
stopifnot(!anyNA(recovery$sp_short))

p10 <- ggplot(recovery, aes(x = kit_full, y = pct, fill = kit_full)) +
  geom_col(alpha = 0.8, width = 0.7) +
  geom_text(aes(label = sprintf("%.0f%%\n(n=%d)", pct, n)),
            vjust = -0.1, size = 3.6) +
  facet_wrap(~ sp_short, nrow = 1) +
  scale_fill_manual(values = kit_fill, guide = "none") +
  scale_y_continuous(breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0.25))) +
  labs(x = NULL, y = "% extracts with \u22651 medium- or\nhigh-quality bacterial bin") +
  theme_tfp(base_size = 16) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        axis.text.y = element_text(size = 10),
        strip.text = element_text(size = 13))
save_gg("supp7b_mag_recovery_rate", p10, w = 16, h = 5)

# ---- 11  Completeness vs contamination — all sources, faceted by species ----
qual_rects <- tibble(
  xmin = c(90, 50, 0,  90, 50),
  xmax = c(100, 90, 50, 100, 90),
  ymin = c(0,   0,  0,  5,   5),
  ymax = c(5,   5,  5,  10,  10),
  qual = c("High", "Medium", "Low", "Medium", "Low")
)
qual_cols <- c(High = "#2ca02c", Medium = "#ff7f0e", Low = "#d62728")
qual_labels <- tibble(
  x = c(95, 70, 25, 95, 70), y = c(2.5, 2.5, 2.5, 7.5, 7.5),
  label = c("High", "Med", "Low", "Med", "Low")
)

# ---- 12  MAG tree — tips labelled, branches by phylum, two gheatmaps ----
cat("  Building MAG tree …\n")
tree <- read.tree(file.path(data_dir, "mags", "gtdbtk.bac120.classify.tree"))

# Bacterial cluster representatives only (host-derived clusters are dropped).
reps <- unique(mag_clusters[bacterial == TRUE, representative])
missing_tips <- setdiff(reps, tree$tip.label)
if (length(missing_tips)) stop("Bacterial MAG representatives missing from the GTDB-Tk tree: ",
                               paste(missing_tips, collapse = ", "))
reps_in_tree <- reps

# No contaminant filtering here: contaminants are defined and removed only in
# scripts/run_decontam.R, and contaminant MAGs (e.g. Cutibacterium acnes) are shown.

cat("    ", length(reps_in_tree), "of", length(reps),
    "derep reps found in GTDB-Tk tree\n")

if (length(reps_in_tree) >= 3) {
  pruned <- keep.tip(tree, reps_in_tree)

  rep_tax <- gtdbtk %>%
    filter(user_genome %in% reps_in_tree) %>%
    select(user_genome, classification, gtdb_phylum, gtdb_species) %>%
    rename(label = user_genome, phylum = gtdb_phylum) %>%
    mutate(
      gtdb_genus = str_extract(classification, "(?<=g__)[^;]*"),
      tip_label = case_when(
        !is.na(gtdb_species) & gtdb_species != "" ~ gtdb_species,
        !is.na(gtdb_genus) & gtdb_genus != ""     ~ paste0(gtdb_genus, " sp."),
        !is.na(phylum) & phylum != ""             ~ phylum,
        TRUE                                       ~ NA_character_
      )
    ) %>%
    select(label, phylum, tip_label)

  miss_t <- setdiff(reps_in_tree, rep_tax$label)
  if (length(miss_t)) stop("MAG tree tips without GTDB-Tk taxonomy: ", paste(miss_t, collapse = ", "))
  if (anyNA(rep_tax$tip_label)) stop("MAG tree tips with no species, genus or phylum: ",
                                     paste(rep_tax$label[is.na(rep_tax$tip_label)], collapse = ", "))

  # Rename tree tips to taxonomy labels (make unique)
  phy_map  <- setNames(rep_tax$phylum, rep_tax$label)
  orig_tips <- pruned$tip.label
  raw_labels <- rep_tax$tip_label[match(orig_tips, rep_tax$label)]
  stopifnot(!anyNA(raw_labels))
  unique_labels <- make.unique(raw_labels, sep = " ")
  name_map <- setNames(unique_labels, orig_tips)
  pruned$tip.label <- unique_labels

  tree_phyla <- unique(rep_tax$phylum)
  tree_phy_pal <- phylum_pal[intersect(tree_phyla, names(phylum_pal))]
  extra_ph_tree <- setdiff(tree_phyla, names(tree_phy_pal))
  if (length(extra_ph_tree) > 0)
    tree_phy_pal <- c(tree_phy_pal,
                      setNames(rep("#AAAAAA", length(extra_ph_tree)), extra_ph_tree))

  kit_short <- setNames(kit_order, kit_order)

  kit_hm <- derep_map %>%
    filter(representative %in% orig_tips) %>%
    distinct(representative, kit_full) %>%
    mutate(kit_lab = kit_short[as.character(kit_full)]) %>%
    select(representative, kit_lab) %>%
    mutate(val = 1L) %>%
    pivot_wider(names_from = kit_lab, values_from = val, values_fill = 0L) %>%
    mutate(representative = name_map[representative]) %>%
    column_to_rownames("representative")
  kit_short_order <- kit_short[kit_order]
  for (k in setdiff(kit_short_order, colnames(kit_hm))) kit_hm[[k]] <- 0L
  kit_hm <- kit_hm[, kit_short_order, drop = FALSE]

  sp_hm <- derep_map %>%
    filter(representative %in% orig_tips) %>%
    distinct(representative, sp_short) %>%
    select(representative, sp_short) %>%
    mutate(val = 1L) %>%
    pivot_wider(names_from = sp_short, values_from = val, values_fill = 0L) %>%
    mutate(representative = name_map[representative]) %>%
    column_to_rownames("representative")

  stopifnot(all(colnames(sp_hm) %in% species_order))
  sp_hm <- sp_hm[, intersect(species_order, colnames(sp_hm)), drop = FALSE]
  # Genus-only column labels: the full host names do not fit under the heatmap.
  colnames(sp_hm) <- word(colnames(sp_hm), 1)
  stopifnot(!anyDuplicated(colnames(sp_hm)))

  shared_rows <- intersect(rownames(kit_hm), rownames(sp_hm))
  shared_rows <- intersect(shared_rows, pruned$tip.label)

  # Phylum-based branch coloring via groupOTU (propagates to ancestors)
  tip_phyla <- phy_map[orig_tips]
  names(tip_phyla) <- unique_labels
  stopifnot(!anyNA(tip_phyla))
  phy_groups <- split(names(tip_phyla), tip_phyla)
  pruned <- groupOTU(pruned, phy_groups, group_name = "phylum")

  # Build color map: "0" = mixed/root branches
  otu_levels <- levels(fortify(pruned)$phylum)
  otu_colors <- c("0" = "grey60")
  for (ph in setdiff(otu_levels, "0")) {
    otu_colors[ph] <- if (ph %in% names(tree_phy_pal)) tree_phy_pal[ph] else "#AAAAAA"
  }

  # Proportional offsets from tree x-range
  td <- fortify(pruned)
  max_x <- max(td$x, na.rm = TRUE)
  label_off <- max_x * 0.01
  hm1_off   <- max_x * 0.35
  hm2_off   <- max_x * 0.55

  p_tree <- ggtree(pruned, mapping = aes(color = phylum),
                   layout = "rectangular") +
    geom_tree(linewidth = 0.5) +
    geom_tiplab(size = 3.2, offset = label_off, fontface = "italic",
                color = "black") +
    scale_color_manual(values = otu_colors, name = "Phylum",
                       breaks = setdiff(otu_levels, "0")) +
    hexpand(0.55)

  p1 <- gheatmap(p_tree, kit_hm[shared_rows, , drop = FALSE],
                 offset = hm1_off, width = 0.15,
                 colnames_angle = 90, font.size = 3.5,
                 color = "grey70", hjust = 1,
                 colnames_offset_y = 0.5) +
    scale_fill_gradient(low = "white", high = "#2C5F8A", guide = "none") +
    new_scale_fill()

  p2 <- gheatmap(p1, sp_hm[shared_rows, , drop = FALSE],
                 offset = hm2_off, width = 0.15,
                 colnames_angle = 90, font.size = 3.5,
                 color = "grey70", hjust = 1,
                 colnames_offset_y = 0.5) +
    scale_fill_gradient(low = "white", high = "#D95F02", guide = "none") +
    vexpand(0.22, direction = -1) +
    theme(legend.position  = "bottom",
          legend.box       = "horizontal",
          legend.key.size  = unit(0.3, "cm"),
          legend.text      = element_text(size = 9),
          legend.title     = element_text(size = 10),
          axis.text = element_text(size = 10))

  p12 <- p2
  ggsave(file.path(plot_dir, "supp7d_mag_tree.pdf"), p12,
         width = 10, height = 6, limitsize = FALSE)
  ggsave(file.path(plot_dir, "supp7d_mag_tree.png"), p12,
         width = 10, height = 6, dpi = 300, limitsize = FALSE)
  cat("  Saved: 12_fig2d_mag_tree\n")
} else {
  stop("Too few dereplicated representatives (", length(reps_in_tree),
       ") found in the GTDB-Tk tree to draw the MAG tree panel")
}


mag_scatter <- all_mags %>%
  mutate(input_mag = paste0(source, "--", sample_bin)) %>%
  distinct(input_mag, .keep_all = TRUE) %>%
  inner_join(derep_map %>% distinct(input_mag, representative), by = "input_mag") %>%
  filter(!is.na(completeness), !is.na(contamination), !is.na(species), !is.na(kit_full))

cat("  MAG scatter points:", nrow(mag_scatter), "\n")

p_mag_scatter_shaded <- ggplot(mag_scatter, aes(completeness, contamination)) +
  geom_rect(data = qual_rects, inherit.aes = FALSE,
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = qual),
            alpha = 0.10) +
  geom_text(data = qual_labels, inherit.aes = FALSE,
            aes(x = x, y = y, label = label), color = "grey60",
            size = 4, fontface = "bold") +
  geom_hline(yintercept = c(5, 10), linetype = "dashed", alpha = 0.4) +
  geom_vline(xintercept = c(50, 90), linetype = "dashed", alpha = 0.4) +
  geom_point(aes(color = kit_full), size = 2, alpha = 0.7) +
  scale_fill_manual(values = qual_cols, guide = "none") +
  scale_color_manual(values = kit_fill) +
  facet_wrap(~ species, nrow = 1) +
  labs(x = "Completeness (%)", y = "Contamination (%)",
       color = "Kit") +
  theme_tfp(base_size = 16) +
  theme(axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10),
        strip.text = element_text(size = 13),
        legend.position = "bottom",
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 11))
save_gg("supp7c_mag_quality_scatter", p_mag_scatter_shaded, w = 18, h = 5)

# ---- 27  Coverage dotplot (baseline only) for coral-associated taxa ----
coverage_targets <- tibble(
  taxon_label = c(
    "Endozoicomonas spp.",
    "Vibrio diazotrophicus",
    "Vibrio coralliilyticus"
  ),
  pattern = c(
    "^s__Endozoicomonas\\b|^s__Endozoicomonas_",
    "^s__Vibrio diazotrophicus($|_)",
    "^s__Vibrio coralliilyticus($|_)"
  )
)

coverage_dot <- map2_dfr(
  coverage_targets$taxon_label,
  coverage_targets$pattern,
  function(lbl, rx) {
    bac_base_unfiltered %>%
      filter(str_detect(species, regex(rx, ignore_case = TRUE))) %>%
      mutate(taxon_label = lbl)
  }
) %>%
  mutate(
    sample_id = str_remove(sample_id, "^filtered_"),
    loccode = str_extract(sample_id, "(?<=_)[A-Z][0-9]+[A-D](?=_)")
  ) %>%
  inner_join(meta %>% select(loccode, kit_full), by = "loccode") %>%
  inner_join(depth_by_loc, by = "loccode") %>%
  select(sample_id, kit_full, taxon_label, seq_depth,
         Proportion_covered, Unique_proportion_covered, Adamantium_prop) %>%
  pivot_longer(
    cols = c(Proportion_covered, Unique_proportion_covered, Adamantium_prop),
    names_to = "coverage_type",
    values_to = "coverage_value"
  ) %>%
  mutate(
    coverage_type = recode(
      coverage_type,
      Proportion_covered = "Total",
      Unique_proportion_covered = "Unique",
      Adamantium_prop = "Ultra-unique"
    ),
    coverage_type = factor(coverage_type, levels = c("Total", "Unique", "Ultra-unique")),
    coverage_depth_norm = if_else(seq_depth > 0, coverage_value / seq_depth, 0)
  ) %>%
  mutate(
    taxon_label = factor(
      taxon_label,
      levels = rev(coverage_targets$taxon_label)
    )
  )

make_cov_dotplot <- function(df, x_lab, x_mode = c("depth_norm", "raw_coverage"),
                             add_threshold_line = FALSE, show_size_legend = FALSE) {
  x_mode <- match.arg(x_mode)
  x_aes <- if (x_mode == "raw_coverage") "coverage_value" else "coverage_depth_norm"

  ggplot(df,
         aes(x = .data[[x_aes]], y = taxon_label, color = kit_full, size = seq_depth)) +
    {
      if (add_threshold_line) {
        geom_vline(xintercept = 0.001, linetype = "dotted", color = "grey60", linewidth = 0.5)
      }
    } +
    geom_point(alpha = 0.7, position = position_jitter(height = 0.12, width = 0)) +
    scale_color_manual(values = kit_fill) +
    {
      if (x_mode == "raw_coverage") {
        scale_x_continuous(labels = scales::label_number(accuracy = 0.001))
      } else {
        scale_x_continuous(labels = scales::label_scientific())
      }
    } +
    scale_size_continuous(
      trans = "log10",
      range = c(1, 4.2),
      labels = scales::label_comma(),
      name = "Sequencing depth"
    ) +
    scale_y_discrete(expand = expansion(add = 0.06)) +
    labs(
      x = x_lab,
      y = NULL,
      color = "Kit"
    ) +
    theme_tfp() +
    theme(
      legend.position = "bottom",
      axis.title = element_text(size = 8),
      axis.text = element_text(size = 7),
      legend.title = element_text(size = 8),
      legend.text = element_text(size = 6.5),
      panel.spacing = grid::unit(1.2, "mm"),
      plot.margin = margin(1, 2, 1, 2)
    ) +
    guides(
      color = "none",
      size = if (show_size_legend) guide_legend(order = 1) else "none"
    )
}

coverage_dot_total <- coverage_dot %>% filter(coverage_type == "Total")
coverage_dot_adam <- coverage_dot %>% filter(coverage_type == "Ultra-unique")

p27 <- make_cov_dotplot(
  coverage_dot_adam,
  "Genomic Coverage (Unique Regions)",
  x_mode = "raw_coverage",
  add_threshold_line = TRUE,
  show_size_legend = TRUE
)
save_gg("27_fig3_coverage_dotplot", p27, w = 12, h = 6)

p27_total <- make_cov_dotplot(
  coverage_dot_total,
  "Total Coverage / Sequencing Depth",
  x_mode = "depth_norm",
  add_threshold_line = FALSE,
  show_size_legend = FALSE
)
save_gg("27b_supp_total_coverage_dotplot",
        p27_total + theme(plot.margin = margin(14, 5.5, 5.5, 5.5)), w = 12, h = 1.7)

# ======================================================================
# SUPPLEMENTARY FIGURES
# ======================================================================
cat("Supplementary figures …\n")

# ---- S1  Total reads per sample, faceted by species ----
read_ord_sp <- reads %>%
  arrange(species, kit_full, desc(count)) %>% pull(sample_id)

pS1 <- reads %>%
  mutate(sample_id = factor(sample_id, levels = read_ord_sp)) %>%
  ggplot(aes(x = sample_id, y = count, fill = kit_full)) +
  geom_col(width = 0.85) +
  facet_grid(~ species, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = kit_fill) +
  scale_y_continuous(labels = label_comma()) +
  labs(x = NULL, y = "Read count", fill = "DNA extraction kit") +
  theme_tfp() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
save_gg("13_supp_total_reads_by_species", pS1, w = 14, h = 4)

# ---- S2  Shannon by kit, faceted by species ----
pS2 <- ggplot(div_df, aes(x = kit_full, y = shannon, fill = kit_full)) +
  geom_violin(alpha = 0.2, color = NA) +
  geom_quasirandom(size = 2, alpha = 0.7, color = "black", width = 0.3) +
  stat_summary(fun = median, geom = "crossbar", width = 0.5,
               linewidth = 0.6, color = "black") +
  scale_fill_manual(values = kit_fill, guide = "none") +
  facet_wrap(~ species, nrow = 1) +
  labs(x = NULL, y = "Shannon diversity (H')") +
  theme_tfp() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6.5))
save_gg("14_supp_shannon_by_species", pS2, w = 16, h = 5)

# ---- S3  Main PCoA (kit + species) ----
perm_lab <- sprintf(
  "PERMANOVA: kit R\u00b2 = %.3f (p = %.3f), species R\u00b2 = %.3f (p = %.3f)",
  perm_res$R2[1], perm_res$`Pr(>F)`[1],
  perm_res$R2[2], perm_res$`Pr(>F)`[2]
)

pS3 <- ggplot(pcoa_df, aes(PC1, PC2, color = kit_full, shape = species)) +
  geom_point(size = 2.5, alpha = 0.7) +
  stat_ellipse(aes(group = kit_full), type = "t", level = 0.68, linewidth = 0.6) +
  scale_color_manual(values = kit_fill) +
  scale_shape_manual(values = species_shapes) +
  labs(x = sprintf("PCoA 1 (%.1f%%)", pcoa_var[1]),
       y = sprintf("PCoA 2 (%.1f%%)", pcoa_var[2]),
       color = "Kit", shape = "Species",
       caption = perm_lab) +
  theme_tfp()
save_gg("15_supp_pcoa_main", pS3, w = 9, h = 6)

# ---- S4  MAG count per sample ----
mag_counts <- mags_post %>% count(loccode, name = "n_mags")
all_mag_counts <- asm_post %>%
  distinct(loccode, kit, kit_full, species, sp_short) %>%
  left_join(mag_counts, by = "loccode") %>%
  mutate(n_mags = replace_na(n_mags, 0L))

pS4 <- ggplot(all_mag_counts, aes(x = kit_full, y = n_mags, fill = kit_full)) +
  geom_violin(alpha = 0.2, color = NA) +
  geom_quasirandom(aes(color = species), size = 2, alpha = 0.7, width = 0.3) +
  stat_summary(fun = median, geom = "crossbar", width = 0.5,
               linewidth = 0.6, color = "black") +
  scale_fill_manual(values = kit_fill, guide = "none") +
  scale_color_manual(values = species_fill) +
  labs(x = NULL, y = "Quality MAGs per sample", color = "Species") +
  theme_tfp() +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))
save_gg("16_supp_mag_count_per_sample", pS4, w = 8, h = 5)

# ---- S5  Completeness vs contamination by source ----
pS5 <- ggplot(all_mags, aes(completeness, contamination)) +
  geom_point(aes(color = kit_full, shape = species), size = 2, alpha = 0.6) +
  geom_hline(yintercept = c(5, 10), linetype = "dashed", alpha = 0.4) +
  geom_vline(xintercept = c(50, 90), linetype = "dashed", alpha = 0.4) +
  scale_color_manual(values = kit_fill) +
  scale_shape_manual(values = species_shapes) +
  facet_wrap(~ factor(source, levels = c("baseline","filtered","coassembly"))) +
  labs(x = "Completeness (%)", y = "Contamination (%)",
       color = "Kit", shape = "Species") +
  theme_tfp()
save_gg("17_supp_comp_vs_contam_by_source", pS5, w = 14, h = 5)


# ---- S7  Eukaryotic reference coverage heatmap ----
euk_ann <- tibble(sample_id = colnames(base_euk)) %>%
  mutate(loccode = str_extract(sample_id, "(?<=_)[A-Z][0-9]+[A-D](?=_)")) %>%
  inner_join(meta, by = "loccode") %>%
  arrange(match(sample_id, colnames(base_euk)))

clean_euk <- function(x) {
  sapply(str_split(x, "_"), function(p) paste(p[1:min(2, length(p))], collapse = " "))
}

euk_mat <- base_euk
euk_totals <- colSums(euk_mat)
euk_rel <- sweep(euk_mat, 2, pmax(euk_totals, 1e-10), "/")
rownames(euk_rel) <- clean_euk(rownames(base_euk))

ha_euk_top <- HeatmapAnnotation(
  Kit     = euk_ann$kit_full,
  Species = euk_ann$sp_short,
  col = list(Kit = kit_fill, Species = species_colors),
  show_annotation_name = TRUE
)

ht_euk <- Heatmap(
  euk_rel, name = "Relative\nabundance",
  col = colorRamp2(c(0, 0.4, 0.8), c("white", "#91C4E8", "#2C5F8A")),
  top_annotation    = ha_euk_top,
  show_column_names = FALSE,
  cluster_rows      = FALSE,
  cluster_columns   = TRUE,
  row_names_side    = "left",
  row_names_gp      = gpar(fontsize = 9, fontface = "italic")
)

pdf(file.path(plot_dir, "19_supp_euk_reference_heatmap.pdf"), width = 14, height = 5)
draw(ht_euk, merge_legend = TRUE)
invisible(dev.off())
cat("  Saved: 19_supp_euk_reference_heatmap\n")

# ---- S8  Circular tree of alignment-detected species, branches by phylum ----
cat("  Building reference species tree …\n")
gtdb_tree <- gtdb_r232_tree

# Map xtree references to GTDB tree tip names (GB_GCA_... or RS_GCF_...)
ref_names  <- rownames(base_bac)
gca_refs   <- ref_names[grepl("^GCA_", ref_names)]
gcf_refs   <- ref_names[grepl("^GCF_", ref_names)]
tree_match <- c(
  setNames(paste0("GB_", gca_refs), gca_refs),
  setNames(paste0("RS_", gcf_refs), gcf_refs)
)
in_tree    <- tree_match[tree_match %in% gtdb_tree$tip.label]
cat("    ", length(in_tree), "of", length(ref_names),
    "alignment refs matched in GTDB tree\n")

if (length(in_tree) >= 10) {
  ref_tree <- keep.tip(gtdb_tree, unname(in_tree))

  # Build tip labels: species name from gca_tax
  ref_to_tip <- setNames(names(in_tree), unname(in_tree))
  tip_tax <- gca_tax %>%
    filter(reference %in% names(in_tree)) %>%
    mutate(tip = tree_match[reference]) %>%
    select(tip, phylum, genus, species)

  tip_labels <- tibble(tip = ref_tree$tip.label) %>%
    left_join(tip_tax, by = "tip") %>%
    mutate(
      label = case_when(
        !is.na(species) & species != "" ~ species,
        !is.na(genus) & genus != ""     ~ paste0(genus, " sp."),
        TRUE                            ~ tip
      ),
      phylum = if_else(is.na(phylum) | phylum == "", "Unclassified", phylum)
    )

  ref_tree$tip.label <- make.unique(tip_labels$label, sep = " ")

  # Phylum groupOTU for branch coloring
  phy_grp <- split(ref_tree$tip.label,
                   tip_labels$phylum[match(ref_tree$tip.label,
                     make.unique(tip_labels$label, sep = " "))])
  ref_tree <- groupOTU(ref_tree, phy_grp, group_name = "phylum")
  otu_lvls <- levels(fortify(ref_tree)$phylum)
  otu_cols <- c("0" = "grey70")
  for (ph in setdiff(otu_lvls, "0")) {
    otu_cols[ph] <- if (ph %in% names(phylum_pal)) phylum_pal[ph] else "#AAAAAA"
  }

  p_reftree <- ggtree(ref_tree, mapping = aes(color = phylum),
                       layout = "circular", linewidth = 0.3) +
    geom_tiplab(size = 2.1, offset = 0.01, fontface = "italic",
                color = "black") +
    scale_color_manual(values = otu_cols, name = "Phylum",
                       breaks = setdiff(otu_lvls, "0")) +
    theme(legend.position = "right",
          legend.text = element_text(size = 6),
          legend.title = element_text(size = 7),
          legend.key.size = unit(0.3, "cm"))

  ggsave(file.path(plot_dir, "23_supp_reference_species_tree.pdf"),
         p_reftree, width = 14, height = 14, limitsize = FALSE)
  cat("  Saved: 23_supp_reference_species_tree\n")
} else {
  cat("  Skipping reference tree: too few matches\n")
}

# ---- 24  PERMANOVA R² across taxonomic ranks ----
cat("  Building PERMANOVA rank plot …\n")

rank_order <- c("Phylum", "Class", "Order", "Family", "Genus", "Species")
perm_plot_df <- all_rank_perm %>%
  mutate(rank = factor(str_to_title(rank), levels = rank_order))

# Panel A: Global — kit vs species R²
global_perm <- perm_plot_df %>%
  filter(coral_sp == "Global") %>%
  mutate(term = str_to_title(term))

p24a <- ggplot(global_perm, aes(x = rank, y = R2, color = term, group = term)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 3) +
  geom_text(aes(label = sprintf("%.2f", R2)), vjust = -1, size = 3,
            show.legend = FALSE) +
  scale_color_manual(values = c(Kit = "#E64B35", Species = "#4DBBD5")) +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent_format()) +
  labs(x = "Taxonomic rank", y = expression(R^2),
       title = "Global PERMANOVA: kit vs coral species",
       color = "Term") +
  theme_tfp() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

# Panel B: Per-species kit R² across ranks
persp_perm <- perm_plot_df %>%
  filter(coral_sp != "Global", term == "kit")

p24b <- ggplot(persp_perm, aes(x = rank, y = R2, color = coral_sp,
                                group = coral_sp)) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 2.5) +
  scale_color_manual(values = species_fill) +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent_format()) +
  labs(x = "Taxonomic rank", y = expression(Kit~R^2),
       title = "Per-species PERMANOVA: kit effect",
       color = "Coral species") +
  theme_tfp() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

p24 <- p24a | p24b
save_gg("24_supp_permanova_by_rank", p24, w = 12, h = 5)

# ---- 25  Presence/absence sensitivity across coverage metrics ----
cat("  Building P/A sensitivity plot …\n")

# SUPPFIG3 (coverage sensitivity). Rows: total genome, unique regions, highly unique regions.
supp2_rows <- c("Genome Coverage" = "Total genome coverage", "Unique regions" = "Unique regions",
                "Hyper-unique (Adamantium)" = "Highly unique regions")
pa_supp2 <- pa_sens %>%
  mutate(row = factor(supp2_rows[metric_label], levels = supp2_rows),
         cut_lab = factor(paste0(cutoff * 100, "%"), levels = paste0(cov_cutoffs * 100, "%")))
stopifnot(!anyNA(pa_supp2$row))
zero_hu10 <- pa_supp2 %>% filter(row == "Highly unique regions", cutoff == 0.1)
cat("  SUPPFIG3: samples with no bacteria at >10% highly unique coverage:",
    sum(zero_hu10$n_detected == 0), "of", nrow(zero_hu10),
    sprintf("(%.0f%%)", 100 * mean(zero_hu10$n_detected == 0)), "\n")
p25 <- ggplot(pa_supp2, aes(x = cut_lab, y = n_detected,
                            fill = kit_full)) +
  geom_boxplot(alpha = 0.7, outlier.size = 0.5, position = position_dodge(0.8)) +
  facet_grid(row ~ species, scales = "free_y") +
  scale_fill_manual(values = kit_fill) +
  labs(x = "Coverage cutoff (% of genome covered)",
       y = "Number of taxa detected per sample",
       fill = "Kit") +
  theme_tfp() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6),
        strip.text.y = element_text(size = 7))
save_gg("supp3_coverage_sensitivity", p25, w = 18, h = 10)

# Correlation: sequencing depth vs species detected (total coverage; with/without cutoff)
make_depth_species_df <- function(cutoff_val) {
  pa_sens %>%
    filter(metric_label == "Genome Coverage", cutoff == cutoff_val) %>%
    left_join(depth_by_loc, by = "loccode") %>%
    filter(!is.na(seq_depth), seq_depth > 0)
}

make_depth_plot <- function(df, y_lab) {
  rho <- suppressWarnings(cor(
    log10(df$seq_depth), df$n_detected,
    method = "spearman", use = "complete.obs"
  ))
  ggplot(df, aes(x = seq_depth, y = n_detected, color = kit_full)) +
    geom_point(alpha = 0.75, size = 2) +
    geom_smooth(method = "lm", se = TRUE, linewidth = 0.6, color = "black") +
    scale_color_manual(values = kit_fill) +
    scale_x_log10(labels = scales::label_comma()) +
    labs(
      x = "Sequencing depth (read count, log10 scale)",
      y = y_lab,
      color = "Kit",
      subtitle = sprintf("Spearman rho = %.2f", rho)
    ) +
    theme_tfp() +
    theme(legend.position = "bottom")
}

depth_species_001 <- make_depth_species_df(0.001)
depth_species_000 <- make_depth_species_df(0)

p29_left  <- make_depth_plot(depth_species_001, "# species detected (cutoff = 0.001)")
p29_right <- make_depth_plot(depth_species_000, "# species detected (no cutoff)")
p29 <- (p29_left + labs(tag = "A")) | (p29_right + labs(tag = "B")) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
save_gg("29_supp_depth_vs_species_cutoff001", p29, w = 14, h = 4.8)

# ---- 31  Supp: bacterial diversity vs sequencing depth and DNA yield ----
div_detect_001 <- pa_sens %>%
  filter(metric_label == "Genome Coverage", near(cutoff, 0.001)) %>%
  select(sample_id, n_detected_001 = n_detected)

div_corr <- div_df %>%
  select(sample_id, loccode, kit_full, species, richness, shannon) %>%
  left_join(div_detect_001, by = "sample_id") %>%
  left_join(depth_by_loc, by = "loccode") %>%
  left_join(dna_yield %>% select(loccode, dna_conc_ng_ul), by = "loccode")

make_div_scatter <- function(df, x_var, y_var, x_lab, y_lab, tag_lab) {
  x_sym <- rlang::sym(x_var)
  y_sym <- rlang::sym(y_var)

  dd <- df %>%
    filter(!is.na(!!x_sym), !is.na(!!y_sym))

  p <- ggplot(dd, aes(x = !!x_sym, y = !!y_sym, color = kit_full)) +
    geom_point(size = 1.8, alpha = 0.55) +
    geom_smooth(method = "lm", se = FALSE, color = "black",
                linewidth = 0.5, linetype = "dotted", alpha = 0.5) +
    facet_wrap(~ species, nrow = 1) +
    scale_color_manual(values = kit_fill) +
    labs(
      x = x_lab,
      y = y_lab,
      color = "Kit",
      tag = tag_lab
    ) +
    theme_tfp() +
    theme(
      legend.position = "bottom",
      axis.text = element_text(size = 7),
      axis.title = element_text(size = 8),
      legend.text = element_text(size = 6.5),
      strip.text = element_text(size = 6.5)
    )

  if (x_var == "seq_depth") {
    p <- p + scale_x_log10(labels = scales::label_comma())
  } else {
    p <- p + scale_x_continuous(labels = scales::label_number(accuracy = 0.1))
  }
  p
}

p31a <- make_div_scatter(
  div_corr, "seq_depth", "richness",
  "Sequencing depth (reads)", "Bacterial richness", "A"
)
p31b <- make_div_scatter(
  div_corr, "dna_conc_ng_ul", "richness",
  "DNA concentration (ng/uL)", "Bacterial richness", "B"
)
p31c <- make_div_scatter(
  div_corr, "seq_depth", "shannon",
  "Sequencing depth (reads)", "Shannon diversity", "C"
)
p31d <- make_div_scatter(
  div_corr, "dna_conc_ng_ul", "shannon",
  "DNA concentration (ng/uL)", "Shannon diversity", "D"
)
p31e <- make_div_scatter(
  div_corr, "seq_depth", "n_detected_001",
  "Sequencing depth (reads)", "# species detected (>0.001 coverage)", "E"
)
p31f <- make_div_scatter(
  div_corr, "dna_conc_ng_ul", "n_detected_001",
  "DNA concentration (ng/uL)", "# species detected (>0.001 coverage)", "F"
)

p31 <- (p31a | p31b) /
       (p31c | p31d) /
       (p31e | p31f) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
save_gg("31_supp_diversity_vs_depth_yield", p31, w = 18, h = 11)

# ---- 30  Supp: pilot shallow vs deep species-level correlations (6 paired samples) ----
pilot_pair_map <- bac_base %>%
  distinct(sample_id, loccode) %>%
  inner_join(
    meta %>% select(loccode, kit_full, coral_species = species),
    by = "loccode"
  ) %>%
  mutate(
    run_batch = case_when(
      str_detect(sample_id, "^M-23-39[0-9]{2}_") ~ "pilot",
      str_detect(sample_id, "^M-23-14[0-9]{3}_") ~ "deep135",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(run_batch))

pilot_pairs <- pilot_pair_map %>%
  group_by(loccode, kit_full, coral_species, run_batch) %>%
  summarise(
    sample_id = first(sample_id),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = run_batch,
    values_from = sample_id
  ) %>%
  filter(!is.na(pilot), !is.na(deep135)) %>%
  transmute(
    loccode,
    sample_pilot = pilot,
    sample_deep135 = deep135,
    kit_full,
    coral_species
  ) %>%
  distinct()

cat("  Pilot paired loccodes (pilot + deep135):", nrow(pilot_pairs), "\n")

pilot_species_cov <- bac_base %>%
  filter(sample_id %in% c(pilot_pairs$sample_pilot, pilot_pairs$sample_deep135)) %>%
  mutate(run_batch = case_when(
    sample_id %in% pilot_pairs$sample_pilot ~ "pilot",
    sample_id %in% pilot_pairs$sample_deep135 ~ "deep135",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(run_batch)) %>%
  group_by(loccode, sample_id, run_batch, species) %>%
  summarise(genome_cov = max(Proportion_covered, na.rm = TRUE), .groups = "drop") %>%
  mutate(genome_cov = if_else(is.finite(genome_cov), genome_cov, 0)) %>%
  ungroup()

pilot_cmp <- pilot_species_cov %>%
  select(loccode, species, run_batch, genome_cov) %>%
  pivot_wider(names_from = run_batch, values_from = genome_cov, values_fill = 0) %>%
  right_join(
    pilot_pairs %>% select(loccode, sample_pilot, sample_deep135, kit_full, coral_species),
    by = "loccode"
  ) %>%
  mutate(
    species = replace_na(species, "s__no_detected_species"),
    pa_pilot = pilot > 0,
    pa_deep = deep135 > 0,
    pa_class = case_when(
      pa_pilot & pa_deep ~ "present in both",
      pa_pilot & !pa_deep ~ "pilot only",
      !pa_pilot & pa_deep ~ "deep only",
      TRUE ~ "absent in both"
    ),
    species_label = str_remove(species, "^s__")
  ) %>%
  filter(pa_class != "absent in both")

pair_metrics <- pilot_cmp %>%
  group_by(loccode, kit_full, coral_species) %>%
  summarise(
    rho_cov = suppressWarnings(cor(log10(pilot + 1e-6), log10(deep135 + 1e-6),
                                   method = "spearman", use = "complete.obs")),
    jaccard_pa = if_else(sum(pa_pilot | pa_deep) > 0,
                         sum(pa_pilot & pa_deep) / sum(pa_pilot | pa_deep), NA_real_),
    .groups = "drop"
  ) %>%
  mutate(
    panel = paste0(
      loccode, " (", str_remove(coral_species, "^s__"), ", ", kit_strip_short[kit_full], ")\n",
      "Coverage rho=", sprintf("%.2f", rho_cov), "; PA J=", sprintf("%.2f", jaccard_pa)
    )
  )

pilot_cmp <- pilot_cmp %>%
  left_join(pair_metrics %>% select(loccode, panel), by = "loccode") %>%
  mutate(
    panel = factor(panel, levels = pair_metrics$panel[order(pair_metrics$coral_species, pair_metrics$kit_full)]),
    pa_class = factor(pa_class, levels = c("present in both", "pilot only", "deep only"))
  )

if (nrow(pilot_cmp) > 0) {
  p30 <- ggplot(pilot_cmp, aes(x = pilot + 1e-6, y = deep135 + 1e-6, color = pa_class)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey60", linewidth = 0.4) +
    geom_point(size = 1.6, alpha = 0.85) +
    geom_text_repel(
      aes(label = species_label),
      size = 1.9,
      alpha = 0.85,
      max.overlaps = Inf,
      box.padding = 0.15,
      point.padding = 0.12,
      force = 1.2,
      min.segment.length = 0,
      segment.color = "grey70",
      segment.size = 0.2
    ) +
    facet_wrap(~ panel, nrow = 2, scales = "fixed") +
    scale_x_log10(labels = scales::label_scientific(digits = 1)) +
    scale_y_log10(labels = scales::label_scientific(digits = 1)) +
    scale_color_manual(values = c(
      "present in both" = "#2C7BB6",
      "pilot only" = "#D7191C",
      "deep only" = "#FDAE61"
    )) +
    labs(
      x = "Species genomic coverage (pilot run)",
      y = "Species genomic coverage (deep batch 135)",
      color = "Presence/absence"
    ) +
    theme_tfp() +
    theme(
      strip.text = element_text(size = 6.5),
      legend.position = "bottom",
      legend.text = element_text(size = 6.5),
      axis.text = element_text(size = 6.5)
    )
} else {
  p30 <- ggplot() +
    annotate("text", x = 0.5, y = 0.5,
             label = "No matched pilot/deep pairs detected") +
    theme_void()
}
save_gg("30_supp_pilot_shallow_vs_deep_species_correlation", p30, w = 14, h = 7)

# Also: paired comparison — how many taxa are gained/lost between metrics
pa_wide <- pa_sens %>%
  filter(cutoff %in% c(0.001, 0.01, 0.05)) %>%
  select(sample_id, metric, cutoff, n_detected) %>%
  pivot_wider(names_from = metric, values_from = n_detected) %>%
  mutate(loccode = str_extract(sample_id, "(?<=_)[A-Z][0-9]+[A-D](?=_)")) %>%
  inner_join(meta, by = "loccode")

p25b <- ggplot(pa_wide, aes(x = Proportion_covered, y = Adamantium_prop,
                              color = kit_full)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = kit_fill) +
  facet_grid(species ~ paste0("Cutoff: ", cutoff * 100, "%")) +
  labs(x = "Taxa detected (Genome Coverage)", y = "Taxa detected (Adamantium)",
       color = "Kit") +
  theme_tfp() +
  theme(strip.text = element_text(size = 7))
save_gg("25b_supp_pa_breadth_vs_adamantium", p25b, w = 14, h = 10)

# Split sensitivity plot so Genome Coverage row can be combined with Fig 3.
p25_top <- ggplot(
  pa_sens %>% filter(metric_label == "Genome Coverage"),
  aes(x = factor(cutoff), y = n_detected, fill = kit_full)
) +
  geom_boxplot(alpha = 0.7, outlier.size = 0.5, position = position_dodge(0.8)) +
  facet_grid(~ species, scales = "free_y") +
  scale_fill_manual(values = kit_fill) +
  labs(
    x = "Total Coverage",
    y = "# of species",
    fill = "Kit"
  ) +
  theme_tfp() +
  theme(
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 7),
    axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1, size = 6.5),
    strip.text = element_text(size = 7),
    panel.spacing.x = grid::unit(1, "mm"),
    panel.spacing.y = grid::unit(1, "mm"),
    plot.margin = margin(1, 2, 1, 2)
  )

p25_mid <- ggplot(
  pa_sens %>% filter(metric_label == "Hyper-unique (Adamantium)"),
  aes(x = factor(cutoff), y = n_detected, fill = kit_full)
) +
  geom_boxplot(alpha = 0.7, outlier.size = 0.5, position = position_dodge(0.8)) +
  facet_grid(~ species, scales = "free_y") +
  scale_fill_manual(values = kit_fill) +
  labs(
    x = "Genomic Coverage (Unique Regions)",
    y = "# of species",
    fill = "Kit"
  ) +
  theme_tfp() +
  theme(
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 7),
    axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1, size = 6.5),
    strip.text = element_text(size = 7),
    panel.spacing.x = grid::unit(1, "mm"),
    panel.spacing.y = grid::unit(1, "mm"),
    plot.margin = margin(1, 2, 1, 2)
  )
p25_bottom <- p25 %+% (pa_sens %>% filter(metric_label != "Genome Coverage")) +
  facet_grid(metric_label ~ species, scales = "free_y")

save_gg("32_supp_total_coverage_sensitivity_row", p25_top, w = 12, h = 3.15)

# ---- 28  Supp: human contaminants heatmap (post-filter check) ----
# Curated contaminant rows removed by scripts/run_decontam.R.
contam_long <- read_csv(file.path(data_dir, "decontam", "shotgun_removed_contaminant_rows.csv"),
                        show_col_types = FALSE) %>%
  filter(source == "curated", min_cov > MIN_COV_THRESHOLD) %>%
  mutate(
    sample_id = sub("^filtered_", "", sub("\\.cov$", "", sample)),
    taxon = if_else(!is.na(species) & species != "", species, genus),
    loccode = str_extract(sample_id, "(?<=_)[A-Z][0-9]+[A-D](?=_)")
  ) %>%
  filter(sample_id %in% ann$sample_id) %>%
  inner_join(meta %>% select(loccode, kit_full, species), by = "loccode") %>%
  group_by(taxon) %>%
  mutate(n_samples = n_distinct(sample_id)) %>%
  ungroup() %>%
  group_by(taxon, sample_id, kit_full) %>%
  summarise(cov = max(min_cov, na.rm = TRUE), n_samples = max(n_samples),
            .groups = "drop")

if (nrow(contam_long) > 0) {
  taxon_levels <- contam_long %>%
    group_by(taxon) %>%
    summarise(prev = max(n_samples), max_cov = max(cov), .groups = "drop") %>%
    arrange(prev, max_cov) %>%
    pull(taxon)

  sample_levels <- ann %>%
    arrange(kit_full, sp_short, sample_id) %>%
    pull(sample_id)

  p28 <- contam_long %>%
    mutate(
      taxon = factor(taxon, levels = taxon_levels),
      sample_id = factor(sample_id, levels = sample_levels)
    ) %>%
    ggplot(aes(x = sample_id, y = taxon, fill = cov)) +
    geom_tile() +
    facet_grid(~ kit_full, scales = "free_x", space = "free_x",
               labeller = labeller(kit_full = as_labeller(kit_strip_short))) +
    scale_fill_gradient(low = "#F7F7F7", high = "#2C5F8A", name = "Genome coverage (min_cov)") +
    labs(x = NULL, y = "Likely human contaminants (min_cov > 0.001)") +
    theme_tfp() +
    theme(axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          strip.text = element_text(size = 7),
          legend.position = "bottom")
} else {
  p28 <- ggplot() +
    annotate("text", x = 0.5, y = 0.5,
             label = "No likely human contaminants detected at min_cov > 0.001") +
    theme_void()
}
save_gg("28_supp_human_contaminants_heatmap", p28, w = 16, h = 6.9)
