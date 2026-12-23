#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table); library(openxlsx)})
source("scripts/config.R")   # JACCARD_OPTIMAL_CUTOFF
out1 <- "FIGURES_AND_TABLES/Supplementary_Table_1.xlsx"
out2 <- "FIGURES_AND_TABLES/Supplementary_Table_2.xlsx"
cutoff <- JACCARD_OPTIMAL_CUTOFF
# Abundances are post-decontamination, matching the 16S table below; the
# contaminants taken out are itemised in Supplementary Table 2.
bac <- fread("data_packet/alignment/xtree_r232_2026/bacteria_merged_decontam.csv", showProgress=TRUE)[min_cov > cutoff]
euk <- fread("data_packet/alignment/xtree_r232_2026/euk_merged.csv.gz", showProgress=TRUE)[min_cov > cutoff]
sixteen <- fread("data_packet/16S/gtdb_r232_reps_clean/genus_abundance_table_decontam.tsv")
review <- fread("data_packet/decontam/contaminant_removal_list.csv")
sixteen_removed <- as.data.table(read.xlsx("data_packet/decontam/16S_contaminant_removals.xlsx", sheet=1))
# Sample metadata and extraction records (one row per extract).
source("scripts/read_sample_metadata.R")
sample_metadata <- read_sample_table()
# MAGs: every bin that entered dereplication, with CheckM quality, its cluster
# representative's GTDB-Tk classification, and whether the cluster is kept
# (bacterial) or excluded (no bacterial/archaeal marker genes; scripts/mag_clusters.R).
source("scripts/mag_clusters.R")
checks <- rbindlist(lapply(c(filtered = "postfiltering", baseline = "prefiltering", coassembly = "coassembly"),
  function(f) fread(sprintf("data_packet/mags/checks_%s.tsv", f), header = FALSE,
                    col.names = c("bin", "bin_id", "completeness", "contamination", "strain_heterogeneity", "score"))),
  idcol = "assembly")
checks[, input_mag := paste0(assembly, "--", bin)]
checks <- unique(checks, by = "input_mag")
mags <- merge(mag_cluster_table(), checks[, .(input_mag, assembly, completeness, contamination, strain_heterogeneity)],
              by = "input_mag", all.x = TRUE)
stopifnot(!anyNA(mags$completeness))
mags[, loccode := sub("^.*_([A-Z][0-9]+[A-D])_.*$", "\\1", input_mag)]
mags[!grepl("^[A-Z][0-9]+[A-D]$", loccode), loccode := NA_character_]
md <- as.data.table(read_sample_metadata())[, .(loccode, host = species, kit = kit_full)]
mags <- merge(mags, md, by = "loccode", all.x = TRUE)
mags[, quality := fifelse(completeness >= 90 & contamination <= 5, "High",
                  fifelse(completeness >= 50 & contamination <= 10, "Medium", "Low"))]
mags[, status := fifelse(bacterial, "Kept (bacterial)", "Excluded: no bacterial/archaeal marker genes (GTDB-Tk unclassified)")]
setcolorder(mags, c("input_mag", "assembly", "loccode", "host", "kit", "completeness", "contamination",
                    "strain_heterogeneity", "quality", "representative", "classification", "gtdbtk_warnings", "status"))
mags[, bacterial := NULL]
# Cluster representative's marker genes and alignment to coral / Symbiodiniaceae genomes
aln <- fread("data_packet/alignment/mag_coral_symbiont_alignment.tsv",
             select = c("mag", "bac120_markers_found_of_120", "ar53_markers_found_of_53", "pct_bp_coral",
                        "pct_bp_symbiodiniaceae", "pct_bp_no_match", "top_reference"))
stopifnot(setequal(aln$mag, mags$representative))
setnames(aln, c("representative", "rep_bac120_markers_of_120", "rep_ar53_markers_of_53", "rep_pct_bp_coral",
                "rep_pct_bp_symbiodiniaceae", "rep_pct_bp_no_match", "rep_top_reference"))
mags <- merge(mags, aln, by = "representative")
setorder(mags, status, representative, input_mag)
cat("MAG tab:", nrow(mags), "bins;", uniqueN(mags$representative), "clusters;",
    uniqueN(mags[startsWith(status, "Kept"), representative]), "bacterial clusters\n")

# Sensitivity of the results to contaminant removal (scripts/decontam_sensitivity.R).
sensitivity <- fread("data_packet/decontam/decontam_sensitivity_summary.csv")

# Supplementary Table 1: the data. Supplementary Table 2: what was removed from
# it and how far the conclusions depend on that. Two separate workbooks.
write_workbook <- function(path, sheets) {
  wb <- createWorkbook()
  for (s in names(sheets)) {
    addWorksheet(wb, s)
    writeDataTable(wb, s, sheets[[s]], tableStyle = "TableStyleLight9")
    freezePane(wb, s, firstRow = TRUE)
  }
  saveWorkbook(wb, path, overwrite = TRUE)
  cat("Wrote ", path, " (", length(sheets), " tabs: ",
      paste(sprintf("%s=%d rows", names(sheets), vapply(sheets, nrow, integer(1))),
            collapse = "; "), ")\n", sep = "")
}

write_workbook(out1, list(
  `Shotgun bacterial` = bac,
  `ReefGenomics`      = euk,
  `16S abundance`     = sixteen,
  `Metadata`          = sample_metadata,
  `MAGs`              = mags))

jf <- "plots/16S_shotgun_overlap_summary.xlsx"
jaccard <- setNames(
  lapply(getSheetNames(jf), function(s) read.xlsx(jf, sheet = s)),
  paste0("Jaccard ", substr(gsub("[^A-Za-z0-9]+", "_", getSheetNames(jf)), 1, 20)))
stopifnot(!anyDuplicated(names(jaccard)))

write_workbook(out2, c(list(
  `Decontamination`    = review,
  `16S removals`       = sixteen_removed,
  `Curation sensitivity` = sensitivity), jaccard))
