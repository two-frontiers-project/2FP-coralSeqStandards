#!/usr/bin/env Rscript
# ============================================================
# Table 1: sampling, extraction and sequencing design per host.
#
# Cited in the Results at "Across all hosts, we collected a total of 45
# fragments (Table 1) from 15 colonies." One row per host taxon plus a total
# row, giving colonies and fragments collected, DNA extracts generated per kit,
# extracts taken forward to shotgun sequencing, the 16S subset, median
# sequencing depth, and DNA yield.
#
# Sources: data_packet/metadata/sample_metadata.csv via
# scripts/read_sample_metadata.R (extracts, kits, hosts, DNA concentration),
# data_packet/R1_read_counts.tsv (sequencing depth) and
# data_packet/16S_vs_shotgun/sample_matching.csv (16S subset).
#
# Writes plots/table1_design.csv; scripts/build_main_figures.R copies it to
# FIGURES_AND_TABLES/Table_1.csv.
#
# Run from project root:  Rscript scripts/table1_design.R
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(stringr)
})

host_order <- c("Acropora sp.", "Stylophora pistillata", "Millepora dichotoma",
                "Pocillopora favosa", "Sclerophytum leptoclados")
kit_short <- c("QIAGEN Blood & Tissue DNA Kit" = "Blood & Tissue",
               "QIAGEN PowerSoil DNA Kit" = "PowerSoil",
               "QIAGEN AllPrep Micro DNA Kit" = "AllPrep",
               "MolYsis Microbiome Kit" = "MolYsis")
kit_order <- unname(kit_short)

source("scripts/read_sample_metadata.R")
meta <- as.data.table(read_sample_metadata(design = TRUE))
stopifnot(all(meta$species %in% host_order), all(meta$kit_full %in% names(kit_short)))
meta[, `:=`(host = factor(species, levels = host_order),
            kit = factor(unname(kit_short[kit_full]), levels = kit_order))]
stopifnot(nrow(meta) == 160L)

# ---- DNA yield (all 160 extracts, as in Figure 1A) -------------------------
yield <- as.data.table(read_dna_yield())
stopifnot(setequal(yield$loccode, meta$loccode))
meta <- merge(meta, yield[, .(loccode, dna_conc = dna_conc_ng_ul)], by = "loccode")

# ---- Sequencing depth and the sequenced set --------------------------------
reads <- fread("data_packet/R1_read_counts.tsv", header = FALSE,
               col.names = c("filename", "read_pairs"))
reads[, sample_id := str_remove(filename, "\\.R[12]\\.fa\\.gz$")]
reads[, loccode := str_extract(sample_id, "(?<=_)[A-Z][0-9]+[A-D](?=_)")]
stopifnot(!anyNA(reads$loccode), all(reads$loccode %in% meta$loccode))
# One library per extract for the depth summary: the six re-sequenced extracts
# contribute their main-run library, matching "median depth of 27,991,966 reads".
depth <- reads[, .(read_pairs = min(read_pairs)), by = loccode]
meta[, sequenced := loccode %in% depth$loccode]
meta <- merge(meta, depth, by = "loccode", all.x = TRUE)
stopifnot(sum(meta$sequenced) == 135L)

# ---- 16S subset ------------------------------------------------------------
s16 <- fread("data_packet/16S_vs_shotgun/sample_matching.csv")
stopifnot(nrow(s16) == 23L, all(s16$sample %in% meta$loccode))
meta[, amplicon_16S := loccode %in% s16$sample]

# ---- Build the table -------------------------------------------------------
fmt_mean_sd <- function(x) sprintf("%.1f ± %.1f", mean(x), stats::sd(x))
# Per kit: extracts generated, with the number taken forward to shotgun
# sequencing in brackets. Not every extract was sequenced (PowerSoil in
# particular), which is why some kit pairs cannot be compared in Figure 4B.
summarise_block <- function(d, label) {
  per_kit <- d[, .(n = .N, seq = sum(sequenced)), by = kit][
    CJ(kit = factor(kit_order, levels = kit_order)), on = "kit"]
  per_kit[is.na(n), `:=`(n = 0L, seq = 0L)]
  lab <- setNames(sprintf("%d (%d)", per_kit$n, per_kit$seq), as.character(per_kit$kit))
  data.table(
    Host = label,
    Colonies = uniqueN(na.omit(d$colony)),
    Fragments = uniqueN(na.omit(d$fragment)),
    `Blood & Tissue` = lab[["Blood & Tissue"]],
    PowerSoil = lab[["PowerSoil"]],
    AllPrep = lab[["AllPrep"]],
    MolYsis = lab[["MolYsis"]],
    `Total extracts` = nrow(d),
    `Shotgun libraries` = sum(d$sequenced),
    `16S libraries` = sum(d$amplicon_16S),
    `Median depth (read pairs)` = format(round(median(d$read_pairs, na.rm = TRUE)),
                                         big.mark = ",", trim = TRUE),
    `DNA yield (ng/uL, mean +/- SD)` = fmt_mean_sd(d$dna_conc))
}

tab <- rbindlist(c(
  lapply(host_order, function(h) summarise_block(meta[host == h], h)),
  list(summarise_block(meta, "All hosts"))))

# Colony and fragment counts are taken over libraries with a known fragment of
# origin; the totals must still be the full design.
stopifnot(tab[Host == "All hosts", Colonies] == 15L,
          tab[Host == "All hosts", Fragments] == 45L,
          tab[Host == "All hosts", `Total extracts`] == 160L,
          tab[Host == "All hosts", `Shotgun libraries`] == 135L,
          tab[Host == "All hosts", `16S libraries`] == 23L)

print(tab, nrows = 10)
out <- file.path("plots", "table1_design.csv")
fwrite(tab, out)
cat("\nSaved:", out, "\n")
