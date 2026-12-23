#!/usr/bin/env Rscript
# Workbook of pooled 16S vs shotgun taxon overlap across shotgun min_cov cutoffs,
# with exact Jaccard-optimal cutoffs overall and within each phylum (genus, family).
# Needs: Rscript scripts/build_16s_shotgun_comparison.R
suppressPackageStartupMessages({library(data.table); library(openxlsx)})
source("scripts/config.R")   # CUTOFF_GRID

d <- file.path("data_packet", "16S_vs_shotgun")
out_path <- file.path("plots", "16S_shotgun_overlap_summary.xlsx")
ranks <- c("genus", "family")
fixed_cutoffs <- c(0, 1e-6, 1e-5, 1e-4, 0.001, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5)

score <- function(a, maxima, cutoff) {
  b <- names(maxima)[maxima > cutoff]
  shared <- length(intersect(a, b)); union_n <- length(union(a, b))
  sim <- if (union_n) shared / union_n else NA_real_
  data.table(shotgun_coverage_cutoff = cutoff, jaccard_similarity = sim,
             jaccard_distance = 1 - sim, shared_taxa = shared,
             unique_16S_taxa = length(setdiff(a, b)), unique_shotgun_taxa = length(setdiff(b, a)),
             total_16S_taxa = length(a), total_shotgun_taxa = length(b), union_taxa = union_n)
}
# Cutoffs are searched on the shared grid in scripts/config.R (0.01% to 10% in
# 0.01% steps), so the reported optimum is a round, reportable number rather
# than an arbitrary-looking value sitting on one taxon's coverage.
# Returns the lowest grid cutoff with maximal Jaccard, the full sweep, and ties.
optimize <- function(a, maxima) {
  cuts <- CUTOFF_GRID
  sweep <- rbindlist(lapply(cuts, function(t) score(a, maxima, t)))
  sim <- sweep$shared_taxa / sweep$union_taxa
  if (all(is.na(sim)) || max(sim, na.rm = TRUE) == 0)
    return(list(optimum = NULL, sweep = sweep, intervals = data.table()))
  # Compare exact fractions (cross-multiplied integers) to find ties.
  best <- which.max(sim)
  tie <- which(!is.na(sim) & sweep$shared_taxa * sweep$union_taxa[best] ==
                 sweep$shared_taxa[best] * sweep$union_taxa)
  list(optimum = cuts[tie[1]], sweep = sweep,
       intervals = data.table(lower_inclusive = cuts[tie],
                              upper_exclusive = c(cuts, NA)[tie + 1]))
  # (intervals are grid steps here, not exact membership intervals)
}

matching <- fread(file.path(d, "sample_matching.csv"))
tax16 <- fread(file.path(d, "16S_genus_taxonomy.csv"))
taxsg <- fread(file.path(d, "shotgun_genus_taxonomy.csv"))

amp <- list(); maxima <- list(); parents <- list(); optima <- list()
sweeps <- list(); interval_rows <- list()
for (rank in ranks) {
  amp[[rank]] <- fread(file.path(d, paste0("16S_", rank, "_counts.csv")))$taxon
  mx <- fread(file.path(d, paste0("shotgun_", rank, "_max_min_cov.csv")))
  maxima[[rank]] <- setNames(mx$max_min_cov, mx$taxon)
  map <- unique(rbind(tax16[, .(taxon = get(rank), phylum)], taxsg[, .(taxon = get(rank), phylum)]))
  map <- map[!is.na(taxon) & taxon != "" & !is.na(phylum) & phylum != ""]
  stopifnot(map[, uniqueN(phylum), by = taxon][, max(V1)] == 1)
  parents[[rank]] <- setNames(map$phylum, map$taxon)
  stopifnot(all(union(amp[[rank]], names(maxima[[rank]])) %in% names(parents[[rank]])))
  opt <- optimize(amp[[rank]], maxima[[rank]])
  optima[[rank]] <- opt$optimum
  sweeps[[rank]] <- opt$sweep[, rank := rank]
  interval_rows[[paste("overall", rank)]] <- opt$intervals[, `:=`(scope = "overall", phylum = "All", rank = rank)]
}

scenarios <- rbind(data.table(label = c("Default cutoff", "Optimal cutoff genus", "Optimal cutoff family"),
                              cutoff = c(0.001, optima$genus, optima$family)),
                   data.table(label = "Fixed cutoff", cutoff = fixed_cutoffs))
overall <- rbindlist(lapply(seq_len(nrow(scenarios)), function(i) rbindlist(lapply(ranks, function(rank)
  cbind(data.table(label = scenarios$label[i], rank = rank),
        score(amp[[rank]], maxima[[rank]], scenarios$cutoff[i]))))))

phylum_rows <- list()
for (rank in ranks) {
  p <- parents[[rank]]
  for (phy in sort(unique(p[union(amp[[rank]], names(maxima[[rank]]))]))) {
    taxa <- names(p)[p == phy]
    a <- intersect(amp[[rank]], taxa)
    m <- maxima[[rank]][names(maxima[[rank]]) %in% taxa]
    opt <- optimize(a, m)
    status <- if (is.null(opt$optimum)) "No shared taxa at any cutoff; optimum uninformative" else "Optimized"
    if (nrow(opt$intervals))
      interval_rows[[paste(phy, rank)]] <- opt$intervals[, `:=`(scope = "within phylum", phylum = phy, rank = rank)]
    default <- score(a, m, 0.001)
    best <- if (is.null(opt$optimum)) {
      z <- default[, lapply(.SD, function(x) NA_real_)]; z$total_16S_taxa <- length(a); z
    } else score(a, m, opt$optimum)
    phylum_rows[[length(phylum_rows) + 1]] <- rbind(
      cbind(data.table(label = "Default cutoff", phylum = phy, rank = rank), default,
            optimization_status = status, optimal_interval_upper_exclusive = NA_real_),
      cbind(data.table(label = paste("Phylum optimal cutoff", rank), phylum = phy, rank = rank), best,
            optimization_status = status,
            optimal_interval_upper_exclusive = if (nrow(opt$intervals)) opt$intervals$upper_exclusive[1] else NA_real_))
  }
}
phylum <- rbindlist(phylum_rows)
setorder(phylum, phylum, rank, label)

methods <- data.table(item = c(
  "Comparison", "Jaccard similarity", "Jaccard distance", "Coverage cutoff", "Decontamination",
  "16S filtering", "Taxonomy", "Optimization", "Phylum optimization", "Optimal intervals",
  "Interpretation", "Overall table", "Reproduce"), details = c(
  "Presence/absence pooled over 23 matched field samples; detection in at least one sample. Counts are numbers of taxa, not reads.",
  "Shared / (shared + 16S unique + shotgun unique). Maximize similarity.",
  "1 - Jaccard similarity. Empty unions are undefined (blank).",
  "Strict min_cov > cutoff before taxon aggregation; min_cov is the minimum of Proportion_covered, Unique_proportion_covered and Adamantium_prop. Positive Coverage_est required.",
  "scripts/run_decontam.R. Shotgun: curated human/skin genera + decontam prevalence calls (threshold 0.25) against 3 shotgun extraction blanks. 16S: the same curated genera + decontam prevalence calls (threshold 0.25) against the two PCR negative controls.",
  "Bacteria only; chloroplast/mitochondria and unnamed ranks removed. No abundance or prevalence threshold.",
  "GTDB r232; suffixes retained; no higher-rank fallback. Genus/family-to-phylum mapping checked for uniqueness across both methods.",
  "Grid search over unique genomic coverage from 0.01% to 10% in 0.01% steps (min_cov 0.0001 to 0.1). The lowest cutoff attaining the maximum Jaccard is reported; ties are listed in Optimal intervals.",
  "Genus and family optimized independently within each phylum. Phyla with no shared taxa have no informative optimum (blank row).",
  "Membership and score are constant on [lower_inclusive, upper_exclusive).",
  "Cutoffs are fitted to these same samples; agreement is descriptive, not independently validated accuracy.",
  "Each scenario is applied to both ranks; the family row at 'Optimal cutoff genus' uses the genus optimum, and vice versa.",
  "Rscript scripts/run_decontam.R; Rscript scripts/build_16s_shotgun_comparison.R; Rscript scripts/build_16s_overlap_xlsx.R"))

sheets <- list("Overall cutoffs" = overall, "Phylum optimized" = phylum, "Methods" = methods,
               "Optimal intervals" = rbindlist(interval_rows, use.names = TRUE)[, .(scope, phylum, rank, lower_inclusive, upper_exclusive)],
               "Exact overall sweep" = rbindlist(sweeps), "Matched samples" = matching)
wb <- createWorkbook()
header <- createStyle(fontColour = "#FFFFFF", fgFill = "#24475B", textDecoration = "bold",
                      wrapText = TRUE, valign = "center")
default_fill <- createStyle(fgFill = "#E8F0F5")
for (name in names(sheets)) {
  df <- sheets[[name]]
  addWorksheet(wb, name)
  writeData(wb, name, df, headerStyle = header, withFilter = TRUE)
  freezePane(wb, name, firstRow = TRUE)
  setRowHeights(wb, name, rows = 1, heights = 32)
  if (name == "Methods") {
    setColWidths(wb, name, cols = 1:2, widths = c(22, 100))
    addStyle(wb, name, createStyle(wrapText = TRUE, valign = "top"),
             rows = 2:(nrow(df) + 1), cols = 2, gridExpand = TRUE)
  } else {
    setColWidths(wb, name, cols = seq_along(df),
                 widths = pmin(48, pmax(18, nchar(names(df)) + 2)))
  }
  if (name %in% c("Overall cutoffs", "Phylum optimized")) {
    rows <- which(startsWith(df$label, "Default")) + 1
    if (length(rows)) addStyle(wb, name, default_fill, rows = rows, cols = seq_along(df),
                               gridExpand = TRUE, stack = TRUE)
  }
}
saveWorkbook(wb, out_path, overwrite = TRUE)
print(overall[1:6, .(label, rank, shotgun_coverage_cutoff, jaccard_similarity, shared_taxa)])
cat("Workbook:", out_path, "| phyla:", uniqueN(phylum$phylum), "\n")
