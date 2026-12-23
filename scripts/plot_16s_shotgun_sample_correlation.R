#!/usr/bin/env Rscript
# Square heatmaps, one per rank (phylum .. genus): Spearman correlation of relative
# abundances between every 16S library (rows) and every matched shotgun library
# (columns), 23 x 23. Each cell uses only the taxa detected in both libraries of
# that pair. Taxon rules follow scripts/build_16s_shotgun_comparison.R: 16S =
# decontaminated table, Bacteria, no chloroplast/mitochondria, named taxa;
# shotgun = decontaminated baseline table, Bacteria, Coverage_est relative
# abundance, min_cov > 0 (no coverage cutoff). Same-sample pairs are outlined.
# Cells with fewer than MIN_SHARED shared taxa are left blank and counted.
# Needs: Rscript scripts/build_16s_shotgun_comparison.R (sample_matching.csv)
suppressPackageStartupMessages({
  library(ggplot2)
  library(data.table)
  library(stringr)
})
source("scripts/read_sample_metadata.R")

o <- "plots"
MIN_SHARED <- 5
ranks <- c("phylum", "class", "order", "family", "genus")
unnamed_rx <- regex("^(unassigned|unknown|unclassified|uncultured)$", ignore_case = TRUE)
host_order <- c("Acropora sp.", "Stylophora pistillata", "Millepora dichotoma",
                "Pocillopora favosa", "Sclerophytum leptoclados")

matching <- fread(file.path("data_packet", "16S_vs_shotgun", "sample_matching.csv"))
stopifnot(nrow(matching) == 23, !anyDuplicated(matching$sample))
meta <- read_sample_metadata()
host <- meta$species[match(matching$sample, meta$loccode)]
stopifnot(!anyNA(host), all(host %in% host_order))
samples <- matching$sample[order(match(host, host_order), matching$sample)]
host <- meta$species[match(samples, meta$loccode)]

# ---- 16S: decontaminated counts, Bacteria, no organelles ----
amp <- fread(file.path("data_packet", "16S", "gtdb_r232_reps_clean",
                       "genus_abundance_table_decontam.tsv"))
stopifnot(all(samples %in% names(amp)))
amp_rank <- function(r) str_trim(str_match(amp$taxon, paste0("(?:^|;)\\s*", substr(r, 1, 1), "__([^;]+)"))[, 2])
amp_keep <- amp_rank("domain") %in% "Bacteria" &
  !str_detect(amp$taxon, regex("chloroplast|mitochondria", ignore_case = TRUE))
amp_counts <- as.matrix(amp[, ..samples])

# ---- Shotgun: decontaminated baseline, matched libraries, Bacteria ----
shot <- fread(file.path("data_packet", "alignment", "xtree_r232_2026", "bacteria_merged_decontam.csv"),
              select = c("sample", "dataset", "domain", ranks, "min_cov", "Coverage_est"),
              showProgress = FALSE)[dataset == "baseline_bac_taxonomy_covs" &
                                    sample %in% matching$shotgun_library &
                                    domain == "d__Bacteria" & min_cov > 0 & Coverage_est > 0]
stopifnot(setequal(unique(shot$sample), matching$shotgun_library))
shot[, sample := matching$sample[match(sample, matching$shotgun_library)]]
for (r in ranks) shot[, (r) := str_trim(str_remove(get(r), paste0("^", substr(r, 1, 1), "__")))]

ra <- function(m) sweep(m, 2, colSums(m), "/")

grp <- rle(host)
ends <- cumsum(grp$lengths)
mids <- (ends - grp$lengths + 1 + ends) / 2
breaks <- ends[-length(ends)] + 0.5
n <- length(samples)
summary_rows <- list()

for (rank in ranks) {
  r16 <- amp_rank(rank)
  valid <- amp_keep & !is.na(r16) & !str_detect(r16, unnamed_rx)
  A <- ra(rowsum(amp_counts[valid, , drop = FALSE], r16[valid]))
  q <- shot[get(rank) != "", .(cov = sum(Coverage_est)), by = c(rank, "sample")]
  w <- dcast(q, as.formula(paste(rank, "~ sample")), value.var = "cov", fill = 0)
  S <- as.matrix(w[, -1, with = FALSE]); rownames(S) <- w[[rank]]
  stopifnot(all(samples %in% colnames(S)), all(colSums(A[, samples]) > 0))
  S <- ra(S[, samples])

  cells <- expand.grid(s16 = samples, shot = samples, stringsAsFactors = FALSE)
  res <- t(mapply(function(x, y) {
    shared <- intersect(rownames(A)[A[, x] > 0], rownames(S)[S[, y] > 0])
    rho <- if (length(shared) >= MIN_SHARED)
      suppressWarnings(cor(A[shared, x], S[shared, y], method = "spearman")) else NA_real_
    c(rho, length(shared))
  }, cells$s16, cells$shot))
  cells$rho <- res[, 1]
  cells$n_shared <- res[, 2]
  cells$same <- cells$s16 == cells$shot

  own_rank <- sapply(samples, function(x) {
    row <- cells[cells$s16 == x & !is.na(cells$rho), ]
    if (!any(row$same)) return(NA_integer_)
    rank(-row$rho, ties.method = "min")[row$same]
  })
  own <- cells[cells$same, ]
  summary_rows[[rank]] <- data.frame(
    rank = rank,
    median_shared_taxa_same = median(own$n_shared),
    blank_cells = sum(is.na(cells$rho)),
    median_rho_same = round(median(own$rho, na.rm = TRUE), 3),
    median_rho_other = round(median(cells$rho[!cells$same], na.rm = TRUE), 3),
    own_ranked_first = paste0(sum(own_rank == 1, na.rm = TRUE), "/", sum(!is.na(own_rank))),
    median_own_rank = median(own_rank, na.rm = TRUE))
  cat("\n==", rank, "== own-library rho and rank (of 23):\n")
  print(data.frame(sample = samples, rho = round(own$rho[match(samples, own$s16)], 2),
                   shared = own$n_shared[match(samples, own$s16)], rank = own_rank),
        row.names = FALSE)

  cells$s16 <- factor(cells$s16, levels = rev(samples))
  cells$shot <- factor(cells$shot, levels = samples)
  p <- ggplot(cells, aes(shot, s16, fill = rho)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    geom_tile(data = cells[cells$same, ], colour = "black", linewidth = 0.6, fill = NA) +
    geom_vline(xintercept = breaks, linewidth = 0.4) +
    geom_hline(yintercept = n + 1 - breaks, linewidth = 0.4) +
    annotate("text", x = mids, y = n + 1.2, label = sub(" .*", "", grp$values),
             fontface = "italic", size = 2.4, vjust = 0) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                         limits = c(-1, 1), na.value = "grey85",
                         name = paste0("Spearman rho\n(shared ", rank, ")")) +
    coord_fixed(clip = "off", ylim = c(0.5, n + 0.5)) +
    labs(x = "Shotgun library", y = "16S library",
         caption = paste0(str_to_title(rank), " level. Grey: fewer than ", MIN_SHARED,
                          " shared taxa. Outlined: same sample. No shotgun coverage cutoff.")) +
    theme_minimal(base_size = 10) +
    theme(panel.grid = element_blank(),
          axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 7),
          axis.text.y = element_text(size = 7),
          plot.margin = margin(18, 6, 6, 6),
          plot.caption = element_text(size = 7, hjust = 0))
  for (ext in c("pdf", "png"))
    ggsave(file.path(o, paste0("16S_shotgun_sample_spearman_heatmap_", rank, ".", ext)), p,
           width = 7.5, height = 7.5, dpi = 300)
}

cat("\nSummary across ranks (same = 16S and shotgun from the same sample):\n")
print(do.call(rbind, summary_rows), row.names = FALSE)
cat("Saved 16S_shotgun_sample_spearman_heatmap_<rank> for", paste(ranks, collapse = ", "), "\n")
