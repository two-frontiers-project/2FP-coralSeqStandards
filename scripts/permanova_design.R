#!/usr/bin/env Rscript
# ============================================================
# PERMANOVA accounting for the paired extraction design.
#
# Kit effect on bacterial composition within each host, under the paired design:
# aliquots of the same fragment were extracted with different kits, fragments are
# nested in colonies, and kits are unbalanced (45 Blood & Tissue, 45 AllPrep,
# 20 PowerSoil, 25 MolYsis sequenced).
#
# Every test uses one library per extract (the main-run library; the six
# re-sequenced pilot libraries are left out, see is_repeat_library()), except
# model (c), which repeats (b) with them included as a sensitivity check.
#   (a) free permutation;
#   (b) permutation restricted within fragment, fragments with >= 2 kits only
#       - the model annotated on Figure 4A;
#   (c) (b) with all libraries, including the re-sequenced ones;
#   (d) colony + kit variance partition;
#   (e) betadisper + permutest, to test whether kits differ in dispersion.
# Pairwise kit comparisons use the Figure 4B design: fragments contributing
# both kits of the pair, permuted within fragment.
#
# Libraries with no known fragment of origin (see scripts/read_sample_metadata.R)
# are excluded from every within-fragment test.
#
# Bacterial table = the Figure 4A table: decontaminated baseline XTree bacteria,
# taxa present in >= 3 samples at min_cov > 0.001 (the global prevalence filter,
# scripts/figure_pipeline.R line ~464), detected at the pooled genus
# Jaccard-optimal cutoff (min_cov > 0.0005), abundance = Coverage_est,
# Hellinger-transformed, Bray-Curtis, built the same way Figure 4A builds it.
#
# Run from project root:  Rscript scripts/permanova_design.R
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(stringr)
  library(vegan)
  library(permute)
})

data_dir <- "data_packet"
NPERM <- 9999
source("scripts/config.R")   # JACCARD_OPTIMAL_CUTOFF, MIN_COV_THRESHOLD

kit_short_map <- c("MolYsis Microbiome Kit" = "MolYsis",
                   "QIAGEN AllPrep Micro DNA Kit" = "AllPrep",
                   "QIAGEN Blood & Tissue DNA Kit" = "Blood&Tissue",
                   "QIAGEN PowerSoil DNA Kit" = "PowerSoil")
kit_order <- unname(kit_short_map)
host_order <- c("Acropora sp.", "Stylophora pistillata", "Millepora dichotoma",
                "Pocillopora favosa", "Sclerophytum leptoclados")

# ---- Metadata --------------------------------------------------------------
source("scripts/read_sample_metadata.R")
meta <- as.data.table(read_sample_metadata(design = TRUE))
stopifnot(all(meta$kit_full %in% names(kit_short_map)),
          all(meta$species %in% host_order))
meta[, `:=`(kit = factor(unname(kit_short_map[kit_full]), levels = kit_order),
            host = factor(species, levels = host_order))]

# ---- Figure 4A bacterial table ---------------------------------------------
bac <- fread(file.path(data_dir, "alignment", "xtree_r232_2026", "bacteria_merged_decontam.csv"),
             select = c("sample", "dataset", "Reference", "Coverage_est", "min_cov", "species"),
             showProgress = FALSE)
bac <- bac[dataset == "baseline_bac_taxonomy_covs"]
bac[, sample_id := sub("\\.cov$", "", sub("^filtered_", "", sample))]
bac[, loccode := str_extract(sample_id, "(?<=_)[A-Z][0-9]+[A-D](?=_)")]
stopifnot(!anyNA(bac$loccode), uniqueN(bac$sample_id) == 141L,
          all(bac$loccode %in% meta$loccode))

PREV_CUTOFF <- MIN_COV_THRESHOLD
keep_species <- bac[min_cov > PREV_CUTOFF, .(n = uniqueN(sample_id)),
                    by = species][n >= MIN_TAXA_SAMPLE_PREVALENCE, species]
opt <- bac[species %chin% keep_species & min_cov > JACCARD_OPTIMAL_CUTOFF]
wide <- dcast(opt[, .(Reference, sample_id, Coverage_est)], sample_id ~ Reference,
              value.var = "Coverage_est", fill = 0)
mat <- as.matrix(wide[, -1]); rownames(mat) <- wide$sample_id
mat <- mat[rowSums(mat) > 0, , drop = FALSE]

ann <- merge(data.table(sample_id = rownames(mat),
                        loccode = str_extract(rownames(mat), "(?<=_)[A-Z][0-9]+[A-D](?=_)")),
             meta[, .(loccode, kit, host, colony, fragment, fragment_unknown)], by = "loccode")
setkey(ann, sample_id)
ann <- ann[rownames(mat)]
stopifnot(identical(ann$sample_id, rownames(mat)))

cat("Libraries:", nrow(ann), "| extracts:", uniqueN(ann$loccode), "\n")
cat("Libraries with unknown fragment of origin, excluded from within-fragment tests:",
    paste(ann$loccode[ann$fragment_unknown], collapse = ", "), "\n\n")

bray_of <- function(ids) vegdist(decostand(mat[ids, , drop = FALSE], method = "hellinger"),
                                 method = "bray")

# One library per extract: the main-run library.
ann[, repeat_library := is_repeat_library(sample_id)]
stopifnot(sum(ann$repeat_library) == 6L, !anyDuplicated(ann[repeat_library == FALSE, loccode]))
ann_all <- ann
ann <- ann[repeat_library == FALSE]

fmt_p <- function(p) ifelse(is.na(p), NA_character_, sprintf("%.4f", p))

# ============================================================
# Per-host kit effect
# ============================================================
set.seed(42)
res <- rbindlist(lapply(host_order, function(h) {
  a <- ann[host == h]
  out <- list()

  # (a) free permutation
  d <- bray_of(a$sample_id)
  m <- adonis2(d ~ kit, data = a, permutations = NPERM)
  out[[1]] <- data.table(host = h, model = "kit, free permutation",
                         n = nrow(a), n_fragments = uniqueN(a$fragment),
                         term = "kit", R2 = m$R2[1], F = m$F[1], p = m$`Pr(>F)`[1])

  # (b) permutation restricted within fragment (Figure 4A)
  ap <- a[!(fragment_unknown)]
  ap[, fragment := droplevels(factor(fragment))]
  usable <- ap[, uniqueN(kit), by = fragment][V1 >= 2, fragment]
  ap <- ap[fragment %in% usable]
  if (nrow(ap) >= 4 && uniqueN(ap$kit) >= 2) {
    dp <- bray_of(ap$sample_id)
    ctrl <- how(blocks = ap$fragment, nperm = NPERM)
    mp <- adonis2(dp ~ kit, data = ap, permutations = ctrl)
    out[[2]] <- data.table(host = h, model = "kit, permuted within fragment (Figure 4A)",
                           n = nrow(ap), n_fragments = uniqueN(ap$fragment),
                           term = "kit", R2 = mp$R2[1], F = mp$F[1], p = mp$`Pr(>F)`[1])
  }

  # (c) same as (b), with the re-sequenced libraries included
  ao <- ann_all[host == h & !(fragment_unknown)]
  ao[, fragment := droplevels(factor(fragment))]
  ao <- ao[fragment %in% ao[, uniqueN(kit), by = fragment][V1 >= 2, fragment]]
  if (nrow(ao) >= 4 && uniqueN(ao$kit) >= 2) {
    do_ <- bray_of(ao$sample_id)
    mo <- adonis2(do_ ~ kit, data = ao, permutations = how(blocks = ao$fragment, nperm = NPERM))
    out[[3]] <- data.table(host = h, model = "kit, within fragment, all libraries incl. re-sequenced",
                           n = nrow(ao), n_fragments = uniqueN(ao$fragment),
                           term = "kit", R2 = mo$R2[1], F = mo$F[1], p = mo$`Pr(>F)`[1])
  }

  # (d) colony + kit variance partition (free permutation; fragment-unknown libraries have
  #     no colony, so they are dropped here too)
  ac <- a[!is.na(colony)]
  if (uniqueN(ac$colony) >= 2 && uniqueN(ac$kit) >= 2) {
    dc <- bray_of(ac$sample_id)
    mc <- adonis2(dc ~ colony + kit, data = ac, permutations = NPERM, by = "terms")
    out[[4]] <- data.table(host = h, model = "colony + kit, free permutation",
                           n = nrow(ac), n_fragments = uniqueN(ac$fragment),
                           term = c("colony", "kit"), R2 = mc$R2[1:2],
                           F = mc$F[1:2], p = mc$`Pr(>F)`[1:2])
  }
  rbindlist(out)
}))

cat("=== Kit effect on bacterial composition within each host ===\n")
print(res[, .(host, model, term, n, n_fragments,
              R2 = round(R2, 3), F = round(F, 2), p = fmt_p(p))], nrows = 100)

# ============================================================
# Multivariate dispersion (betadisper)
# ============================================================
set.seed(42)
disp <- rbindlist(lapply(host_order, function(h) {
  a <- ann[host == h]
  d <- bray_of(a$sample_id)
  bd <- betadisper(d, droplevels(a$kit))
  pt <- permutest(bd, permutations = NPERM)
  means <- tapply(bd$distances, bd$group, mean)
  data.table(host = h, kit = names(means), n = as.integer(table(droplevels(a$kit))),
             mean_distance_to_centroid = as.numeric(means),
             dispersion_F = pt$tab$F[1], dispersion_p = pt$tab$`Pr(>F)`[1])
}))
cat("\n=== Multivariate dispersion by kit (betadisper / permutest) ===\n")
print(disp[, .(host, kit, n, mean_dist = round(mean_distance_to_centroid, 3),
               F = round(dispersion_F, 2), p = fmt_p(dispersion_p))], nrows = 100)
cat("\nHosts where kits differ in dispersion (p < 0.05):",
    paste(unique(disp[dispersion_p < 0.05, host]), collapse = ", "), "\n")

# ============================================================
# Pairwise kit comparisons on matched fragments (Figure 4B)
# ============================================================
set.seed(42)
pairs <- combn(kit_order, 2, simplify = FALSE)
pw <- rbindlist(lapply(host_order, function(h) rbindlist(lapply(pairs, function(pr) {
  a <- ann[host == h & kit %chin% pr & !(fragment_unknown)]
  a[, fragment := droplevels(factor(fragment))]
  matched <- a[, .(k = uniqueN(kit)), by = fragment][k == 2L, fragment]
  a <- a[fragment %in% matched]
  base <- data.table(host = h, kit1 = pr[1], kit2 = pr[2],
                     n_matched_fragments = length(matched), n = nrow(a),
                     R2 = NA_real_, p = NA_real_)
  # Same test rule as Figure 4B (scripts/kit_comparisons.R).
  if (sum(a$kit == pr[1]) >= 2 && sum(a$kit == pr[2]) >= 2 && nrow(a) >= 4) {
    d <- bray_of(a$sample_id)
    m <- adonis2(d ~ kit, data = a,
                 permutations = how(blocks = droplevels(a$fragment), nperm = NPERM))
    base[, `:=`(R2 = m$R2[1], p = m$`Pr(>F)`[1])]
  }
  base
}))))
pw[, p_adj := p.adjust(p, method = "BH")]
cat("\n=== Pairwise kit PERMANOVA, matched fragments only, permuted within fragment ===\n")
print(pw[, .(host, kit1, kit2, fragments = n_matched_fragments, n,
             R2 = round(R2, 3), p = fmt_p(p), p_adj = fmt_p(p_adj))], nrows = 100)

# ---- Tidy output for the supplement ----------------------------------------
out_file <- file.path(data_dir, "permanova_design_summary.csv")
fwrite(rbindlist(list(
  res[, .(analysis = "kit effect", host, model, term, n, n_fragments,
          R2, F, p, p_adj = NA_real_)],
  disp[, .(analysis = "dispersion", host, model = "betadisper by kit", term = kit,
           n, n_fragments = NA_integer_, R2 = mean_distance_to_centroid,
           F = dispersion_F, p = dispersion_p, p_adj = NA_real_)],
  pw[, .(analysis = "pairwise kit", host,
         model = "matched fragments, permuted within fragment",
         term = paste(kit1, "vs", kit2), n, n_fragments = n_matched_fragments,
         R2, F = NA_real_, p, p_adj)]
)), out_file)
cat("\nSaved:", out_file, "\n")
