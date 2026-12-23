#!/usr/bin/env Rscript
# ============================================================
# 16S vs shotgun comparison: data products for the 16S panels and workbook.
#
# Inputs (both already decontaminated by scripts/run_decontam.R):
#   data_packet/16S/gtdb_r232_reps_clean/genus_abundance_table_decontam.tsv
#   data_packet/alignment/xtree_r232_2026/bacteria_merged_decontam.csv
#   data_packet/references/gtdb_r232/ (GTDB r232 bac120 tree + taxonomy)
#
# Samples: the 23 16S field samples, each matched by location code to its
# baseline shotgun library (pilot libraries M-23-394*/395* excluded).
# Taxa: GTDB r232 names with suffixes kept; bacteria only; named ranks only.
#
# Outputs: data_packet/16S_vs_shotgun/
# Run from project root: Rscript scripts/build_16s_shotgun_comparison.R
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(stringr)
  library(ape)
})

data_dir <- "data_packet"
out_dir <- file.path(data_dir, "16S_vs_shotgun")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
source("scripts/config.R")   # JACCARD_OPTIMAL_CUTOFF, CUTOFF_GRID, cutoff_label
ranks <- c("genus", "family")
# Keep the 0.001 sweep point for comparison, while making the exact
# Jaccard-optimal cutoff an explicit downstream data product.
shotgun_cutoffs <- sort(unique(c(0, 0.001, JACCARD_OPTIMAL_CUTOFF)))
boxplot_cutoffs <- c(0, 1e-4, 1e-3, 1e-2, 0.1)
unnamed_rx <- regex("^(unassigned|unknown|unclassified|uncultured)$", ignore_case = TRUE)

# ---- 16S ----
amp <- fread(file.path(data_dir, "16S", "gtdb_r232_reps_clean",
                       "genus_abundance_table_decontam.tsv"))
loccode_rx <- "^[A-Z][0-9]+[A-D]$"
samples <- sort(grep(loccode_rx, names(amp), value = TRUE))

# ---- Sample matching ----
source("scripts/read_sample_metadata.R")
meta <- data.table::as.data.table(read_sample_metadata())
shot <- fread(file.path(data_dir, "alignment", "xtree_r232_2026", "bacteria_merged_decontam.csv"),
              select = c("sample", "dataset", "domain", "phylum", "class", "order",
                         "family", "genus", "min_cov", "Coverage_est"),
              showProgress = FALSE)[dataset == "baseline_bac_taxonomy_covs"]
libs <- unique(shot$sample)
libs <- libs[!str_detect(libs, "^(filtered_)?M-23-39[45]")]
lib_loc <- str_extract(libs, "(?<=_)[A-Z][0-9]+[A-D](?=_)")
matching <- data.table(sample = samples,
                       shotgun_library = vapply(samples, function(s) {
                         hit <- libs[lib_loc %in% s]
                         if (length(hit) != 1) stop("Expected 1 shotgun library for ", s,
                                                    ", found ", length(hit))
                         hit
                       }, character(1)))
matching <- merge(matching, meta, by.x = "sample", by.y = "loccode", all.x = TRUE)
stopifnot(nrow(matching) == 23, !anyNA(matching$kit_full))
fwrite(matching, file.path(out_dir, "sample_matching.csv"))
cat("Matched", nrow(matching), "16S samples to baseline shotgun libraries\n")

amp_tax <- data.table(taxon = amp$taxon)
for (r in c("domain", "phylum", "class", "order", "family", "genus"))
  amp_tax[, (r) := str_trim(str_match(taxon, paste0("(?:^|;)", substr(r, 1, 1),
                                                    "__([^;]+)"))[, 2])]
amp_keep <- amp_tax$domain %in% "Bacteria" &
  !str_detect(amp$taxon, regex("chloroplast|mitochondria", ignore_case = TRUE))
amp_counts <- as.matrix(amp[, ..samples])

# ---- Shotgun (23 matched libraries, bacteria, positive coverage) ----
shot <- shot[sample %in% matching$shotgun_library & domain == "d__Bacteria" & Coverage_est > 0]
shot[, sample := matching$sample[match(sample, matching$shotgun_library)]]
for (r in c("phylum", "class", "order", "family", "genus"))
  shot[, (r) := str_trim(str_remove(get(r), paste0("^", substr(r, 1, 1), "__")))]

shot_tax <- unique(shot[genus != "", .(genus, family, order, class, phylum)])
stopifnot(!anyDuplicated(shot_tax$genus))
fwrite(shot_tax, file.path(out_dir, "shotgun_genus_taxonomy.csv"))
fwrite(unique(amp_tax[amp_keep & !is.na(genus), .(genus, family, order, class, phylum)]),
       file.path(out_dir, "16S_genus_taxonomy.csv"))

write_matrix <- function(m, name) {
  fwrite(data.table(taxon = rownames(m), m), file.path(out_dir, paste0(name, ".csv")))
}
ra <- function(m) sweep(m, 2, pmax(colSums(m), .Machine$double.xmin), "/")

for (rank in ranks) {
  # 16S counts and relative abundance over named taxa at this rank.
  valid <- amp_keep & !is.na(amp_tax[[rank]]) & !str_detect(amp_tax[[rank]], unnamed_rx)
  m <- rowsum(amp_counts[valid, , drop = FALSE], amp_tax[[rank]][valid])
  m <- m[rowSums(m) > 0, , drop = FALSE]
  write_matrix(m, paste0("16S_", rank, "_counts"))
  write_matrix(ra(m), paste0("16S_", rank, "_RA"))

  # Shotgun Coverage_est relative abundance at each min_cov cutoff (strict >).
  q <- shot[get(rank) != ""]
  for (cut in shotgun_cutoffs) {
    w <- dcast(q[min_cov > cut, .(cov = sum(Coverage_est)), by = c(rank, "sample")],
               as.formula(paste(rank, "~ sample")), value.var = "cov", fill = 0)
    mm <- as.matrix(w[, -1, with = FALSE]); rownames(mm) <- w[[rank]]
    mm <- cbind(mm, matrix(0, nrow(mm), length(setdiff(samples, colnames(mm))),
                           dimnames = list(NULL, setdiff(samples, colnames(mm)))))[, samples]
    write_matrix(ra(mm), sprintf("shotgun_%s_mincov_%s_RA", rank, format(cut, scientific = FALSE)))
  }
  # Pooled maximum min_cov per taxon (for cutoff sweeps in the workbook).
  fwrite(q[, .(max_min_cov = max(min_cov)), by = .(taxon = get(rank))],
         file.path(out_dir, paste0("shotgun_", rank, "_max_min_cov.csv")))
}

# ---- Per-sample-pair genus detection counts across shotgun cutoffs ----
a <- fread(file.path(out_dir, "16S_genus_RA.csv"))
# Add the pooled genus-level Jaccard optimum as a real boxplot cutoff, rather
# than drawing it as an interpolated marker on the axis. The optimum is found
# from the same pooled taxon maxima AND the same cutoff grid as the overlap
# workbook (scripts/build_16s_overlap_xlsx.R): unique genomic coverage from
# 0.01% to 10% in 0.01% steps. Both must search the same grid or the two
# reported optima disagree.
genus_max <- shot[genus != "", .(max_min_cov = max(min_cov)), by = genus]
genus_16s <- a$taxon
genus_cuts <- CUTOFF_GRID
genus_jaccard <- vapply(genus_cuts, function(cut) {
  sg <- genus_max$genus[genus_max$max_min_cov > cut]
  length(intersect(genus_16s, sg)) / length(union(genus_16s, sg))
}, numeric(1))
genus_optimal_cutoff <- genus_cuts[which.max(genus_jaccard)]
if (abs(genus_optimal_cutoff - JACCARD_OPTIMAL_CUTOFF) > 1e-12)
  stop("Genus Jaccard optimum on the cutoff grid (", genus_optimal_cutoff,
       ") does not match JACCARD_OPTIMAL_CUTOFF (", JACCARD_OPTIMAL_CUTOFF,
       "); update the constant in scripts/config.R")
boxplot_cutoffs <- sort(unique(c(boxplot_cutoffs, genus_optimal_cutoff)))
cat("Genus Jaccard-optimal boxplot cutoff:", genus_optimal_cutoff, "\n")
pair_counts <- rbindlist(lapply(boxplot_cutoffs, function(cut) {
  rbindlist(lapply(samples, function(s) {
    A <- a$taxon[a[[s]] > 0]
    S <- unique(shot[sample == s & genus != "" & min_cov > cut, genus])
    data.table(sample = s, cutoff = cut,
               category = c("Shared", "16S-only", "Shotgun-only"),
               count = c(length(intersect(A, S)), length(setdiff(A, S)), length(setdiff(S, A))))
  }))
}))
fwrite(pair_counts, file.path(out_dir, "genus_pair_detection_counts_by_coverage.csv"))

# ---- GTDB r232 genus tree: one crown per observed genus ----
# Observed genera = 16S genera plus shotgun genera at the Jaccard-optimal cutoff.
ref_dir <- file.path(data_dir, "references", "gtdb_r232")
t <- read.tree(gzfile(file.path(ref_dir, "bac120_r232.tree.gz")))
tax <- read.delim(gzfile(file.path(ref_dir, "bac120_taxonomy_r232.tsv.gz")), header = FALSE,
                  col.names = c("accession", "lineage"), stringsAsFactors = FALSE)
tip_lineage <- tax$lineage[match(t$tip.label, tax$accession)]
stopifnot(!anyNA(tip_lineage))
t <- reorder.phylo(t, "postorder")
nt <- Ntip(t); nn <- nt + t$Nnode
depth <- node.depth.edgelength(t)
parent <- integer(nn); parent[t$edge[, 2]] <- t$edge[, 1]
labels <- str_trim(str_match(tip_lineage, ";g__([^;]*)")[, 2])
# A node carries a genus name only when every descendant tip has that name.
# "" is used purely as the not-yet-visited marker below, so no tip may carry it:
# an unnamed tip would make the propagation depend on sibling order.
stopifnot(!anyNA(labels), all(nzchar(labels)))
lab <- rep("", nn); lab[seq_len(nt)] <- labels
for (i in seq_len(nrow(t$edge))) {
  p <- t$edge[i, 1]; ch <- t$edge[i, 2]
  if (lab[p] == "") lab[p] <- lab[ch] else if (lab[p] != lab[ch]) lab[p] <- "MIXED"
}
crowns <- which(lab != "MIXED" & lab != "" & (parent == 0 | lab[pmax(parent, 1)] != lab))
nonmono <- names(which(table(lab[crowns]) > 1))

sopt <- fread(file.path(out_dir, paste0("shotgun_genus_mincov_", cutoff_label(JACCARD_OPTIMAL_CUTOFF), "_RA.csv")))
observed <- union(a$taxon, sopt$taxon)
not_in_tree <- setdiff(observed, lab[crowns])
split_names <- intersect(observed, nonmono)
if (length(c(not_in_tree, split_names)))
  cat("  Dropped from tree:", paste(c(not_in_tree, split_names), collapse = ", "), "\n")
cat("Tree: ", length(observed), "observed genera;", length(not_in_tree), "not in tree;",
    length(split_names), "non-monophyletic\n")
observed <- setdiff(observed, c(not_in_tree, split_names))

representative <- match(observed, labels)
crown <- crowns[match(observed, lab[crowns])]
tr <- keep.tip(t, t$tip.label[representative])
j <- match(tr$tip.label, t$tip.label[representative])
tip_edges <- match(seq_len(Ntip(tr)), tr$edge[, 2])
# Trim each tip branch back to its genus crown so tips represent whole genera.
tr$edge.length[tip_edges] <- tr$edge.length[tip_edges] -
  (depth[representative[j]] - depth[crown[j]])
stopifnot(min(tr$edge.length) > -1e-8)
tr$edge.length <- pmax(tr$edge.length, 0)
tr$tip.label <- observed[j]
write.tree(reorder.phylo(tr, "cladewise"), file.path(out_dir, "genus_tree.nwk"))
fwrite(data.table(taxon = observed,
                  representative_accession = t$tip.label[representative],
                  phylum = str_trim(str_match(tip_lineage[representative], ";p__([^;]*)")[, 2])),
       file.path(out_dir, "genus_crown_mapping.csv"))
cat("Saved 16S vs shotgun data products to", out_dir, "\n")
