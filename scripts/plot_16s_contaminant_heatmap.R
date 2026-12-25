#!/usr/bin/env Rscript
# Supplementary: 16S contaminant taxa removed by scripts/run_decontam.R.
# Relative abundance among all bacterial 16S reads in each sample, before
# removal. Rows are the removal entries written by run_decontam.R, each summing
# exactly the table rows it removed (data_packet/decontam/16S_removed_rows.csv;
# no taxon matching here), labelled with their rank, in two blocks by reason. Columns grouped by coral species, kit on top; real samples without
# host/kit metadata (e.g. ALLPrep, BT) form their own group.
# Needs: Rscript scripts/run_decontam.R
suppressPackageStartupMessages({
  library(data.table); library(stringr); library(ComplexHeatmap); library(circlize)
})

data_dir <- "data_packet"
o <- "plots"
kit_short <- c("MolYsis Microbiome Kit" = "MolYsis", "QIAGEN AllPrep Micro DNA Kit" = "AllPrep",
               "QIAGEN Blood & Tissue DNA Kit" = "Blood&Tissue", "QIAGEN PowerSoil DNA Kit" = "PowerSoil")
kit_fill <- c(MolYsis = "#E64B35", AllPrep = "#4DBBD5", "Blood&Tissue" = "#00A087",
              PowerSoil = "#7E6148", "No metadata" = "grey80")
host_order <- c("Acropora", "Stylophora", "Millepora", "Pocillopora", "Sclerophytum", "Other samples")

amp <- fread(file.path(data_dir, "16S", "gtdb_r232_reps_clean", "genus_abundance_table.tsv"))
samples <- setdiff(names(amp), c("taxon", "PCRneg1", "PCRneg2", "Pos"))
bact <- str_detect(amp$taxon, "^d__Bacteria") &
  !str_detect(amp$taxon, regex("chloroplast|mitochondria", ignore_case = TRUE))
counts <- as.matrix(amp[bact, ..samples])
ra <- sweep(counts, 2, pmax(colSums(counts), 1), "/")
lineages <- amp$taxon[bact]
stopifnot(!anyDuplicated(amp$taxon))

# The exact rows run_decontam.R removed, each assigned to one removal entry.
removed <- fread(file.path(data_dir, "decontam", "16S_removed_rows.csv"))
idx <- match(removed$taxon_row, lineages)
if (anyNA(idx)) stop("Removed rows not among bacterial rows: ",
                     paste(removed$taxon_row[is.na(idx)], collapse = "; "))
removed[, label := fifelse(rank == "genus", taxon, paste0(taxon, " (", rank, ")"))]
m <- rowsum(ra[idx, , drop = FALSE], removed$label)
m <- m[rowSums(m) > 0, , drop = FALSE]  # entries with reads in real samples
entry_method <- unique(removed[, .(label, method)])
stopifnot(!anyDuplicated(entry_method$label))
source <- factor(ifelse(entry_method$method[match(rownames(m), entry_method$label)] == "decontam",
                        "decontam (blanks)", "Manual curation"),
                 levels = c("decontam (blanks)", "Manual curation"))
stopifnot(!anyNA(source))

source("scripts/read_sample_metadata.R")
meta <- data.table::as.data.table(read_sample_metadata())
setnames(meta, "species", "host")
ann <- data.table(sample = samples)
ann[, `:=`(kit = unname(kit_short[meta$kit_full[match(sample, meta$loccode)]]),
           host = word(meta$host[match(sample, meta$loccode)], 1))]
cat("16S samples without host/kit metadata (shown as Other samples):",
    paste(ann[is.na(kit), sample], collapse = ", "), "\n")
ann[is.na(kit), `:=`(kit = "No metadata", host = "Other samples")]
ann[, host := factor(host, levels = host_order)]
ann[, kit := factor(kit, levels = names(kit_fill))]
setorder(ann, host, kit, sample)
m <- m[, ann$sample, drop = FALSE]

ht <- Heatmap(
  log10(m + 1e-6), name = "log10(RA)",
  col = colorRamp2(c(-6, -3, 0), c("#F7F7F7", "#91C4E8", "#2C5F8A")),
  top_annotation = HeatmapAnnotation(Kit = as.character(ann$kit), col = list(Kit = kit_fill)),
  column_split = ann$host, row_split = source,
  cluster_columns = FALSE, cluster_row_slices = FALSE,
  show_column_names = TRUE, column_names_gp = gpar(fontsize = 6),
  row_names_gp = gpar(fontsize = 7, fontface = "italic"),
  row_title_gp = gpar(fontsize = 8, fontface = "bold"),
  column_title_gp = gpar(fontsize = 7, fontface = "bold"),
  border = TRUE, column_gap = unit(1, "mm"), row_gap = unit(1, "mm"),
  heatmap_legend_param = list(title_gp = gpar(fontsize = 7), labels_gp = gpar(fontsize = 6))
)
pdf(file.path(o, "supp4_16S_contaminants.pdf"), width = 8, height = 1.8 + 0.18 * nrow(m))
draw(ht, merge_legend = TRUE, heatmap_legend_side = "bottom", annotation_legend_side = "bottom")
invisible(dev.off())
cat("Saved 16S_contaminant_heatmap:", nrow(m), "taxa,", ncol(m), "samples\n")
