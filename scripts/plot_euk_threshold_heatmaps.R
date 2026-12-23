#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(stringr)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})
data_dir <- "data_packet"
plot_dir <- "plots"
dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

source("scripts/read_sample_metadata.R")
meta <- data.table::as.data.table(read_sample_metadata())
meta[, species := fifelse(species == "GALA", "Stylophora pistillata", species)]
meta[, kit := fcase(
  kit_full == "MolYsis Microbiome Kit", "MolYsis",
  kit_full == "QIAGEN AllPrep Micro DNA Kit", "AllPrep",
  kit_full == "QIAGEN Blood & Tissue DNA Kit", "Blood&Tissue",
  kit_full == "QIAGEN PowerSoil DNA Kit", "PowerSoil",
  default = kit_full
)]
euk <- fread(file.path(data_dir, "alignment", "xtree_r232_2026", "euk_merged.csv.gz"),
             showProgress = FALSE)
euk[, sample_id := sub("^filtered_", "", sub("\\.cov$", "", sample))]
euk[, loccode := str_extract(sample_id, "(?<=_)[A-Z][0-9]+[A-D](?=_)")]
euk <- euk[dataset == "baseline_euk_taxonomy_covs"]
euk <- merge(euk, meta[, .(loccode, species, kit)], by = "loccode")

source("scripts/euk_refs.R")
species_order <- c("Acropora sp.", "Stylophora pistillata",
                   "Millepora dichotoma", "Pocillopora favosa",
                   "Sclerophytum leptoclados")
kit_order <- c("MolYsis", "AllPrep", "Blood&Tissue", "PowerSoil")
species_cols <- c(
  "Acropora sp." = "#D95F02",
  "Stylophora pistillata" = "#66A61E",
  "Millepora dichotoma" = "#1B9E77",
  "Pocillopora favosa" = "#7570B3",
  "Sclerophytum leptoclados" = "#E7298A"
)
kit_cols <- c(MolYsis = "#E64B35", AllPrep = "#4DBBD5",
              `Blood&Tissue` = "#00A087", PowerSoil = "#7E6148")
pretty_ref <- function(x) {
  x <- str_replace(x, "_genome.*$", "")
  x <- str_replace(x, "_genomic$", "")
  x <- str_replace(x, "_scaffolds$", "")
  x <- str_replace(x, "_final_.*$", "")
  x <- str_replace(x, "_f2\\\\.ukon$", "")
  x <- str_replace(x, "_A$", "")
  x <- str_replace(x, "_C1$", " C1")
  x <- str_replace(x, "__", " ")
  str_replace_all(x, "_", " ")
}

make_heatmap <- function(cutoff) {
  x <- euk[min_cov > cutoff]
  if (!nrow(x)) return(NULL)
  x <- x[, .(cov = sum(Coverage_est, na.rm = TRUE)), by = .(Reference, sample_id, loccode)]
  sample_meta <- unique(euk[loccode %in% unique(x$loccode),
                            .(sample_id, loccode, species, kit)])
  sample_meta <- sample_meta[order(factor(species, levels = species_order),
                                   factor(kit, levels = kit_order), sample_id)]
  sample_order <- sample_meta$sample_id
  wide <- dcast(x, Reference ~ sample_id, value.var = "cov", fill = 0)
  mat <- as.matrix(wide[, -1, with = FALSE])
  rownames(mat) <- wide$Reference
  mat <- mat[, intersect(sample_order, colnames(mat)), drop = FALSE]
  totals <- colSums(mat); totals[totals == 0] <- 1
  mat <- sweep(mat, 2, totals, "/")
  mat_log <- log10(mat + 1e-6)
  row_class <- ifelse(euk_class_of(rownames(mat_log)) == "algae", "Algae", "Host/other")
  row_order <- order(row_class != "Algae", pretty_ref(rownames(mat_log)))
  mat_log <- mat_log[row_order, , drop = FALSE]
  row_class <- row_class[row_order]
  row_labels <- make.unique(pretty_ref(rownames(mat_log)))
  sample_meta <- sample_meta[match(colnames(mat_log), sample_meta$sample_id), ]
  top_ha <- HeatmapAnnotation(
    Host = sample_meta$species, Kit = sample_meta$kit,
    col = list(Host = species_cols, Kit = kit_cols),
    annotation_name_side = "left", simple_anno_size = unit(3.5, "mm")
  )
  left_ha <- rowAnnotation(
    Type = row_class,
    col = list(Type = c(Algae = "#D95F02", `Host/other` = "#7570B3")),
    annotation_name_side = "top", simple_anno_size = unit(3.5, "mm")
  )
  col_fun <- colorRamp2(c(-6, -4, -2, -1, 0),
                        c("#FFFFFF", "#F0F0F0", "#D9F0D3", "#78C679", "#238443"))
  Heatmap(
    mat_log, name = "log10(relative\\nabundance)", col = col_fun,
    top_annotation = top_ha, left_annotation = left_ha,
    cluster_rows = FALSE, cluster_columns = FALSE,
    show_row_names = TRUE, row_labels = row_labels,
    row_names_gp = gpar(fontsize = 8), show_column_names = FALSE,
    column_split = factor(sample_meta$species, levels = species_order),
    column_title_gp = gpar(fontsize = 9, fontface = "bold"),
    column_gap = unit(1.5, "mm"), border = TRUE,
    heatmap_legend_param = list(title = "Relative abundance")
  )
}
draw_one <- function(ht, title, file_base) {
  pdf(paste0(file_base, ".pdf"), width = 12, height = 8)
  draw(ht, merge_legend = TRUE, heatmap_legend_side = "bottom",
       annotation_legend_side = "bottom")
  dev.off()
  png(paste0(file_base, ".png"), width = 3600, height = 2400, res = 300)
  draw(ht, merge_legend = TRUE, heatmap_legend_side = "bottom",
       annotation_legend_side = "bottom")
  dev.off()
}
cuts <- c(`1pct` = 0.01, `2pct` = 0.02, `5pct` = 0.05, `10pct` = 0.10)
pdf(file.path(plot_dir, "euk_only_coverage_threshold_heatmaps.pdf"),
    width = 12, height = 8, onefile = TRUE)
for (nm in names(cuts)) {
  ht <- make_heatmap(cuts[[nm]])
  if (is.null(ht)) next
  title <- sprintf("Eukaryotic references; min_cov > %s%%", sub("pct", "", nm))
  grid.newpage()
  draw(ht, merge_legend = TRUE, heatmap_legend_side = "bottom",
       annotation_legend_side = "bottom")
  draw_one(ht, title, file.path(plot_dir, paste0("euk_only_min_cov_", nm, "_heatmap")))
  cat("Saved", nm, "\n")
}
dev.off()
