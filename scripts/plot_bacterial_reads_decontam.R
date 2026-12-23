#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(stringr)
  library(scales)
})

source("scripts/read_sample_metadata.R")
plot_dir <- "plots"
raw_path <- "data_packet/alignment/xtree_r232_2026/bacteria_merged.csv.gz"
clean_path <- "data_packet/alignment/xtree_r232_2026/bacteria_merged_decontam.csv"

meta <- as.data.table(read_sample_metadata())

load_counts <- function(path, label) {
  x <- fread(path, select = c("sample", "dataset", "Num_reads_est"), showProgress = FALSE)
  x <- x[dataset == "baseline_bac_taxonomy_covs"]
  x[, sample_id := sub("\\.cov$", "", sample)]
  z <- x[, .(reads = sum(Num_reads_est, na.rm = TRUE)), by = sample_id]
  z[, source := label]
  z
}

dat <- rbind(
  load_counts(raw_path, "Before decontamination"),
  load_counts(clean_path, "After decontamination"),
  fill = TRUE
)
dat <- dat[!str_detect(sample_id, "^M-23-39")]
dat[, loccode := str_extract(sample_id, "(?<=_)[A-Z][0-9]+[A-D](?=_)" )]
dat <- merge(dat, meta[, .(loccode, kit_full, species)], by = "loccode", all.x = FALSE)
dat[, source := factor(source, levels = c("Before decontamination", "After decontamination"))]
dat[, kit := factor(fcase(
  str_detect(kit_full, "Blood"), "Blood & Tissue",
  str_detect(kit_full, "PowerSoil"), "PowerSoil",
  str_detect(kit_full, "AllPrep"), "AllPrep",
  str_detect(kit_full, "MolYsis"), "MolYsis",
  default = NA_character_),
  levels = c("Blood & Tissue", "PowerSoil", "AllPrep", "MolYsis"))]
dat <- dat[!is.na(kit)]
host_order <- c("Acropora sp.", "Stylophora pistillata", "Millepora dichotoma",
                "Pocillopora favosa", "Sclerophytum leptoclados")
host_cols <- c("Acropora sp." = "#D95F02", "Stylophora pistillata" = "#66A61E",
               "Millepora dichotoma" = "#1B9E77", "Pocillopora favosa" = "#7570B3",
               "Sclerophytum leptoclados" = "#E7298A")
stopifnot(all(dat$species %in% host_order))
dat[, host := factor(species, levels = host_order)]
# Within each kit, libraries are grouped by host (host strip below the points).
ord <- unique(dat[, .(kit, host, sample_id)])
setorder(ord, kit, host, sample_id)
ord[, sample_index := seq_len(.N), by = kit]
dat <- merge(dat, ord[, .(sample_id, sample_index)], by = "sample_id")

stopifnot(nrow(dat) == 270L, uniqueN(dat$sample_id) == 135L, all(!is.na(dat$reads)))

y_breaks <- c(3e4, 1e5, 3e5, 1e6, 3e6)
strip_top <- min(dat$reads) / 1.5
strip_bot <- strip_top / 1.35
p <- ggplot(dat, aes(x = sample_index, y = reads)) +
  geom_rect(data = ord, aes(xmin = sample_index - 0.5, xmax = sample_index + 0.5,
                            ymin = strip_bot, ymax = strip_top, fill = host),
            inherit.aes = FALSE) +
  geom_line(aes(group = sample_id), color = "grey50", alpha = 0.55, linewidth = 0.3) +
  # Before = open grey ring, after = smaller filled red dot, so an unchanged
  # library still shows both.
  geom_point(data = dat[source == "Before decontamination"], shape = 21, size = 1.3,
             stroke = 0.4, color = "#7F7F7F", fill = NA) +
  geom_point(data = dat[source == "After decontamination"], shape = 16, size = 0.75,
             color = "#D73027") +
  facet_wrap(~kit, nrow = 1, scales = "free_x") +
  scale_y_log10(labels = label_number(scale_cut = cut_short_scale()), breaks = y_breaks,
                expand = expansion(mult = c(0, 0.04))) +
  scale_fill_manual(values = host_cols, guide = "none") +
  scale_x_continuous(breaks = NULL, minor_breaks = NULL, expand = expansion(add = 1)) +
  labs(x = "Libraries (grouped by host)", y = "Bacterial reads") +
  theme_classic(base_size = 8) +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 7),
        panel.spacing.x = unit(8, "pt"),
        plot.margin = margin(5, 10, 5, 5))

ggsave(file.path(plot_dir, "fig2a_bacterial_reads.pdf"), p,
       width = 8.5, height = 2.2, device = cairo_pdf)
ggsave(file.path(plot_dir, "fig2a_bacterial_reads.png"), p,
       width = 8.5, height = 2.2, dpi = 300)

# Legend strip: before/after symbols and host colours.
leg <- data.frame(x = 1, y = 1)
p_decontam_legend <- ggplot(leg, aes(x, y)) +
  geom_point(aes(shape = "Before decontamination"), alpha = 0) +
  geom_point(aes(shape = "After decontamination"), alpha = 0) +
  geom_tile(data = data.frame(x = 1, y = 1, host = factor(host_order, levels = host_order)),
            aes(fill = host), alpha = 0) +
  scale_shape_manual(values = c("Before decontamination" = 21, "After decontamination" = 16),
                     breaks = c("Before decontamination", "After decontamination"), name = NULL,
                     guide = guide_legend(order = 1, override.aes = list(
                       alpha = 1, size = c(1.8, 1.2), colour = c("#7F7F7F", "#D73027"),
                       fill = NA, stroke = 0.5))) +
  scale_fill_manual(values = host_cols, name = "Host", breaks = host_order,
                    labels = lapply(host_order, function(h) bquote(italic(.(h)))),
                    guide = guide_legend(order = 2, nrow = 1, override.aes = list(alpha = 1))) +
  theme_void(base_size = 7) +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 7),
        legend.title = element_text(size = 7),
        legend.key.size = unit(8, "pt"),
        legend.spacing.x = unit(12, "pt"),
        legend.box = "vertical", legend.box.just = "center",
        legend.margin = margin(0, 0, 0, 0))
ggsave(file.path(plot_dir, "legend_decontam.png"), p_decontam_legend,
       width = 8.5, height = 0.45, dpi = 300)
ggsave(file.path(plot_dir, "legend_decontam.pdf"), p_decontam_legend,
       width = 8.5, height = 0.45, device = cairo_pdf)
cat("Saved before/after bacterial read-count panel\n")
