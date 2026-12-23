# ============================================================
# Shared helpers for assembling final figures in FIGURES_AND_TABLES.
#
# Sourced by scripts/build_main_figures.R and scripts/build_supp_figures.R.
# Every input panel must have been written by the current run of
# scripts/generate_figures.R (newer than plots/.last_run); anything older stops
# the build instead of being silently published.
# ============================================================
suppressPackageStartupMessages({
  library(patchwork); library(ggplot2); library(grid); library(png)
})

plot_dir <- "plots"
final_dir <- "FIGURES_AND_TABLES"
dir.create(final_dir, showWarnings = FALSE, recursive = TRUE)
stamp <- file.path(plot_dir, ".last_run")
if (!file.exists(stamp)) stop("No run stamp; run Rscript scripts/generate_figures.R")
run_start <- file.mtime(stamp)

# A panel path, checked to exist and to come from this run.
current <- function(name) {
  path <- file.path(plot_dir, name)
  if (!file.exists(path)) stop("Missing panel: ", path)
  if (file.mtime(path) < run_start)
    stop("Stale panel (older than the last run): ", path)
  path
}

# Panels keep their native aspect ratio (never stretched); the layouts size each
# cell from the panel's saved dimensions so cells and panels match.
read_panel <- function(name) {
  x <- png::readPNG(current(name), native = FALSE)
  wrap_elements(full = rasterGrob(x, interpolate = TRUE))
}
aspect <- function(name) {            # width / height of a saved panel
  d <- dim(png::readPNG(current(name), native = TRUE))
  d[2] / d[1]
}
inches <- function(name) {            # c(width, height) of a 300 dpi panel
  dim(png::readPNG(current(name), native = TRUE))[2:1] / 300
}

tags <- theme(plot.tag = element_text(face = "bold", size = 9),
              plot.tag.position = c(.01, .99),
              plot.margin = margin(10, 7, 7, 18))

save_fig <- function(fig, name, w, h) {
  ggsave(file.path(final_dir, name), fig, width = w, height = h, limitsize = FALSE)
  cat("Saved", file.path(final_dir, name), "\n")
}

# Single-column stack of PNG panels, tagged A, B, C …; each row's height
# follows from its panel's aspect ratio.
stack_column <- function(panels, width, file) {
  h <- width / sapply(panels, aspect)
  fig <- wrap_plots(Map(function(p, tag) read_panel(p) + labs(tag = tag),
                        panels, LETTERS[seq_along(panels)]), ncol = 1) +
    plot_layout(heights = h) & tags
  save_fig(fig, file, width, sum(h))
}

# Publish a panel that is already a finished vector figure.
copy_panel <- function(panel, file) {
  file.copy(current(panel), file.path(final_dir, file), overwrite = TRUE)
  cat("Saved", file.path(final_dir, file), "\n")
}

# Publish a table or workbook unchanged.
copy_table <- function(name, file) {
  file.copy(current(name), file.path(final_dir, file), overwrite = TRUE)
  cat("Saved", file.path(final_dir, file), "\n")
}

# A raster panel with its letter drawn on top. The raster is inset slightly
# (0.955 of the cell, centred at 0.5225) so the letter sits in the panel's own
# margin rather than on top of its axis labels; these two numbers were set by
# eye against the Figure 3 panels and apply to that figure's 300 dpi exports.
tag_panel <- function(name, label) {
  x <- png::readPNG(current(name), native = FALSE)
  g <- grobTree(
    rasterGrob(x, x = unit(0.5225, "npc"), y = unit(0.5, "npc"),
               width = unit(0.955, "npc"), height = unit(1, "npc"),
               just = c("center", "center")),
    textGrob(label, x = unit(0.008, "npc"), y = unit(0.99, "npc"),
             hjust = 0, vjust = 1,
             gp = gpar(fontface = "bold", fontsize = 9))
  )
  wrap_elements(full = g)
}

# White-backed composite theme used by the stacked main figures.
composite_theme <- theme(
  plot.tag = element_text(face = "bold", size = 9),
  plot.tag.position = c(.01, .99),
  plot.margin = margin(10, 7, 7, 18),
  plot.background = element_rect(fill = "white", color = NA))
