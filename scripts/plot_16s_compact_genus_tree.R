#!/usr/bin/env Rscript
# Facing GTDB r232 genus trees: shotgun (left) vs 16S (right), 23 matched samples.
# Tips: Shared / 16S-only / Shotgun-only (shotgun min_cov > Jaccard-optimal cutoff), plus pink
# "Shared but below shotgun cutoff" (detected by shotgun only at min_cov > 0).
# Dot size scales with mean relative abundance; branches coloured by phylum.
# All 16S branches stay opaque. Pink dots/lines use alpha 0.2, as do only the
# shotgun terminal branches attached to pink dots.
# Needs: Rscript scripts/build_16s_shotgun_comparison.R
suppressPackageStartupMessages(library(ape))

d <- file.path("data_packet", "16S_vs_shotgun")
o <- "plots"
source("scripts/config.R")
cutoff <- JACCARD_OPTIMAL_CUTOFF
cut_str <- cutoff_label(cutoff)   # cutoff_label() comes from scripts/config.R
cols <- c(Shared = "#009E73", "16S-only" = "#0072B2", "Shotgun-only" = "#D55E00",
          "Shared but below shotgun cutoff" = "#CC79A7")
below <- "Shared but below shotgun cutoff"

t <- read.tree(file.path(d, "genus_tree.nwk"))
read_mat <- function(f) read.csv(file.path(d, f), row.names = 1, check.names = FALSE)
a <- read_mat("16S_genus_RA.csv")
s <- read_mat(paste0("shotgun_genus_mincov_", cut_str, "_RA.csv"))
s0 <- read_mat("shotgun_genus_mincov_0_RA.csv")
am <- rowMeans(a); sm <- rowMeans(s); s0m <- rowMeans(s0)

keep <- intersect(t$tip.label, union(names(am[am > 0]), names(s0m[s0m > 0])))
t <- keep.tip(t, keep)
in16 <- keep %in% names(am[am > 0])
catg <- setNames(rep("Shotgun-only", length(keep)), keep)
catg[in16] <- "16S-only"
catg[in16 & keep %in% names(sm[sm > 0])] <- "Shared"
catg[in16 & keep %in% names(s0m[s0m > 0]) & !keep %in% names(sm[sm > 0])] <- below

cm <- read.csv(file.path(d, "genus_crown_mapping.csv"), check.names = FALSE)
ph <- setNames(cm$phylum, cm$taxon)[keep]
ph[is.na(ph) | ph == ""] <- "Other"
top <- names(sort(table(ph), decreasing = TRUE))[seq_len(min(12, length(unique(ph))))]
ph[!ph %in% top] <- "Other"
pcols <- setNames(c(scales::hue_pal()(length(top)), "#999999"), c(top, "Other"))
# Shared with the abundance scatter so phylum colours match across Figure 2.
write.csv(data.frame(phylum = names(pcols), colour = unname(pcols)),
          file.path(d, "genus_phylum_palette.csv"), row.names = FALSE)

# ---- Tree layout ----
ed <- data.frame(parent = t$edge[, 1], child = t$edge[, 2], len = t$edge.length)
rootn <- setdiff(unique(ed$parent), unique(ed$child))[1]
kids <- split(ed$child, ed$parent)
lens <- setNames(ed$len, paste(ed$parent, ed$child, sep = "_"))
ord <- integer()
walk <- function(n) {
  if (n <= Ntip(t)) ord <<- c(ord, n)
  for (ch in kids[[as.character(n)]]) walk(ch)
}
walk(rootn)
ytip <- setNames(seq(length(ord), 1), ord)
y <- numeric(max(t$Nnode + Ntip(t)))

depth <- numeric(length(y))
walkd <- function(n) {
  for (ch in kids[[as.character(n)]]) {
    depth[ch] <<- depth[n] + lens[[paste(n, ch, sep = "_")]]
    walkd(ch)
  }
}
walkd(rootn)
md <- max(depth, na.rm = TRUE)
xx <- function(n, left) if (left) .02 + .20 * depth[n] / md else .98 - .20 * depth[n] / md
tx <- c(left = .235, right = .765)

# Majority phylum below each node, for branch colour.
nodeph <- function(n) {
  if (n <= Ntip(t)) return(ph[t$tip.label[n]])
  vv <- vapply(kids[[as.character(n)]], nodeph, character(1))
  names(sort(table(vv), decreasing = TRUE))[1]
}
nph <- setNames(vapply(seq_along(y), nodeph, character(1)), seq_along(y))

# A node is drawn on a side only if some tip below it is detected by that method
# (left = shotgun at min_cov > 0, right = 16S).
active_method <- function(n, left) {
  if (n <= Ntip(t)) {
    v <- if (left) s0m[t$tip.label[n]] else am[t$tip.label[n]]
    return(!is.na(v) && v > 0)
  }
  any(vapply(kids[[as.character(n)]], active_method, logical(1), left = left))
}
getym <- function(n, left) {
  if (!active_method(n, left)) return(NA_real_)
  if (n <= Ntip(t)) return(ytip[as.character(n)])
  zz <- vapply(kids[[as.character(n)]], getym, numeric(1), left = left)
  mean(zz[is.finite(zz)])
}
yl <- vapply(seq_along(y), getym, numeric(1), left = TRUE)
yr <- vapply(seq_along(y), getym, numeric(1), left = FALSE)

render <- function(legends = TRUE) {
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, length(ord) + 1))
  # Dotted connectors between shared tips.
  shared <- t$tip.label[ord][catg[t$tip.label[ord]] %in% c("Shared", below)]
  for (nm in shared) {
    ii <- which(t$tip.label[ord] == nm)
    segments(.235, ytip[as.character(ord[ii])], .765, ytip[as.character(ord[ii])],
             col = adjustcolor(cols[catg[nm]], alpha.f = if (catg[nm] == below) .2 else 1),
             lty = 3, lwd = 1)
  }
  for (left in c(TRUE, FALSE)) {
    ys <- if (left) yl else yr
    for (n in seq_along(y)) {
      if (!is.finite(ys[n]) || !active_method(n, left)) next
      ch <- kids[[as.character(n)]]
      ch <- ch[vapply(ch, active_method, logical(1), left = left)]
      bc <- pcols[nph[as.character(n)]]
      if (is.na(bc)) bc <- "#999999"
      if (n > Ntip(t) && length(ch)) {
        segments(xx(n, left), min(ys[ch]), xx(n, left), max(ys[ch]), col = bc, lwd = .5)
        for (cc in ch) {
          fade <- left && cc <= Ntip(t) && catg[t$tip.label[cc]] == below
          segments(xx(n, left), ys[cc], xx(cc, left), ys[cc],
                   col = adjustcolor(pcols[nph[as.character(cc)]], alpha.f = if (fade) .2 else 1),
                   lwd = .5)
        }
      }
      if (n <= Ntip(t)) {
        nm <- t$tip.label[n]
        co <- cols[catg[nm]]
        v <- if (left) s0m[nm] else am[nm]
        if (is.na(v)) v <- 0
        ba <- if (catg[nm] == below) .2 else 1
        side <- if (left) "left" else "right"
        segments(xx(n, left), ys[n], tx[side], ys[n],
                 col = adjustcolor(bc, alpha.f = if (left) ba else 1), lwd = .55)
        points(tx[side], ys[n], pch = 21, bg = adjustcolor(co, alpha.f = ba),
               col = adjustcolor(co, alpha.f = ba), cex = .45 + 2 * sqrt(v))
      }
    }
  }
  # Keep method labels in the top margin, above the tree itself.
  mtext("SHOTGUN", side = 3, line = 0.2, at = .12, adj = 0,
        font = 2, cex = .75)
  mtext("16S", side = 3, line = 0.2, at = .88, adj = 1,
        font = 2, cex = .75)
  if (legends) {
    legend("bottom", legend = c("Shared", "16S-only", "Shotgun-only", "Shared below cutoff"),
           col = c(cols[1:3], adjustcolor(cols[4], alpha.f = .2)), pch = 16, ncol = 2,
           bty = "n", cex = .60, inset = -.10, xpd = NA)
    legend("bottom", legend = names(pcols), col = pcols, lty = 1, lwd = 2, horiz = FALSE,
           ncol = 4, bty = "n", cex = .42, inset = -.18, xpd = NA)
  }
}

pdf(file.path(o, "compact_genus_tree.pdf"), width = 5.2, height = 6.2)
par(mar = c(6, 0, 1, 0), xpd = NA); render(); dev.off()
png(file.path(o, "compact_genus_tree.png"), width = 1144, height = 1364, res = 220)
par(mar = c(6, 0, 1, 0), xpd = NA); render(); invisible(dev.off())

# ---- Figure 2 versions (single-column print size, 3.7 in wide, 8 pt text) ----
# Tree without legends; one shared legend strip goes at the bottom of Figure 2
# (category colours are shared with panel C, phylum colours with panel D).
png(file.path(o, "fig3a_genus_tree.png"), width = 3.7, height = 2.6,
    units = "in", res = 300, pointsize = 8)
par(mar = c(0.2, 0, 2, 0), xpd = NA); render(legends = FALSE); invisible(dev.off())

png(file.path(o, "fig3_legend.png"), width = 3.7, height = 0.62,
    units = "in", res = 300, pointsize = 8)
par(mar = c(0, 0, 0, 0), xpd = NA)
plot.new()
l1 <- legend("top", legend = c("Shared", "16S-only", "Shotgun-only", "Shared below cutoff"),
             col = cols[1:4], pt.bg = c(cols[1:3], adjustcolor(cols[4], alpha.f = .2)),
             pch = 21, pt.lwd = .8, horiz = TRUE,
             bty = "n", cex = .8, x.intersp = .8, text.width = NA)
legend(.5, l1$rect$top - l1$rect$h, xjust = .5, yjust = 1, legend = names(pcols), col = pcols,
       lty = 1, lwd = 2, ncol = 4, bty = "n", cex = .65, seg.len = 1.2, x.intersp = .6)
invisible(dev.off())
cat("Saved compact_genus_tree:", table(catg), "\n")
