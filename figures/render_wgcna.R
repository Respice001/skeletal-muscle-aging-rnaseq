args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: render_wgcna.R DISCOVERY_RDS OUTPUT_DIRECTORY")
}
suppressPackageStartupMessages(library(WGCNA))
stopifnot(capabilities("cairo"))
discovery <- readRDS(args[1])
out <- args[2]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
mods <- c("blue", "green", "red")
emphasis <- c(blue = "#405A73", green = "#186C69", red = "#AE5740")
cols <- c(
  black = "#34434B",
  blue = emphasis[["blue"]],
  brown = "#885F4B",
  green = emphasis[["green"]],
  red = emphasis[["red"]],
  turquoise = "#538D98",
  yellow = "#B18B4F",
  grey = "#B5BDBD"
)
stopifnot(
  length(discovery$net$dendrograms) == 1L,
  nrow(discovery$x) == 53L,
  ncol(discovery$x) == 8000L,
  length(discovery$modules) == 7L,
  all(names(discovery$colors) == colnames(discovery$x)),
  all(discovery$colors %in% names(cols))
)
hc <- discovery$net$dendrograms[[1]]
block <- discovery$net$blockGenes[[1]]
stopifnot(length(block) == 8000L, identical(sort(hc$order), seq_along(block)))

# 各モジュールのハブ順位上位5遺伝子を表示する。
hub_genes <- do.call(
  rbind,
  lapply(mods, function(m) {
    s <- discovery$genes[discovery$genes$module == m & is.finite(discovery$genes$hub_rank),]
    head(s[order(s$hub_rank, s$gene_id), c("gene_id", "symbol", "module", "hub_rank", "kME")], 5L)
  })
)
stopifnot(
  nrow(hub_genes) == 15L,
  !anyDuplicated(hub_genes$gene_id),
  all(as.character(hub_genes$module) == rep(mods, each = 5L))
)
rownames(hub_genes) <- NULL

# 各点で符号付き隣接度が高い2本の辺を選び、その和集合を表示する。
adj <- bicor(
  discovery$x[, hub_genes$gene_id, drop = FALSE],
  maxPOutliers = .05,
  pearsonFallback = "individual",
  use = "p"
)
adj <- ((1 + adj) / 2)^discovery$power
diag(adj) <- 0
stopifnot(
  all(is.finite(adj)),
  all(adj >= 0 & adj <= 1 + 1e-12),
  isSymmetric(unname(adj), tol = 1e-12)
)
keep <- matrix(FALSE, 15, 15)
for (i in 1:15) {
  eligible <- which(seq_len(15) != i)
  j <- eligible[order(-adj[i, eligible], hub_genes$gene_id[eligible])[1:2]]
  keep[i, j] <- TRUE
}
ij <- which((keep | t(keep)) & upper.tri(keep), arr.ind = TRUE)
edges <- data.frame(
  source = hub_genes$gene_id[ij[, 1]],
  target = hub_genes$gene_id[ij[, 2]],
  signed_adjacency = adj[ij]
)
stopifnot(length(unique(c(edges$source, edges$target))) == 15L)
write.table(
  hub_genes,
  file.path(out, "wgcna_vis_nodes.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)
write.table(
  edges,
  file.path(out, "wgcna_vis_edges.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)
write.table(
  data.frame(
    order = seq_along(hc$order),
    gene_id = names(discovery$colors)[block[hc$order]],
    module = unname(discovery$colors[block[hc$order]])
  ),
  file.path(out, "wgcna_vis_dendrogram_order.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

cairo_pdf(
  file.path(out, "figure_S3_R.pdf"),
  width = 7.10,
  height = 7.40,
  family = "sans",
  onefile = TRUE,
  bg = "white"
)
layout(matrix(1:4, ncol = 1), heights = c(2.65, .16, .65, 3.94))
ink <- "#25323B"
muted <- "#5B6268"
rule <- "#DFE1DC"
par(
  mar = c(.3, 3.7, 2.85, .6),
  mgp = c(2.25, .58, 0),
  tcl = -.23,
  col.axis = muted,
  col.lab = muted,
  col = ink
)
limits <- range(hc$height)
r <- diff(limits)
plot(
  hc,
  labels = FALSE,
  hang = .02,
  axes = FALSE,
  ann = FALSE,
  main = "",
  ylim = c(limits[1], limits[2] + .07 * r),
  col = ink,
  sub = "",
  xlab = "",
  ylab = ""
)
axis(
  2,
  at = pretty(limits, 4)[pretty(limits, 4) >= limits[1] & pretty(limits, 4) <= limits[2]],
  las = 1,
  cex.axis = .72,
  col = rule
)
mtext("1 - TOM", side = 2, line = 2.30, cex = .74, col = muted)
mtext(
  "A   Hierarchical clustering of discovery genes",
  side = 3,
  line = 1.10,
  adj = 0,
  cex = 1.07,
  font = 2,
  col = ink
)
mtext(
  "GESTALT  /  53 samples  /  8,000 genes",
  side = 3,
  line = .02,
  adj = 0,
  cex = .72,
  col = muted
)
idx <- seq_along(hc$order)
rib <- unname(cols[discovery$colors[block[hc$order]]])
rr <- rle(rib)
last <- cumsum(rr$lengths)
first <- c(0, head(last, -1))
par(mar = c(0, 3.7, 0, .6))
plot.new()
plot.window(c(1, 8000), c(0, 1), yaxs = "i")
rect(first + .5, .16, last + .5, .86, col = rr$values, border = NA)
par(mar = c(0, 2.4, .1, .7))
plot.new()
plot.window(c(0, 8), c(0, 1))
for (j in seq_along(cols)) {
  legend_x <- j - .95
  rect(legend_x, .55, legend_x + .22, .77, col = cols[j], border = NA)
  text(legend_x + .29, .66, names(cols)[j], adj = 0, cex = .65, col = muted)
}
text(
  .05,
  .16,
  "Ribbons show final module assignment; grey denotes unassigned genes.",
  adj = 0,
  cex = .67,
  col = muted
)
par(mar = c(.5, 1.1, .3, 1.1))
plot.new()
plot.window(c(0, 1), c(0, 1), xaxs = "i", yaxs = "i")
text(
  .008,
  .975,
  "B   Representative co-expression network",
  adj = 0,
  cex = 1.07,
  font = 2,
  col = ink
)
text(
  .008,
  .914,
  "Top 5 genes by kME in each of the three illustrated modules",
  adj = 0,
  cex = .74,
  col = muted
)
cent <- c(.17, .50, .83)
theta <- pi / 2 - 2 * pi * (0:4) / 5
xx <- rep(cent, each = 5) + rep(cos(theta) * .092, 3)
yy <- rep(.46 + sin(theta) * .198, 3)
for (m in seq_along(mods)) {
  rect(cent[m] - .152, .164, cent[m] + .152, .763, col = "#F5F6F2", border = NA)
  text(cent[m], .788, paste(mods[m], "module"), col = emphasis[m], cex = .77, font = 2)
}
for (k in order(edges$signed_adjacency)) {
  i <- ij[k, 1]
  j <- ij[k, 2]
  same <- hub_genes$module[i] == hub_genes$module[j]
  segments(
    xx[i],
    yy[i],
    xx[j],
    yy[j],
    col = adjustcolor(if (same) emphasis[[hub_genes$module[i]]] else muted, .62),
    lwd = .45 + 2.8 * edges$signed_adjacency[k]
  )
}
points(
  xx,
  yy,
  pch = 21,
  col = "white",
  bg = unname(emphasis[hub_genes$module]),
  cex = 1.55,
  lwd = 1
)
gene_label <- ifelse(
  is.na(hub_genes$symbol) | !nzchar(hub_genes$symbol),
  hub_genes$gene_id,
  hub_genes$symbol
)
for (i in 1:15) {
  vy <- sin(theta[((i - 1) %% 5) + 1])
  text(xx[i], yy[i] + ifelse(vy > 0, .042, -.042), gene_label[i], cex = .68, col = ink, font = 2)
}
segments(.018, .101, .072, .101, col = muted, lwd = .55)
segments(.018, .052, .072, .052, col = muted, lwd = 2.6)
text(.088, .101, "Weaker signed adjacency", adj = 0, cex = .65, col = muted)
text(.088, .052, "Stronger signed adjacency", adj = 0, cex = .65, col = muted)
text(
  .53,
  .079,
  "Edges: union of the 2 strongest neighbors per node.",
  adj = 0,
  cex = .67,
  col = muted
)
invisible(dev.off())
