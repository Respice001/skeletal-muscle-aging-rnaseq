#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(limma)
  library(jsonlite)
})
source('figures/save_plot.R')
source('analysis/expression_helpers.R')
set.seed(159217)
for (path in c(
  'data/derived/three_cohort',
  'results/tables/three_cohort',
  'results/figures/three_cohort'
)) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
}
primary <- readRDS('data/derived/primary_analysis.rds')
mayo <- readRDS('data/derived/external_analysis.rds')

meta <- read.csv('data/external/GSE159217/metadata.csv')
stopifnot(
  nrow(meta) == 38,
  !anyDuplicated(meta$sample_id),
  !anyDuplicated(meta$title),
  all(meta$sex == 'Male'),
  sum(meta$group == 'Young') == 20,
  sum(meta$group == 'Old') == 18
)
meta$group <- factor(meta$group, levels = c('Young', 'Old'))
tabs <- lapply(meta$count_file, function(f) {
  sample_counts <- fread(
    cmd = paste('gzip -dc', shQuote(f)),
    header = FALSE,
    col.names = c('gene_id', 'count')
  )
  stopifnot(
    !anyDuplicated(sample_counts$gene_id),
    all(is.finite(sample_counts$count)),
    all(sample_counts$count >= 0),
    all(sample_counts$count == floor(sample_counts$count))
  )
  sample_counts
})
ref <- tabs[[1]]$gene_id
stopifnot(all(vapply(
  tabs,
  function(sample_counts) identical(sample_counts$gene_id, ref),
  logical(1)
)))
cts <- do.call(cbind, lapply(tabs, `[[`, 'count'))
rownames(cts) <- ref
colnames(cts) <- meta$sample_id
special <- !grepl('^ENSG[0-9]+([.][0-9]+)?$', ref)
fwrite(
  data.frame(feature = ref[special], cts[special, , drop = FALSE]),
  'results/tables/three_cohort/GSE159217_non_gene_features.tsv',
  sep = '\t'
)
cts <- cts[!special, , drop = FALSE]
rownames(cts) <- sub('[.][0-9]+$', '', rownames(cts))
stopifnot(!anyDuplicated(rownames(cts)))
annotation <- unique(rbind(
  primary$anno[, c('gene_id', 'symbol')],
  mayo$de[, c('gene_id', 'symbol')]
))
annotation <- annotation[!duplicated(annotation$gene_id), ]
annotation <- data.frame(
  gene_id = rownames(cts),
  symbol = annotation$symbol[match(rownames(cts), annotation$gene_id)]
)
annotation$symbol[is.na(annotation$symbol)] <- annotation$gene_id[is.na(annotation$symbol )]
fwrite(annotation, 'results/tables/three_cohort/GSE159217_annotation.tsv', sep = '\t')
fwrite(meta, 'results/tables/three_cohort/GSE159217_samples.tsv', sep = '\t')
design <- model.matrix(~group, meta)
y0 <- DGEList(cts)
keep <- filterByExpr(y0, design = design)
y <- calcNormFactors(y0[keep, , keep.lib.sizes = FALSE])
fwrite(
  data.frame(
    gene_id = rownames(cts),
    tested = keep,
    reason = ifelse(keep, 'tested', 'low_expression_filterByExpr')
  ),
  'results/tables/three_cohort/GSE159217_filtering.tsv',
  sep = '\t'
)
ql_result <- ql_fit(y, design, 'groupOld', annotation)
res <- ql_result$table
y <- ql_result$y
fwrite(res, 'results/tables/three_cohort/GSE159217_age.tsv', sep = '\t')
logcpm <- cpm(y, log = TRUE, prior.count = 2)
pc <- prcomp(t(logcpm))
qc <- data.frame(
  sample_id = meta$sample_id,
  group = meta$group,
  assigned_gene_counts = colSums(cts),
  TMM = y$samples$norm.factors,
  genes_CPM1 = colSums(cpm(y0) >= 1),
  top10_fraction = apply(cts, 2, function(z) {
    sum(sort(z, decreasing = TRUE)[1:10]) / sum(z)
  }),
  PC1 = pc$x[, 1],
  PC2 = pc$x[, 2],
  median_sample_correlation = apply(stats::cor(logcpm), 1, median)
)
fwrite(qc, 'results/tables/three_cohort/GSE159217_qc.tsv', sep = '\t')
plot_cohort(
  '01_GSE159217_QC',
  function() {
    par(mfrow = c(2, 2))
    v <- 100 * pc$sdev^2 / sum(pc$sdev^2)
    plot(
      pc$x[, 1:2],
      col = ifelse(meta$group == 'Old', '#B44848', '#2878B5'),
      pch = 19,
      xlab = sprintf('PC1 (%.1f%%)', v[1]),
      ylab = sprintf('PC2 (%.1f%%)', v[2]),
      main = 'A  Wageningen cohort PCA'
    )
    legend('topright', c('Young', 'Old'), col = c('#2878B5', '#B44848'), pch = 19, bty = 'n')
    boxplot(
      assigned_gene_counts / 1e6 ~ group,
      qc,
      col = c('#2878B5', '#B44848'),
      ylab = 'Assigned gene counts (millions)',
      main = 'B  Quantification totals'
    )
    plot(
      qc$genes_CPM1,
      qc$top10_fraction,
      pch = 19,
      col = ifelse(meta$group == 'Old', '#B44848', '#2878B5'),
      xlab = 'Genes with CPM >= 1',
      ylab = 'Top 10 gene fraction',
      main = 'C  Detection and composition'
    )
    plot(
      res$logFC,
      -log10(pmax(res$FDR, 1e-100)),
      pch = 16,
      cex = .5,
      col = ifelse(res$FDR < .05, ifelse(res$logFC > 0, '#B44848', '#2878B5'), 'grey75'),
      xlab = 'log2 FC: old minus young',
      ylab = '-log10(BH FDR)',
      main = 'D  Age-group associations'
    )
    abline(h = -log10(.05), lty = 2)
  },
  11,
  8
)
g <- hallmark_fit(res, primary$pathways, 159217)
fwrite(g, 'results/tables/three_cohort/GSE159217_hallmark.tsv', sep = '\t')
voom_data <- voom(y, design, plot = FALSE)
voom_fit <- eBayes(lmFit(voom_data, design), robust = TRUE)
voom_de <- topTable(voom_fit, coef = 'groupOld', n = Inf, sort.by = 'none', confint = TRUE)
voom_de$gene_id <- rownames(voom_de)
fwrite(voom_de, 'results/tables/three_cohort/GSE159217_voom.tsv', sep = '\t')
symbol <- annotation$symbol[match(rownames(y), annotation$gene_id)]
cam <- camera_hallmark(voom_data, design, 2, symbol, primary$pathways)
fwrite(cam, 'results/tables/three_cohort/GSE159217_hallmark_camera.tsv', sep = '\t')
hits <- primary$de[primary$de$FDR < .05, c('gene_id', 'symbol', 'logFC', 'FDR')]
names(hits)[3:4] <- c('primary_logFC', 'primary_FDR')
j <- match(hits$gene_id, res$gene_id)
hits$external_tested <- !is.na(j)
hits$external_logFC <- res$logFC[j]
hits$external_FDR <- res$FDR[j]
hits$external_status <- ifelse(
  !is.na(j),
  'tested',
  ifelse(
    hits$gene_id %in% rownames(cts),
    'not_tested_low_expression',
    'not_in_deposited_gene_reference'
  )
)
hits$replicated <- !is.na(j) & hits$external_FDR < .05 &
  hits$primary_logFC * hits$external_logFC > 0
fwrite(hits, 'results/tables/three_cohort/GSE159217_primary_candidates.tsv', sep = '\t')
saveRDS(
  list(
    meta = meta,
    counts = cts,
    y = y,
    logcpm = logcpm,
    de = res,
    annotation = annotation,
    design = design
  ),
  'data/derived/three_cohort/GSE159217.rds'
)
write_json(
  list(
    samples = nrow(meta),
    young = 20,
    old = 18,
    sex = 'all male',
    deposited_genes = nrow(cts),
    special_features = sum(special),
    genes_tested = nrow(res),
    DEG_FDR05 = sum(res$FDR < .05),
    up = sum(res$FDR < .05 & res$logFC > 0),
    down = sum(res$FDR < .05 & res$logFC < 0),
    voom_FDR05 = sum(voom_de$adj.P.Val < .05),
    hallmark_FDR05 = sum(g$padj < .05),
    camera_FDR05 = sum(cam$FDR < .05),
    primary_candidates_tested = sum(hits$external_tested),
    primary_candidates_replicated = sum(hits$replicated),
    PC1_percent = 100 * pc$sdev[1]^2 / sum(pc$sdev^2)
  ),
  'results/tables/three_cohort/GSE159217_summary.json',
  auto_unbox = TRUE,
  pretty = TRUE
)
