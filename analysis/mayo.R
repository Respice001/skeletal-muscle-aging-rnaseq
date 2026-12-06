#!/usr/bin/env Rscript

source('figures/save_plot.R')
source('analysis/expression_helpers.R')
options(stringsAsFactors = FALSE)
set.seed(97084)
suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(jsonlite)
})
primary <- readRDS('data/derived/primary_analysis.rds')
f <- c(
  'data/external/GSE97084_GeneCount_raw.tsv.gz',
  'data/external/GSE97084_GeneCount_raw_2.tsv.gz'
)

tabs <- lapply(f, function(p) {
  as.data.frame(fread(cmd = paste('gzip -dc', shQuote(p))))
})
stopifnot(
  !anyDuplicated(tabs[[1]]$GeneID),
  !anyDuplicated(tabs[[2]]$GeneID),
  setequal(tabs[[1]]$GeneID, tabs[[2]]$GeneID)
)
tabs[[2]] <- tabs[[2]][match(tabs[[1]]$GeneID, tabs[[2]]$GeneID), ]
cols <- lapply(tabs, function(x) {
  grep('^s_.*GeneCount$', names(x), value = TRUE)
})
cts <- as.matrix(cbind(tabs[[1]][, cols[[1]]], tabs[[2]][, cols[[2]]]))
storage.mode(cts) <- 'numeric'
rownames(cts) <- tabs[[1]]$GeneID
stopifnot(
  all(is.finite(cts)),
  all(cts >= 0),
  all(cts == floor(cts)),
  !anyDuplicated(colnames(cts))
)
g <- readLines(gzfile('data/external/GSE97084_series_matrix.txt.gz'))
title <- read_geo_field(g, '!Sample_title')[[1]]
parts <- strsplit(title, ' ')
meta <- data.frame(
  sample_id = read_geo_field(g, '!Sample_geo_accession')[[1]],
  title = title,
  label = sapply(parts, '[', 1),
  group = sapply(parts, '[', 2),
  exercise = sapply(parts, '[', 3),
  time = sapply(parts, '[', 4)
)
meta$donor <- sub('[A-Z]$', '', meta$label)
meta$included <- meta$time == 'PreTraining'
meta$exclusion_reason <- ifelse(meta$included, 'included', 'post_training_repeated_measure')
fwrite(meta, 'results/tables/external_sample_selection.tsv', sep = '\t')
meta <- meta[meta$included, ]
stopifnot(nrow(meta) == 52, !anyDuplicated(meta$donor))
labels <- toupper(sub('-180_GeneCount$', '', sub('^s_', '', colnames(cts))))
stopifnot(!anyDuplicated(labels))
idx <- match(toupper(meta$label), labels)
stopifnot(!anyNA(idx))
meta$count_column <- colnames(cts)[idx]
meta$file <- factor(ifelse(idx <= length(cols[[1]]), 'file1', 'file2'))
cts <- cts[, idx]
colnames(cts) <- meta$sample_id
meta$group <- factor(meta$group, levels = c('Young', 'Old'))
fwrite(meta, 'results/tables/external_samples.tsv', sep = '\t')
design <- model.matrix(~group, meta)
y0 <- DGEList(cts)
keep <- filterByExpr(y0, design = design)
y <- calcNormFactors(y0[keep, , keep.lib.sizes = FALSE])
ql_model <- fit_ql(y, design, 'groupOld')
y <- ql_model$y
res <- ql_model$table
res$gene_id <- rownames(res)
res$symbol <- tabs[[1]]$GeneName[match(res$gene_id, tabs[[1]]$GeneID)]
res <- res[order(res$FDR), ]
fwrite(res, 'results/tables/external_age.tsv', sep = '\t')
fwrite(
  data.frame(
    gene_id = rownames(y0),
    tested = keep,
    reason = ifelse(keep, 'tested', 'low_expression_filterByExpr')
  ),
  'results/tables/external_filtering.tsv',
  sep = '\t'
)
logcpm <- cpm(y, log = TRUE, prior.count = 2)
pc <- prcomp(t(logcpm))
qc <- data.frame(
  sample_id = meta$sample_id,
  group = meta$group,
  file = meta$file,
  library_size = colSums(cts),
  detected_CPM1 = colSums(cpm(y0) >= 1),
  TMM = y$samples$norm.factors,
  PC1 = pc$x[, 1],
  PC2 = pc$x[, 2]
)
fwrite(qc, 'results/tables/external_qc.tsv', sep = '\t')
save_plot('08_external_qc', function() {
  par(mfrow = c(1, 2))
  plot(
    pc$x[, 1:2],
    pch = ifelse(meta$file == 'file1', 16, 17),
    col = ifelse(meta$group == 'Old', '#C84949', '#2878B5'),
    main = 'A  External cohort PCA',
    xlab = 'PC1',
    ylab = 'PC2'
  )
  legend(
    'topright',
    c('Young', 'Old', 'File 1', 'File 2'),
    col = c('#2878B5', '#C84949', 'black', 'black'),
    pch = c(16, 16, 16, 17),
    bty = 'n'
  )
  boxplot(
    log10(qc$library_size) ~ meta$group,
    col = c('#2878B5', '#C84949'),
    ylab = 'log10 counted fragments',
    main = 'B  Library size'
  )
})
file_design <- model.matrix(~ file + group, meta)
file_y <- estimateDisp(y, file_design, robust = TRUE)
file_de <- topTags(
  glmQLFTest(glmQLFit(file_y, file_design, robust = TRUE), coef = 'groupOld'),
  n = Inf
)$table
file_de$gene_id <- rownames(file_de)
fwrite(file_de, 'results/tables/external_sensitivity_file.tsv', sep = '\t')

# Ensembl IDで照合する。効果の単位とFDRの検定族はコホートごとに異なる。
gene_comparison <- merge(
  primary$de[, c('gene_id', 'symbol', 'logFC', 'FDR', 'PValue')],
  res[, c('gene_id', 'logFC', 'FDR', 'PValue')],
  by = 'gene_id',
  suffixes = c('_primary', '_external')
)
gene_comparison$same_direction <- sign(gene_comparison$logFC_primary) ==
  sign(gene_comparison$logFC_external)
selected <- gene_comparison$FDR_primary < .05
gene_comparison$external_FDR_selected <- NA_real_
gene_comparison$external_FDR_selected[selected] <- p.adjust(
  gene_comparison$PValue_external[selected],
  'BH'
)
gene_comparison$replicated_genomewide <- selected & gene_comparison$same_direction &
  gene_comparison$FDR_external < .05
gene_comparison$replicated_selected_family <- selected & gene_comparison$same_direction &
  gene_comparison$external_FDR_selected < .05
fwrite(gene_comparison, 'results/tables/cross_cohort_gene_comparison.tsv', sep = '\t')
rho <- cor.test(
  gene_comparison$logFC_primary,
  gene_comparison$logFC_external,
  method = 'spearman',
  exact = FALSE
)

# 遺伝子間相関を保つため、年齢群ラベルを置換する。
selected_ids <- gene_comparison$gene_id[selected]
base_dir <- sign(gene_comparison$logFC_primary[selected])
obs <- mean(gene_comparison$same_direction[selected])
null <- replicate(2000, {
  label <- sample(meta$group)
  delta <- rowMeans(logcpm[selected_ids, label == 'Old', drop = FALSE]) -
    rowMeans(logcpm[selected_ids, label == 'Young', drop = FALSE])
  mean(sign(delta) == base_dir)
})
pp <- (1 + sum(null >= obs)) / (length(null) + 1)
fwrite(
  data.frame(iteration = seq_along(null), concordance = null),
  'results/tables/concordance_permutations.tsv',
  sep = '\t'
)
save_plot('09_cross_cohort_replication', function() {
  par(mfrow = c(1, 2))
  col <- ifelse(
    gene_comparison$replicated_genomewide,
    ifelse(gene_comparison$logFC_primary > 0, '#C84949', '#2878B5'),
    '#BBBBBB'
  )
  plot(
    gene_comparison$logFC_primary,
    gene_comparison$logFC_external,
    pch = 16,
    cex = .5,
    col = col,
    xlab = 'Primary: log2 FC / decade',
    ylab = 'External: log2 FC old vs young',
    main = sprintf('A  Shared genes: rho = %.3f', rho$estimate)
  )
  abline(h = 0, v = 0, lty = 2)
  ii <- which(gene_comparison$replicated_genomewide)
  text(
    gene_comparison$logFC_primary[ii],
    gene_comparison$logFC_external[ii],
    gene_comparison$symbol[ii],
    pos = ifelse(gene_comparison$logFC_primary[ii] < 0, 4, 2),
    cex = .65
  )
  hist(
    null,
    breaks = 35,
    col = '#BBBBBB',
    xlim = range(c(null, obs)),
    main = 'B  Subject-label permutation',
    xlab = 'Directional agreement of primary discoveries'
  )
  abline(v = obs, col = '#C84949', lwd = 3)
})
gs <- hallmark_fit(res, primary$pathways)
fwrite(gs, 'results/tables/external_hallmark.tsv', sep = '\t')
pg <- fread('results/tables/primary_hallmark.tsv')
cg <- merge(
  pg[, .(pathway, NES, padj)],
  gs[, .(pathway, NES, padj)],
  by = 'pathway',
  suffixes = c('_primary', '_external')
)
cg$same_direction <- sign(cg$NES_primary) == sign(cg$NES_external)
fwrite(cg, 'results/tables/cross_cohort_hallmark.tsv', sep = '\t')
save_plot(
  '10_pathway_replication',
  function() {
    plot(
      cg$NES_primary,
      cg$NES_external,
      pch = 19,
      col = ifelse(cg$padj_primary < .05 & cg$padj_external < .05, '#C84949', '#999999'),
      xlab = 'Primary Hallmark NES',
      ylab = 'External Hallmark NES',
      main = 'Pathway-level replication'
    )
    abline(h = 0, v = 0, lty = 2)
    ii <- order(cg$padj_primary)[1:8]
    text(
      cg$NES_primary[ii],
      cg$NES_external[ii],
      sub('HALLMARK_', '', cg$pathway[ii]),
      pos = 3,
      cex = .55
    )
  },
  9,
  7
)
summary <- list(
  samples = nrow(meta),
  young = sum(meta$group == 'Young'),
  old = sum(meta$group == 'Old'),
  genes_tested = nrow(res),
  external_FDR05 = sum(res$FDR < .05),
  shared_tested = nrow(gene_comparison),
  primary_discoveries_shared = sum(selected),
  same_direction = sum(gene_comparison$same_direction[selected]),
  concordance = obs,
  replicated_genomewide = sum(gene_comparison$replicated_genomewide),
  replicated_selected_family = sum(gene_comparison$replicated_selected_family),
  spearman_rho = unname(rho$estimate),
  spearman_p = rho$p.value,
  concordance_subject_permutation_p = pp,
  permutations = 2000,
  hallmark_both_FDR05 = sum(cg$padj_primary < .05 & cg$padj_external < .05 & cg$same_direction),
  design = '~ age_group (sex unavailable)',
  effect = 'Old minus Young log2 fold change'
)
write_json(summary, 'results/tables/external_summary.json', pretty = TRUE, auto_unbox = TRUE)
saveRDS(
  list(meta = meta, y = y, logcpm = logcpm, de = res, comparison = gene_comparison),
  'data/derived/external_analysis.rds'
)
