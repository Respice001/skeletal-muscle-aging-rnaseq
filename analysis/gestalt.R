#!/usr/bin/env Rscript

source('figures/save_plot.R')
source('analysis/expression_helpers.R')
plot_gestalt <- function(name, draw, w = 9, h = 6) {
  save_plot(name, draw, w, h)
}
options(stringsAsFactors = FALSE)
set.seed(129643)
suppressPackageStartupMessages({
  library(data.table)
  library(tximport)
  library(edgeR)
  library(limma)
  library(fgsea)
  library(jsonlite)
})
dir.create('data/derived', recursive = TRUE, showWarnings = FALSE)

meta <- read.csv('data/metadata.csv')
stopifnot(!anyDuplicated(meta$sample_id), nrow(meta) == 53, !anyNA(meta))
geo <- readLines(gzfile('data/GSE129643_series_matrix.txt.gz'))
gsm <- read_geo_field(geo, '!Sample_geo_accession')[[1]]
titles <- read_geo_field(geo, '!Sample_title')[[1]]
chars <- read_geo_field(geo, '!Sample_characteristics_ch1')
age <- as.numeric(sub('age: ', '', chars[[2]]))
sex <- sub('gender: ', '', chars[[3]])
i <- match(meta$sample_id, gsm)
stopifnot(!anyNA(i), identical(meta$age, as.integer(age[i])), identical(meta$gender, sex[i]))
meta$title <- titles[i]
meta$sex <- factor(meta$gender, levels = c('Female', 'Male'))
meta$age10 <- (meta$age - 50) / 10
meta$sample_prefix <- factor(sub('^(S[12]).*', '\\1', meta$title))

quant_files <- list.files('data/raw_quant', pattern = 'quant.txt.gz$', full.names = TRUE)
ids <- sub('_.*', '', basename(quant_files))
stopifnot(!anyDuplicated(ids), setequal(ids, meta$sample_id))
quant_files <- setNames(quant_files[match(meta$sample_id, ids)], meta$sample_id)
reader <- function(x) as.data.frame(fread(cmd = paste('gzip -dc', shQuote(x))))
first <- reader(quant_files[1])
parts <- tstrsplit(first$Name, '|', fixed = TRUE)
stopifnot(length(parts) == 5, !anyDuplicated(first$Name))
anno <- unique(data.frame(gene_id = parts[[1]], symbol = parts[[3]], biotype = parts[[4]] ))
stopifnot(!anyDuplicated(anno$gene_id))
tx2gene <- data.frame(TXNAME = first$Name, GENEID = parts[[1]])

# サンプルごとの有効長を補正した推定カウントを用いる。
txi <- tximport(
  quant_files,
  type = 'salmon',
  tx2gene = tx2gene,
  countsFromAbundance = 'lengthScaledTPM',
  importer = reader
)
stopifnot(all(is.finite(txi$counts)), all(txi$counts >= 0), all(is.finite(txi$abundance)))
saveRDS(txi, 'data/derived/primary_txi.rds')
fwrite(anno, 'results/tables/gene_annotation.tsv', sep = '\t')
fwrite(meta, 'results/tables/primary_samples.tsv', sep = '\t')

design <- model.matrix(~ sex + age10, meta)
stopifnot(qr(design)$rank == ncol(design))
y0 <- DGEList(txi$counts)
keep <- filterByExpr(y0, design = design)
y <- calcNormFactors(y0[keep, , keep.lib.sizes = FALSE])
logcpm <- cpm(y, log = TRUE, prior.count = 2)
fwrite(
  data.frame(
    gene_id = rownames(y0),
    tested = keep,
    reason = ifelse(keep, 'tested', 'low_expression_filterByExpr')
  ),
  'results/tables/filtering.tsv',
  sep = '\t'
)

# 加齢効果を推定する前に、試料の組成と発現パターンを確認する。
qc <- data.frame(
  sample_id = meta$sample_id,
  age = meta$age,
  sex = meta$gender,
  prefix = meta$sample_prefix,
  assigned_fragments = colSums(txi$counts),
  genes_TPM1 = colSums(txi$abundance >= 1),
  TMM = y$samples$norm.factors,
  top10_TPM_fraction = apply(txi$abundance, 2, function(z) {
    sum(sort(z, decreasing = TRUE)[1:10]) / sum(z)
  })
)
pc <- prcomp(t(logcpm), center = TRUE, scale. = FALSE)
qc$PC1 <- pc$x[, 1]
qc$PC2 <- pc$x[, 2]
qc$median_sample_correlation <- apply(cor(logcpm), 1, median)
fwrite(qc, 'results/tables/primary_qc.tsv', sep = '\t')

colors <- colorRampPalette(c('#2878B5', '#E7B65A', '#C84949'))(100)
ac <- colors[1 + floor((meta$age - min(meta$age)) / diff(range(meta$age)) * 99)]
plot_gestalt(
  '01_cohort_qc',
  function() {
    par(mfrow = c(2, 2))
    hist(
      meta$age,
      breaks = seq(20, 90, 10),
      col = '#2878B5',
      main = 'A  Participant ages',
      xlab = 'Age (years)'
    )
    boxplot(
      assigned_fragments / 1e6 ~ sex,
      qc,
      col = c('#CC79A7', '#56B4E9'),
      ylab = 'Assigned fragments (millions)',
      main = 'B  Quantification totals'
    )
    plot(
      meta$age,
      qc$genes_TPM1,
      pch = 19,
      col = ac,
      xlab = 'Age',
      ylab = 'Genes with TPM >= 1',
      main = 'C  Detected genes'
    )
    plot(
      meta$age,
      qc$top10_TPM_fraction,
      pch = 19,
      col = ac,
      xlab = 'Age',
      ylab = 'Fraction of TPM in top 10 genes',
      main = 'D  Expression composition'
    )
  },
  10,
  8
)
# 加齢効果は性別を調整し、10歳当たりの変化として推定する。
fit_age_model <- function(y, design, coef) {
  model <- fit_ql(y, design, coef)
  y <- model$y
  fit <- model$fit
  de_table <- model$table
  de_table$gene_id <- rownames(de_table)
  de_table <- merge(anno, de_table, by = 'gene_id', sort = FALSE)
  de_table <- de_table[order(de_table$FDR), ]
  list(table = de_table, fit = fit, y = y)
}
primary <- fit_age_model(y, design, 'age10')
de <- primary$table

# 単一係数のQL F統計量から求める区間は近似値。
de$approx_SE <- ifelse(de$F > 0, abs(de$logFC) / sqrt(pmax(de$F, 0)), NA_real_)
de$approx_CI_low <- de$logFC - 1.96 * de$approx_SE
de$approx_CI_high <- de$logFC + 1.96 * de$approx_SE
fwrite(de, 'results/tables/primary_age.tsv', sep = '\t')

plot_gestalt(
  '02_pca_correlation',
  function() {
    par(mfrow = c(1, 2))
    v <- 100 * pc$sdev^2 / sum(pc$sdev^2)
    plot(
      pc$x[, 1:2],
      col = ac,
      pch = ifelse(meta$sex == 'Male', 16, 17),
      xlab = sprintf('PC1 (%.1f%%)', v[1]),
      ylab = sprintf('PC2 (%.1f%%)', v[2]),
      main = 'A  PCA: color indicates age'
    )
    legend('topright', c('Male', 'Female'), pch = c(16, 17), bty = 'n')
    o <- order(meta$age)
    image(
      cor(logcpm)[o, o],
      col = colorRampPalette(c('white', '#185A8D'))(50),
      axes = FALSE,
      main = 'B  Sample correlations (age sorted)'
    )
  },
  11,
  5
)
plot_gestalt(
  '03_age_differential_expression',
  function() {
    par(mfrow = c(1, 2))
    cc <- ifelse(de$FDR < .05, ifelse(de$logFC > 0, '#C84949', '#2878B5'), '#BDBDBD')
    plot(
      de$logFC,
      -log10(pmax(de$FDR, 1e-100)),
      pch = 16,
      cex = .5,
      col = cc,
      xlab = 'log2 fold change per decade',
      ylab = '-log10(BH FDR)',
      main = 'A  Age association'
    )
    abline(h = -log10(.05), lty = 2)
    ii <- head(order(de$FDR), 8)
    text(de$logFC[ii], -log10(de$FDR[ii]), de$symbol[ii], pos = 3, cex = .65)
    plot(
      de$logCPM,
      de$logFC,
      pch = 16,
      cex = .5,
      col = cc,
      xlab = 'Mean log2 CPM',
      ylab = 'log2 fold change per decade',
      main = 'B  Effect versus expression'
    )
    abline(h = 0, lty = 2)
  },
  11,
  5
)
plot_gestalt(
  '04_top_gene_heatmap',
  function() {
    sel <- head(de$gene_id, 30)
    scaled_expr <- t(scale(t(logcpm[sel, ])))
    rownames(scaled_expr) <- de$symbol[match(sel, de$gene_id)]
    heatmap(
      scaled_expr[, order(meta$age)],
      Rowv = NA,
      Colv = NA,
      scale = 'none',
      ColSideColors = ac[order(meta$age)],
      labCol = meta$age[order(meta$age)],
      margins = c(5, 8),
      col = colorRampPalette(c('#2878B5', 'white', '#C84949'))(100),
      main = 'Top 30 age-associated genes; age-sorted samples'
    )
  },
  10,
  9
)
plot_gestalt('05_mean_variance', function() {
  plotBCV(primary$y)
  title('Biological coefficient of variation')
})

# マーカー発現スコアは細胞比率を表さない。
sets <- list(
  Type_I = c('MYH7', 'TNNT1', 'TNNI1', 'ATP2A2'),
  Type_II = c('MYH1', 'MYH2', 'TNNT3', 'TNNI2', 'ATP2A1'),
  Immune = c('PTPRC', 'CD3D', 'CD3E', 'LST1', 'TYROBP'),
  Stromal = c('COL1A1', 'COL1A2', 'DCN', 'LUM', 'PDGFRA'),
  Endothelial = c('PECAM1', 'VWF', 'KDR', 'EMCN')
)
fwrite(
  data.frame(set = rep(names(sets), lengths(sets)), symbol = unlist(sets)),
  'results/tables/predefined_markers.tsv',
  sep = '\t'
)
scores <- sapply(sets, function(s) {
  ii <- which(anno$gene_id %in% rownames(logcpm) & anno$symbol %in% s)
  zz <- logcpm[anno$gene_id[ii], , drop = FALSE]
  colMeans(t(scale(t(zz))))
})
rownames(scores) <- meta$sample_id
fwrite(
  data.frame(sample_id = meta$sample_id, scores),
  'results/tables/marker_scores.tsv',
  sep = '\t'
)
scfit <- eBayes(lmFit(t(scores), design), trend = TRUE)
sc <- topTable(scfit, coef = 'age10', number = Inf, sort.by = 'none')
sc$marker_set <- rownames(sc)
fwrite(sc, 'results/tables/marker_age.tsv', sep = '\t')
plot_gestalt(
  '06_marker_scores',
  function() {
    par(mfrow = c(2, 3))
    for (s in colnames(scores)) {
      plot(
        meta$age,
        scores[, s],
        pch = 19,
        col = ac,
        xlab = 'Age',
        ylab = 'Mean gene-wise z score',
        main = s
      )
      abline(lm(scores[, s] ~ meta$age), col = '#444444')
    }
  },
  11,
  7
)

# 感度分析にも主解析の発現フィルターを使う。
sens <- list(
  prefix = model.matrix(~ sex + sample_prefix + age10, meta),
  composition = cbind(
    design,
    Immune = scores[, 'Immune'],
    Stromal = scores[, 'Stromal'],
    Type_I = scores[, 'Type_I']
  )
)
for (n in names(sens)) {
  s <- fit_age_model(y, sens[[n]], 'age10')
  fwrite(s$table, paste0('results/tables/sensitivity_', n, '.tsv'), sep = '\t')
}
dq <- model.matrix(~ sex + age10 + I(age10^2), meta)
q <- fit_age_model(y, dq, 'I(age10^2)')
fwrite(q$table, 'results/tables/exploratory_quadratic.tsv', sep = '\t')
for (se in levels(meta$sex)) {
  idx <- meta$sex == se
  yy <- calcNormFactors(y[, idx])
  ss <- fit_age_model(yy, model.matrix(~age10, meta[idx, ]), 'age10')
  fwrite(ss$table, paste0('results/tables/exploratory_', se, '.tsv'), sep = '\t')
}

# 各試料を除いたときのlogCPM傾きを調べる。
top <- head(de$gene_id, 100)
loo <- sapply(seq_len(nrow(meta)), function(i) {
  lm.fit(design[-i, ], t(logcpm[top, -i, drop = FALSE]))$coefficients['age10', ]
})
base <- lm.fit(design, t(logcpm[top, , drop = FALSE]))$coefficients['age10', ]
fwrite(
  data.frame(
    gene_id = top,
    full_logCPM_slope = base,
    minimum_LOO_slope = apply(loo, 1, min),
    maximum_LOO_slope = apply(loo, 1, max),
    same_sign_fraction = rowMeans(sign(loo) == sign(base))
  ),
  'results/tables/influence_top100.tsv',
  sep = '\t'
)

pathways <- gmtPathways('data/reference/h.all.v2024.1.Hs.symbols.gmt')
gsea <- hallmark_fit(de, pathways)
fwrite(gsea, 'results/tables/primary_hallmark.tsv', sep = '\t')
plot_gestalt(
  '07_hallmark_enrichment',
  function() {
    top_pathways <- as.data.frame(head(gsea, 20))
    top_pathways <- top_pathways[order(top_pathways$NES), ]
    par(mar = c(4, 19, 3, 1))
    barplot(
      top_pathways$NES,
      names.arg = sub('HALLMARK_', '', top_pathways$pathway),
      horiz = TRUE,
      las = 1,
      col = ifelse(
        top_pathways$padj < .05,
        ifelse(top_pathways$NES > 0, '#C84949', '#2878B5'),
        '#BBBBBB'
      ),
      cex.names = .65,
      xlab = 'Normalized enrichment score',
      main = 'Hallmark pathways; gray = FDR >= 0.05'
    )
  },
  10,
  7
)
saveRDS(
  list(
    meta = meta,
    anno = anno,
    y = y,
    logcpm = logcpm,
    de = de,
    pathways = pathways,
    scores = scores,
    design = design
  ),
  'data/derived/primary_analysis.rds'
)
write_json(
  list(
    samples = nrow(meta),
    female = sum(meta$sex == 'Female'),
    male = sum(meta$sex == 'Male'),
    age_range = range(meta$age),
    genes_total = nrow(txi$counts),
    genes_tested = nrow(de),
    FDR05 = sum(de$FDR < .05),
    up = sum(de$FDR < .05 & de$logFC > 0),
    down = sum(de$FDR < .05 & de$logFC < 0),
    hallmark_FDR05 = sum(gsea$padj < .05),
    design = '~ sex + age10',
    effect = 'log2 fold change per 10 years',
    count_type = 'tximport lengthScaledTPM estimated counts'
  ),
  'results/tables/primary_summary.json',
  pretty = TRUE,
  auto_unbox = TRUE
)
