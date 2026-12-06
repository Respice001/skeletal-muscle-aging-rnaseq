#!/usr/bin/env Rscript

source('figures/save_plot.R')
source('analysis/expression_helpers.R')
options(stringsAsFactors = FALSE)
set.seed(129643)
suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(limma)
  library(jsonlite)
})
primary <- readRDS('data/derived/primary_analysis.rds')
mayo <- readRDS('data/derived/external_analysis.rds')
design <- primary$design
voom_data <- voom(primary$y, design, plot = FALSE)
voom_fit <- eBayes(lmFit(voom_data, design), robust = TRUE)
voom_de <- topTable(voom_fit, coef = 'age10', n = Inf, sort.by = 'none')
voom_de$gene_id <- rownames(voom_de)
voom_de$symbol <- primary$anno$symbol[match(voom_de$gene_id, primary$anno$gene_id )]
fwrite(voom_de, 'results/tables/sensitivity_limma_voom.tsv', sep = '\t')

# cameraの遺伝子間相関は0.01に固定する。
for (cohort in c('primary', 'external')) {
  cohort_data <- if (cohort == 'primary') {
    primary
  } else {
    mayo
  }
  cohort_design <- if (cohort == 'primary') {
    design
  } else {
    model.matrix(~group, cohort_data$meta)
  }
  ann <- if (cohort == 'primary') {
    primary$anno
  } else {
    data.frame(gene_id = cohort_data$de$gene_id, symbol = cohort_data$de$symbol)
  }
  sym <- ann$symbol[match(rownames(cohort_data$y), ann$gene_id)]
  cohort_voom <- voom(cohort_data$y, cohort_design, plot = FALSE)
  camera_result <- camera_hallmark(
    cohort_voom,
    cohort_design,
    ncol(cohort_design),
    sym,
    primary$pathways
  )
  fwrite(camera_result, paste0('results/tables/', cohort, '_hallmark_camera.tsv'), sep = '\t')
}

g <- hallmark_fit(primary$de, primary$pathways)
fwrite(g, 'results/tables/primary_hallmark.tsv', sep = '\t')
eg <- fread('results/tables/external_hallmark.tsv')
cg <- merge(
  g[, .(pathway, NES, padj)],
  eg[, .(pathway, NES, padj)],
  by = 'pathway',
  suffixes = c('_primary', '_external')
)
cg$same_direction <- sign(cg$NES_primary) == sign(cg$NES_external)
fwrite(cg, 'results/tables/cross_cohort_hallmark.tsv', sep = '\t')

f <- list.files('data/raw_quant', pattern = 'quant.txt.gz$', full.names = TRUE)
ref <- NULL
qa <- lapply(f, function(p) {
  quant <- fread(cmd = paste('gzip -dc', shQuote(p)))
  stopifnot(
    all(c('Name', 'Length', 'EffectiveLength', 'TPM', 'NumReads') %in% names(quant)),
    !anyDuplicated(quant$Name),
    all(is.finite(as.matrix(quant[, .(Length, EffectiveLength, TPM, NumReads )]))),
    all(as.matrix(quant[, .(Length, EffectiveLength, TPM, NumReads)]) >= 0)
  )
  if (is.null(ref)) {
    ref <<- quant$Name
  }
  stopifnot(identical(ref, quant$Name))
  data.frame(
    sample_id = sub('_.*', '', basename(p)),
    transcripts = nrow(quant),
    TPM_sum = sum(quant$TPM),
    assigned_NumReads = sum(quant$NumReads),
    all_IDs_identical = TRUE,
    nonnegative_finite = TRUE
  )
})
fwrite(rbindlist(qa), 'results/tables/transcript_input_validation.tsv', sep = '\t')

# 性マーカーはラベルの妥当性確認に用いる。
markers <- c('XIST', 'RPS4Y1', 'DDX3Y', 'KDM5D', 'UTY')
mi <- primary$anno[
  primary$anno$symbol %in% markers & primary$anno$gene_id %in% rownames(primary$logcpm),
]
sx <- cbind(
  primary$meta[, c('sample_id', 'age', 'gender')],
  t(primary$logcpm[mi$gene_id, , drop = FALSE])
)
names(sx)[-(1:3)] <- make.unique(mi$symbol)
fwrite(sx, 'results/tables/sex_marker_expression.tsv', sep = '\t')

q <- fread('results/tables/primary_qc.tsv')
diag <- list(
  negative_F_count = sum(primary$de$F < 0),
  minimum_F = min(primary$de$F),
  rank_handling = 'Negative F from numerical precision clamped to 0 for ranking only; original F retained',
  design_rank = qr(design)$rank,
  design_columns = ncol(design),
  age_sex_p = summary(lm(age ~ sex, primary$meta))$coefficients[2, 4],
  PC1_age_spearman = cor(q$PC1, q$age, method = 'spearman'),
  PC1_prefix_R2 = summary(lm(PC1 ~ prefix, q))$r.squared,
  QC_exclusions = 0
)
write_json(diag, 'results/tables/diagnostics.json', auto_unbox = TRUE, pretty = TRUE)

top <- primary$de$gene_id[primary$de$FDR < .05]
sel <- c(top, head(primary$de$gene_id[primary$de$FDR >= .05], 2))
plotgenes <- function() {
  par(mfrow = c(2, 3), mar = c(4, 4, 3, 1), las = 1, bty = 'l')
  for (id in sel) {
    j <- match(id, primary$de$gene_id)
    plot(
      primary$meta$age,
      primary$logcpm[id, ],
      pch = ifelse(primary$meta$sex == 'Male', 16, 17),
      col = ifelse(primary$meta$sex == 'Male', '#2878B5', '#CC79A7'),
      xlab = 'Age (years)',
      ylab = 'TMM log2 CPM',
      main = primary$de$symbol[j]
    )
    for (se in levels(primary$meta$sex)) {
      ii <- primary$meta$sex == se
      abline(
        lm(primary$logcpm[id, ii] ~ primary$meta$age[ii]),
        col = ifelse(se == 'Male', '#2878B5', '#CC79A7')
      )
    }
  }
}
pdf('results/figures/11_gene_age_relationships.pdf', 11, 7)
plotgenes()
dev.off()
png('results/figures/11_gene_age_relationships.png', 1760, 1120, res = 160)
plotgenes()
dev.off()

sensfiles <- c(
  prefix = 'sensitivity_prefix',
  composition = 'sensitivity_composition',
  quadratic = 'exploratory_quadratic',
  Female = 'exploratory_Female',
  Male = 'exploratory_Male'
)
sens <- lapply(names(sensfiles), function(n) {
  sensitivity_de <- fread(paste0('results/tables/', sensfiles[[n]], '.tsv'))
  j <- match(primary$de$gene_id, sensitivity_de$gene_id)
  data.frame(
    model = n,
    tested = nrow(sensitivity_de),
    FDR05 = sum(sensitivity_de$FDR < .05),
    logFC_spearman = if (n == 'quadratic') {
      NA_real_
    } else {
      cor(primary$de$logFC, sensitivity_de$logFC[j], method = 'spearman')
    },
    primary_hits_retained = if (n == 'quadratic') {
      NA_integer_
    } else {
      sum(sensitivity_de$FDR[j[primary$de$FDR < .05]] < .05)
    },
    primary_hit_direction = if (n == 'quadratic') {
      NA_integer_
    } else {
      sum(
        sign(sensitivity_de$logFC[j[primary$de$FDR < .05]]) ==
          sign(primary$de$logFC[primary$de$FDR < .05])
      )
    }
  )
})
fwrite(rbindlist(sens), 'results/tables/sensitivity_summary.tsv', sep = '\t')

# QC除外は感度分析に限る。
q$flag_TMM <- q$TMM > 4 | q$TMM < .25
q$flag_correlation <- q$median_sample_correlation < .75
q$flag_detected <- q$genes_TPM1 < 10000
q$QC_flag <- q$flag_TMM | q$flag_correlation | q$flag_detected
fwrite(q, 'results/tables/qc_flags.tsv', sep = '\t')
ok <- !q$QC_flag
if (any(!ok)) {
  qc_y <- calcNormFactors(primary$y[, ok])
  qc_design <- model.matrix(~ sex + age10, primary$meta[ok, ])
  qc_y <- estimateDisp(qc_y, qc_design, robust = TRUE)
  qc_de <- topTags(
    glmQLFTest(glmQLFit(qc_y, qc_design, robust = TRUE), coef = 'age10'),
    n = Inf
  )$table
  qc_de$gene_id <- rownames(qc_de)
  fwrite(qc_de, 'results/tables/exploratory_exclude_qc_flags.tsv', sep = '\t')
}

# 未検定と検定後の非有意を区別する。
hits <- primary$de[primary$de$FDR < .05, ]
ex <- mayo$de
j <- match(hits$gene_id, ex$gene_id)
hits$external_tested <- !is.na(j)
hits$external_logFC <- ex$logFC[j]
hits$external_FDR <- ex$FDR[j]
ext_filter <- fread('results/tables/external_filtering.tsv')
hits$external_status <- ifelse(
  is.na(j),
  ifelse(
    hits$gene_id %in% ext_filter$gene_id,
    'not_tested_low_expression',
    'not_present_in_external_matrix'
  ),
  'tested'
)
hits$voom_FDR <- voom_de$adj.P.Val[match(hits$gene_id, voom_de$gene_id)]
fwrite(hits, 'results/tables/primary_discoveries_with_validation.tsv', sep = '\t')

save_plot('09_cross_cohort_replication', function() {
  par(mfrow = c(1, 2))
  bc <- mayo$comparison
  col <- ifelse(
    bc$replicated_genomewide,
    ifelse(bc$logFC_primary > 0, '#C84949', '#2878B5'),
    '#BBBBBB'
  )
  plot(
    bc$logFC_primary,
    bc$logFC_external,
    pch = 16,
    cex = .5,
    col = col,
    xlab = 'Primary: log2 FC / decade',
    ylab = 'External: log2 FC old vs young',
    main = sprintf(
      'A  Shared genes: rho = %.3f',
      cor(bc$logFC_primary, bc$logFC_external, method = 'spearman')
    )
  )
  abline(h = 0, v = 0, lty = 2)
  ii <- which(bc$replicated_genomewide)
  text(
    bc$logFC_primary[ii],
    bc$logFC_external[ii],
    bc$symbol[ii],
    pos = ifelse(bc$logFC_primary[ii] < 0, 4, 2),
    cex = .65
  )
  null <- fread('results/tables/concordance_permutations.tsv')$concordance
  counts <- table(factor(null, levels = c(0, .5, 1)))
  barplot(
    counts,
    names.arg = c('0 / 2', '1 / 2', '2 / 2'),
    col = c('#BBBBBB', '#BBBBBB', '#C84949'),
    xlab = 'Same-direction genes under permuted group labels',
    ylab = 'Permutation count',
    main = 'B  Two genes: limited aggregate evidence'
  )
})
save_plot(
  '07_hallmark_enrichment',
  function() {
    top_pathways <- as.data.frame(head(g, 20))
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
    ii <- which(
      cg$pathway %in%
        c(
          'HALLMARK_OXIDATIVE_PHOSPHORYLATION',
          'HALLMARK_TNFA_SIGNALING_VIA_NFKB',
          'HALLMARK_MYOGENESIS'
        )
    )
    text(
      cg$NES_primary[ii],
      cg$NES_external[ii],
      sub('HALLMARK_', '', cg$pathway[ii]),
      pos = ifelse(cg$NES_primary[ii] > 0, 2, 4),
      cex = .6
    )
  },
  10,
  7
)
ps <- read_json('results/tables/primary_summary.json', simplifyVector = TRUE)
ps$hallmark_FDR05 <- sum(g$padj < .05)
write_json(ps, 'results/tables/primary_summary.json', pretty = TRUE, auto_unbox = TRUE)
es <- read_json('results/tables/external_summary.json', simplifyVector = TRUE)
es$hallmark_both_FDR05 <- sum(cg$padj_primary < .05 & cg$padj_external < .05 & cg$same_direction)
es$spearman_p <- NULL
es$spearman_p_note <- 'Gene-wise p-value underflowed to zero; omitted because correlated genes are not independent replicates'
write_json(es, 'results/tables/external_summary.json', pretty = TRUE, auto_unbox = TRUE)
