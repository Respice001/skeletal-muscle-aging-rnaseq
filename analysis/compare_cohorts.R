#!/usr/bin/env Rscript
# 同じ高齢群対若年群の対比をコホート別に推定する。
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(limma)
})
source('figures/save_plot.R')
source('analysis/expression_helpers.R')
primary <- readRDS('data/derived/primary_analysis.rds')
mayo <- readRDS('data/derived/external_analysis.rds')
wageningen <- readRDS('data/derived/three_cohort/GSE159217.rds')
txi <- readRDS('data/derived/primary_txi.rds')
set.seed(159219)

sel <- primary$meta$age < 40 | primary$meta$age >= 65
gestalt_meta <- primary$meta[sel, ]
gestalt_meta$group <- factor(
  ifelse(gestalt_meta$age >= 65, 'Old', 'Young'),
  levels = c('Young', 'Old')
)
meta <- list(
  GESTALT_group = gestalt_meta,
  GESTALT_male = gestalt_meta[gestalt_meta$sex == 'Male', ],
  Mayo = mayo$meta,
  Wageningen = wageningen$meta
)
for (cohort in names(meta)) {
  meta[[cohort]]$group <- factor(meta[[cohort]]$group, levels = c('Young', 'Old'))
  fwrite(
    meta[[cohort]],
    paste0('results/tables/three_cohort/harmonized_', cohort, '_samples.tsv'),
    sep = '\t'
  )
}
cts <- list(
  GESTALT_group = txi$counts[, gestalt_meta$sample_id],
  GESTALT_male = txi$counts[, meta$GESTALT_male$sample_id],
  Mayo = mayo$y$counts,
  Wageningen = wageningen$counts
)
# GESTALTの全性別モデルのみ性別で調整する。Mayoは個別解析のフィルターを通過済み。
design <- list()
tested_ids <- list()
for (cohort in names(meta)) {
  formula <- if (cohort == 'GESTALT_group') ~ sex + group else ~ group
  design[[cohort]] <- model.matrix(formula, meta[[cohort]])
  counts <- DGEList(cts[[cohort]])
  expressed <- filterByExpr(counts, design = design[[cohort]])
  tested_ids[[cohort]] <- rownames(counts)[expressed]
}

# 共通集合は独立した3コホートから作り、GESTALTの男性限定解析にも適用する。
common <- intersect(tested_ids$GESTALT_group, tested_ids$Mayo)
common <- intersect(common, tested_ids$Wageningen)
stopifnot(length(common) > 10000)
fwrite(
  data.frame(gene_id = common),
  'results/tables/three_cohort/common_gene_universe.tsv',
  sep = '\t'
)
annotation <- wageningen$annotation
annotation <- rbind(
  annotation,
  primary$anno[!primary$anno$gene_id %in% annotation$gene_id, c('gene_id', 'symbol')]
)
results <- list()
models <- list()
vooms <- list()
summary <- list()
halls <- list()
cams <- list()

for (cohort in names(cts)) {
  cc <- cts[[cohort]][common, , drop = FALSE]
  tmm_dge <- calcNormFactors(DGEList(cc))
  ql_result <- ql_fit(tmm_dge, design[[cohort]], 'groupOld', annotation)
  results[[cohort]] <- ql_result$table
  models[[cohort]] <- ql_result$y
  fwrite(
    ql_result$table,
    paste0('results/tables/three_cohort/harmonized_', cohort, '_edgeR.tsv'),
    sep = '\t'
  )
  voom_data <- voom(ql_result$y, design[[cohort]], plot = FALSE)
  voom_fit <- eBayes(lmFit(voom_data, design[[cohort]]), robust = TRUE)
  j <- match('groupOld', colnames(design[[cohort]]))
  voom_de <- topTable(voom_fit, coef = j, n = Inf, sort.by = 'none', confint = TRUE)
  voom_de$gene_id <- rownames(voom_de)
  voom_de$SE_moderated <- voom_fit$stdev.unscaled[, j] * sqrt(voom_fit$s2.post)
  voom_de$symbol <- annotation$symbol[match(voom_de$gene_id, annotation$gene_id )]
  vooms[[cohort]] <- voom_de
  fwrite(
    voom_de,
    paste0('results/tables/three_cohort/harmonized_', cohort, '_voom.tsv'),
    sep = '\t'
  )
  halls[[cohort]] <- hallmark_fit(
    ql_result$table,
    primary$pathways,
    159219 + match(cohort, names(cts))
  )
  fwrite(
    halls[[cohort]],
    paste0('results/tables/three_cohort/harmonized_', cohort, '_hallmark.tsv'),
    sep = '\t'
  )
  sy <- annotation$symbol[match(common, annotation$gene_id)]
  cam <- camera_hallmark(voom_data, design[[cohort]], j, sy, primary$pathways)
  cams[[cohort]] <- cam
  fwrite(
    cam,
    paste0('results/tables/three_cohort/harmonized_', cohort, '_camera.tsv'),
    sep = '\t'
  )
  summary[[cohort]] <- data.frame(
    cohort = cohort,
    samples = nrow(meta[[cohort]]),
    Young = sum(meta[[cohort]]$group == 'Young'),
    Old = sum(meta[[cohort]]$group == 'Old'),
    common_genes = length(common),
    edgeR_FDR05 = sum(ql_result$table$FDR < .05),
    voom_FDR05 = sum(voom_de$adj.P.Val < .05),
    common_BCV = sqrt(ql_result$y$common.dispersion),
    median_tagwise_BCV = median(sqrt(ql_result$y$tagwise.dispersion)),
    median_logCPM_residual_SD = median(apply(
      qr.resid(qr(design[[cohort]]), t(cpm(ql_result$y, log = TRUE, prior.count = 2))),
      2,
      sd
    ))
  )
}
fwrite(
  rbindlist(summary),
  'results/tables/three_cohort/harmonized_cohort_summary.tsv',
  sep = '\t'
)

# 遺伝子間には相関があるため、順位相関は記述統計として扱う。
pair <- rbindlist(lapply(
  combn(names(results), 2, simplify = FALSE),
  function(pair) {
    u <- results[[pair[1]]]
    v <- results[[pair[2]]]
    j <- match(u$gene_id, v$gene_id)
    data.frame(
      cohort1 = pair[1],
      cohort2 = pair[2],
      genes = nrow(u),
      effect_Spearman = stats::cor(u$logFC, v$logFC[j], method = 'spearman'),
      same_direction_fraction = mean(sign(u$logFC) == sign(v$logFC[j])),
      both_FDR05_same_direction = sum(u$FDR < .05 & v$FDR[j] < .05 & u$logFC * v$logFC[j] > 0)
    )
  }
))
fwrite(pair, 'results/tables/three_cohort/harmonized_effect_concordance.tsv', sep = '\t')

# voomの縮小推定標準誤差を使って群間差の異質性を近似する。
independent <- c('GESTALT_group', 'Mayo', 'Wageningen')
beta <- matrix(NA_real_, nrow = length(common), ncol = length(independent),
               dimnames = list(NULL, independent))
se <- beta
for (cohort in independent) {
  gene_order <- match(common, vooms[[cohort]]$gene_id)
  beta[, cohort] <- vooms[[cohort]]$logFC[gene_order]
  se[, cohort] <- vooms[[cohort]]$SE_moderated[gene_order]
}
weights <- 1 / se^2
average <- rowSums(weights * beta) / rowSums(weights)
Q <- rowSums(weights * (beta - average)^2)
hetero <- data.frame(
  gene_id = common,
  symbol = annotation$symbol[match(common, annotation$gene_id)],
  weighted_average_logFC = average,
  Q = Q,
  df = 2,
  PValue = pchisq(Q, df = 2, lower.tail = FALSE),
  I2_percent = 100 * pmax(0, (Q - 2) / pmax(Q, 1e-300))
)
hetero$FDR <- p.adjust(hetero$PValue, 'BH')
for (cohort in independent) {
  hetero[[paste0(cohort, '_logFC')]] <- beta[, cohort]
  hetero[[paste0(cohort, '_SE')]] <- se[, cohort]
}
fwrite(hetero, 'results/tables/three_cohort/voom_effect_heterogeneity.tsv', sep = '\t')
pairdiff <- rbindlist(lapply(
  combn(independent, 2, simplify = FALSE),
  function(p) {
    diff <- beta[, p[1]] - beta[, p[2]]
    sed <- sqrt(se[, p[1]]^2 + se[, p[2]]^2)
    data.frame(
      gene_id = common,
      cohort1 = p[1],
      cohort2 = p[2],
      logFC_difference = diff,
      SE_difference = sed,
      PValue = 2 * pnorm(-abs(diff / sed))
    )
  }
))
pairdiff[, FDR := p.adjust(PValue, 'BH'), by = .(cohort1, cohort2)]
fwrite(pairdiff, 'results/tables/three_cohort/voom_pairwise_effect_differences.tsv', sep = '\t')

hall_long <- rbindlist(lapply(names(halls), function(cohort) {
  h <- as.data.frame(halls[[cohort]])
  cam <- cams[[cohort]]
  j <- match(h$pathway, cam$pathway)
  data.frame(
    cohort = cohort,
    pathway = h$pathway,
    NES = h$NES,
    GSEA_FDR = h$padj,
    camera_direction = cam$Direction[j],
    camera_FDR = cam$FDR[j]
  )
}))
fwrite(hall_long, 'results/tables/three_cohort/harmonized_hallmark_comparison.tsv', sep = '\t')
plot_cohort(
  '02_harmonized_gene_effects',
  function() {
    par(mfrow = c(1, 3))
    for (p in list(
      c('GESTALT_group', 'Mayo'),
      c('GESTALT_group', 'Wageningen'),
      c('Mayo', 'Wageningen')
    )) {
      u <- results[[p[1]]]
      v <- results[[p[2]]]
      j <- match(u$gene_id, v$gene_id)
      plot(
        u$logFC,
        v$logFC[j],
        pch = 16,
        cex = .4,
        col = adjustcolor('grey40', alpha.f = .3),
        xlab = paste(p[1], 'old-young log2 FC'),
        ylab = paste(p[2], 'old-young log2 FC'),
        main = sprintf('rho = %.3f', stats::cor(u$logFC, v$logFC[j], method = 'spearman'))
      )
      abline(h = 0, v = 0, lty = 2)
      ii <- which(u$symbol == 'MYH8')
      points(u$logFC[ii], v$logFC[j[ii]], pch = 19, col = '#B44848')
      text(u$logFC[ii], v$logFC[j[ii]], 'MYH8', pos = 2, cex = .7)
    }
  },
  15,
  5
)

cohort_order <- names(halls)
selected <- c(
  'HALLMARK_OXIDATIVE_PHOSPHORYLATION',
  'HALLMARK_FATTY_ACID_METABOLISM',
  'HALLMARK_TNFA_SIGNALING_VIA_NFKB',
  'HALLMARK_MYOGENESIS',
  'HALLMARK_INTERFERON_ALPHA_RESPONSE',
  'HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION',
  'HALLMARK_MTORC1_SIGNALING'
)
plot_cohort(
  '03_harmonized_pathways',
  function() {
    mat <- sapply(cohort_order, function(n) {
      cohort_pathways <- hall_long[hall_long$cohort == n, ]
      cohort_pathways$NES[match(selected, cohort_pathways$pathway)]
    })
    rownames(mat) <- sub('HALLMARK_', '', selected)
    rownames(mat)[rownames(mat) == 'EPITHELIAL_MESENCHYMAL_TRANSITION'] <- 'EMT'
    labels <- sapply(cohort_order, function(n) {
      cohort_pathways <- hall_long[hall_long$cohort == n, ]
      i <- match(selected, cohort_pathways$pathway)
      paste0(
        sprintf('%.2f', cohort_pathways$NES[i]),
        ifelse(cohort_pathways$GSEA_FDR[i] < .05, ' *', '')
      )
    })
    par(mar = c(8, 16, 4, 3))
    WGCNA::labeledHeatmap(
      Matrix = mat,
      xLabels = cohort_order,
      yLabels = rownames(mat),
      colorLabels = FALSE,
      colors = WGCNA::blueWhiteRed(50),
      textMatrix = labels,
      zlim = c(-3.5, 3.5),
      cex.text = .8,
      setStdMargins = FALSE,
      main = 'Same-universe Hallmark NES (* GSEA BH FDR < 0.05)'
    )
  },
  11,
  7
)

# 統合PCAではコホート差と定量法の影響を分離できない。
matrices <- lapply(independent, function(cohort) {
  cpm(models[[cohort]], log = TRUE, prior.count = 2)
})
names(matrices) <- independent
pooled <- do.call(cbind, matrices)
ids <- order(apply(pooled, 1, mad), decreasing = TRUE)[1:2000]
pc <- prcomp(t(pooled[ids, , drop = FALSE]))
cohort <- rep(independent, vapply(matrices, ncol, integer(1)))
group <- unlist(lapply(independent, function(cohort) as.character(meta[[cohort]]$group)))
qc <- data.frame(
  sample_id = colnames(pooled),
  cohort = cohort,
  group = group,
  PC1 = pc$x[, 1],
  PC2 = pc$x[, 2]
)
fwrite(qc, 'results/tables/three_cohort/pooled_descriptive_PCA.tsv', sep = '\t')
plot_cohort(
  '04_cohort_variation',
  function() {
    par(mfrow = c(1, 2))
    colors <- c(GESTALT_group = '#2878B5', Mayo = '#B44848', Wageningen = '#2E8B57')
    plot(
      pc$x[, 1:2],
      pch = ifelse(group == 'Old', 17, 16),
      col = colors[cohort],
      xlab = 'PC1',
      ylab = 'PC2',
      main = 'A  Descriptive pooled PCA'
    )
    legend('topright', independent, col = colors, pch = 16, bty = 'n', cex = .8)
    sm <- rbindlist(summary)
    barplot(
      sm$median_tagwise_BCV,
      names.arg = sm$cohort,
      col = c('#2878B5', '#73A5CA', '#B44848', '#2E8B57'),
      ylab = 'Median tagwise BCV',
      main = 'B  Model residual variability',
      cex.names = .7
    )
  },
  12,
  6
)
key_symbols <- c('MYH8', 'TFAM', 'PPARGC1A', 'NDUFA6', 'SOD2', 'TNNT3')
# 同名のEnsembl IDが複数あるときは、GESTALTの平均CPMが最大のIDを表示する。
keygenes <- setNames(rep(NA_character_, length(key_symbols)), key_symbols)
gestalt_cpm <- cpm(models$GESTALT_group)
for (symbol in key_symbols) {
  matches <- which(annotation$symbol == symbol & annotation$gene_id %in% common)
  candidates <- annotation$gene_id[matches]
  if (length(candidates)) {
    mean_cpm <- rowMeans(gestalt_cpm[candidates, , drop = FALSE])
    keygenes[[symbol]] <- candidates[which.max(mean_cpm)]
  }
}
keygenes <- keygenes[!is.na(keygenes)]

gene_estimates <- list()
for (symbol in names(keygenes)) {
  gene_id <- keygenes[[symbol]]
  for (cohort in independent) {
    gene_voom <- vooms[[cohort]][match(gene_id, vooms[[cohort]]$gene_id), ]
    gene_estimates[[length(gene_estimates) + 1L]] <- data.frame(
      symbol = symbol, gene_id = gene_id, cohort = cohort,
      effect = gene_voom$logFC, SE = gene_voom$SE_moderated,
      CI_low = gene_voom$CI.L, CI_high = gene_voom$CI.R, FDR = gene_voom$adj.P.Val
    )
  }
}
forest <- rbindlist(gene_estimates)
fwrite(forest, 'results/tables/three_cohort/key_gene_effects.tsv', sep = '\t')
plot_cohort(
  '05_key_gene_effect_sizes',
  function() {
    par(mfrow = c(2, 3))
    for (sym in names(keygenes)) {
      gene_effects <- forest[forest$symbol == sym, ]
      plot(
        gene_effects$effect,
        seq_len(nrow(gene_effects)),
        xlim = range(c(gene_effects$CI_low, gene_effects$CI_high)),
        ylim = c(.5, 3.5),
        pch = 19,
        col = c('#2878B5', '#B44848', '#2E8B57'),
        yaxt = 'n',
        xlab = 'Old-young log2 FC (voom; 95% CI)',
        ylab = '',
        main = sym
      )
      axis(2, at = 1:3, labels = c('GESTALT', 'Mayo', 'WUR'), cex.axis = .8)
      segments(gene_effects$CI_low, 1:3, gene_effects$CI_high, 1:3)
      abline(v = 0, lty = 2)
    }
  },
  12,
  8
)
