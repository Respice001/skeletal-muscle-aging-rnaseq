#!/usr/bin/env Rscript
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(WGCNA)
  library(edgeR)
  library(data.table)
  library(jsonlite)
})
source('analysis/wgcna_helpers.R')
for (path in c('data/derived/wgcna', 'results/tables/wgcna', 'results/figures/wgcna')) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
}
cfg <- fromJSON('config/wgcna.json')
set.seed(cfg$seed)
allowWGCNAThreads(nThreads = 4)
primary <- readRDS('data/derived/primary_analysis.rds')
stopifnot(identical(colnames(primary$logcpm), primary$meta$sample_id))
ann <- primary$anno[match(rownames(primary$logcpm), primary$anno$gene_id), ]
counts_cpm <- edgeR::cpm(primary$y)
mad_value <- apply(primary$logcpm, 1, mad)

# 年齢情報を使わず発現量とMADで遺伝子を選ぶ。
eligible <- ann$biotype == 'protein_coding' &
  rowSums(counts_cpm >= cfg$gene_selection$CPM) >= cfg$gene_selection$minimum_samples &
  mad_value > 0
ranked <- which(eligible)[order(-mad_value[eligible], rownames(primary$logcpm)[eligible] )]
selected <- head(ranked, cfg$gene_selection$maximum_genes)
selection <- data.frame(
  gene_id = rownames(primary$logcpm),
  symbol = ann$symbol,
  biotype = ann$biotype,
  samples_CPM1 = rowSums(counts_cpm >= 1),
  MAD = mad_value,
  eligible = eligible,
  selected = seq_along(eligible) %in% selected
)
selection$reason <- ifelse(
  selection$selected,
  'network_input',
  ifelse(
    ann$biotype != 'protein_coding',
    'not_protein_coding',
    ifelse(
      selection$samples_CPM1 < 27,
      'insufficient_expression',
      ifelse(mad_value <= 0, 'zero_MAD', 'outside_top_MAD')
    )
  )
)
fwrite(selection, 'results/tables/wgcna/gene_selection.tsv', sep = '\t')
x <- t(primary$logcpm[selected, , drop = FALSE])
stopifnot(all(is.finite(x)))
good <- goodSamplesGenes(x, verbose = 2)
stopifnot(good$allOK)
cat('Network input:', nrow(x), 'samples;', ncol(x), 'genes\n')

# トポロジーと平均連結度からソフト閾値を選ぶ。
sft <- pickSoftThreshold(
  x,
  powerVector = cfg$powers,
  networkType = 'signed',
  corFnc = 'bicor',
  corOptions = list(use = 'p', maxPOutliers = .05, pearsonFallback = 'individual'),
  blockSize = 1000,
  verbose = 3
)
fi <- sft$fitIndices
fi$signed_R2 <- -sign(fi$slope) * fi$SFT.R.sq
valid <- fi$slope < 0 & fi$mean.k. >= cfg$minimum_mean_connectivity
acceptable <- valid & fi$signed_R2 >= cfg$scale_free_R2_target
if (any(acceptable)) {
  power <- fi$Power[which(acceptable)[1]]
  choice <- 'first_power_meeting_R2_slope_and_connectivity'
} else {
  if (!any(valid)) {
    stop('No power has negative slope and adequate connectivity; review diagnostics.')
  }
  vi <- which(valid)
  power <- fi$Power[vi[which.max(fi$signed_R2[vi])]]
  choice <- 'R2_target_not_met_best_R2_with_negative_slope_and_mean_connectivity_ge5'
}
fwrite(fi, 'results/tables/wgcna/soft_threshold.tsv', sep = '\t')
plot_network('12_soft_threshold', function() {
  par(mfrow = c(1, 2))
  plot(
    fi$Power,
    fi$signed_R2,
    type = 'b',
    pch = 19,
    xlab = 'Soft-threshold power',
    ylab = 'Signed scale-free topology R-squared',
    main = 'A  Topology diagnostic'
  )
  abline(h = .8, lty = 2, col = 'grey50')
  abline(v = power, col = '#B44848', lty = 2)
  plot(
    fi$Power,
    fi$mean.k.,
    type = 'b',
    pch = 19,
    xlab = 'Soft-threshold power',
    ylab = 'Mean connectivity',
    main = 'B  Connectivity retained'
  )
  abline(h = 5, lty = 2, col = 'grey50')
  abline(v = power, col = '#B44848', lty = 2)
})
cat('Selected power:', power, ';', choice, '\n')

# モジュールの推定にはGESTALTのみを用いる。
net <- blockwiseModules(
  x,
  maxBlockSize = cfg$maxBlockSize,
  power = power,
  networkType = 'signed',
  corType = 'bicor',
  maxPOutliers = .05,
  pearsonFallback = 'individual',
  TOMType = 'signed',
  deepSplit = cfg$deepSplit,
  minModuleSize = cfg$minModuleSize,
  mergeCutHeight = cfg$mergeCutHeight,
  numericLabels = FALSE,
  pamRespectsDendro = TRUE,
  reassignThreshold = 0,
  randomSeed = cfg$seed,
  saveTOMs = FALSE,
  nThreads = 4,
  verbose = 3
)
colors <- setNames(net$colors, colnames(x))
modules <- sort(setdiff(unique(colors), 'grey'))
stopifnot(length(modules) > 0)

# 符号を揃えたPC1負荷量を固定し、スコアの標準偏差を1にする。
pcs <- list()
for (module in modules) {
  genes <- names(colors)[colors == module]
  scaled_expr <- scale(x[, genes, drop = FALSE])
  pc <- prcomp(scaled_expr, center = FALSE, scale. = FALSE)
  orient <- ifelse(stats::cor(pc$x[, 1], rowMeans(scaled_expr)) < 0, -1, 1)
  pcs[[module]] <- list(
    genes = genes,
    loading = setNames(orient * pc$rotation[, 1], genes),
    score = as.numeric(scale(orient * pc$x[, 1])),
    variance_explained = pc$sdev[1]^2 / sum(pc$sdev^2),
    orientation = orient
  )
}
ME <- sapply(pcs, `[[`, 'score')
rownames(ME) <- rownames(x)
module_summary <- data.frame(
  module = modules,
  size = sapply(pcs, function(module_pc) length(module_pc$genes)),
  PC1_variance_explained = sapply(pcs, `[[`, 'variance_explained')
)
fwrite(module_summary, 'results/tables/wgcna/module_summary.tsv', sep = '\t')
fwrite(
  data.frame(sample_id = rownames(ME), ME),
  'results/tables/wgcna/eigengenes.tsv',
  sep = '\t'
)
meta <- primary$meta
meta$sex <- factor(meta$sex, levels = c('Female', 'Male'))
assoc <- module_association(ME, meta, ~ sex + age10, 'age10')
assoc$unadjusted_age_cor <- sapply(modules, function(m) {
  stats::cor(ME[, m], meta$age)
})
assoc$sex_Male_cor <- sapply(modules, function(m) {
  stats::cor(ME[, m], as.numeric(meta$sex == 'Male'))
})
q <- fread('results/tables/primary_qc.tsv')
q <- q[match(meta$sample_id, q$sample_id)]
assoc$TMM_cor <- sapply(modules, function(m) stats::cor(ME[, m], log2(q$TMM)))
assoc$prefix_cor <- sapply(modules, function(m) {
  stats::cor(ME[, m], as.numeric(meta$sample_prefix == 'S2'))
})
assoc <- merge(module_summary, assoc, by = 'module', sort = FALSE)
assoc <- assoc[order(assoc$FDR), ]
fwrite(assoc, 'results/tables/wgcna/module_age.tsv', sep = '\t')

# 感度分析の各モデルを独立のBH補正単位とする。
meta$Immune <- primary$scores[, 'Immune']
meta$Stromal <- primary$scores[, 'Stromal']
meta$Type_I <- primary$scores[, 'Type_I']
sens_prefix <- module_association(ME, meta, ~ sex + sample_prefix + age10, 'age10')
sens_composition <- module_association(
  ME,
  meta,
  ~ sex + Immune + Stromal + Type_I + age10,
  'age10'
)
flags <- fread('results/tables/qc_flags.tsv')
ok <- !flags$QC_flag[match(meta$sample_id, flags$sample_id)]
sens_qc <- module_association(ME[ok, , drop = FALSE], meta[ok, ], ~ sex + age10, 'age10')
fwrite(sens_prefix, 'results/tables/wgcna/sensitivity_prefix.tsv', sep = '\t')
fwrite(sens_composition, 'results/tables/wgcna/sensitivity_composition.tsv', sep = '\t')
fwrite(sens_qc, 'results/tables/wgcna/sensitivity_QC.tsv', sep = '\t')

kme <- bicor(x, ME, maxPOutliers = .05, pearsonFallback = 'individual', use = 'p')
colnames(kme) <- modules
rownames(kme) <- colnames(x)
fwrite(
  data.frame(gene_id = rownames(kme), kme),
  'results/tables/wgcna/kME_all_modules.tsv',
  sep = '\t'
)
sex_design <- model.matrix(~sex, meta)
gene_res <- qr.resid(qr(sex_design), x)
age_res <- qr.resid(qr(sex_design), meta$age10)
gs <- as.numeric(stats::cor(gene_res, age_res))
genes <- data.frame(
  gene_id = colnames(x),
  module = unname(colors),
  kME = NA_real_,
  GS_partial_age = gs
)
for (m in modules) {
  ii <- which(genes$module == m)
  genes$kME[ii] <- kme[ii, m]
}
genes$hub_rank <- NA_integer_
for (m in modules) {
  ii <- which(genes$module == m)
  genes$hub_rank[ii] <- rank(-genes$kME[ii], ties.method = 'first')
}
ji <- match(genes$gene_id, primary$de$gene_id)
genes$symbol <- primary$de$symbol[ji]
genes$DEG_logFC_per_decade <- primary$de$logFC[ji]
genes$DEG_FDR <- primary$de$FDR[ji]
fwrite(genes, 'results/tables/wgcna/gene_membership.tsv', sep = '\t')
hubs <- genes[!is.na(genes$hub_rank) & genes$hub_rank <= 10, ]
hubs <- hubs[order(hubs$module, hubs$hub_rank), ]
fwrite(hubs, 'results/tables/wgcna/top10_hubs.tsv', sep = '\t')

# モジュールに割当可能な遺伝子を濃縮検定の背景とする。
syms <- setNames(genes$symbol, genes$gene_id)
universe <- unique(syms[nzchar(syms)])
ora <- rbindlist(lapply(modules, function(m) {
  inside <- unique(syms[names(colors)[colors == m]])
  rbindlist(lapply(names(primary$pathways), function(p) {
    ps <- intersect(primary$pathways[[p]], universe)
    aa <- length(intersect(inside, ps))
    bb <- length(setdiff(inside, ps))
    cc <- length(setdiff(ps, inside))
    dd <- length(universe) - aa - bb - cc
    ft <- fisher.test(matrix(c(aa, bb, cc, dd), nrow = 2, byrow = TRUE), alternative = 'greater')
    data.frame(
      module = m,
      pathway = p,
      overlap = aa,
      module_symbols = length(inside),
      pathway_background = length(ps),
      universe = length(universe),
      odds_ratio = unname(ft$estimate),
      PValue = ft$p.value,
      overlap_symbols = paste(sort(intersect(inside, ps)), collapse = ';')
    )
  }))
}))
ora$FDR <- p.adjust(ora$PValue, 'BH')
ora <- ora[order(ora$FDR), ]
fwrite(ora, 'results/tables/wgcna/module_hallmark_ORA.tsv', sep = '\t')
plot_network(
  '13_dendrogram_modules',
  function() {
    plotDendroAndColors(
      net$dendrograms[[1]],
      colors[net$blockGenes[[1]]],
      'Module',
      dendroLabels = FALSE,
      hang = .03,
      addGuide = TRUE,
      guideHang = .05,
      main = 'Gene clustering and signed coexpression modules'
    )
  },
  12,
  7
)
plot_network(
  '14_module_trait_association',
  function() {
    ord <- assoc$module
    mat <- cbind(
      age = assoc$partial_cor,
      sex = assoc$sex_Male_cor,
      TMM = assoc$TMM_cor,
      prefix = assoc$prefix_cor
    )
    rownames(mat) <- ord
    labels <- matrix(sprintf('%.2f', mat), nrow = nrow(mat))
    labels[, 1] <- paste0(labels[, 1], ifelse(assoc$FDR < .05, ' *', ''))
    labeledHeatmap(
      Matrix = mat,
      xLabels = c('Age | sex', 'Sex (male)', 'log2 TMM', 'Prefix S2'),
      yLabels = ord,
      ySymbols = ord,
      colorLabels = FALSE,
      colors = blueWhiteRed(50),
      textMatrix = labels,
      setStdMargins = FALSE,
      zlim = c(-1, 1),
      cex.text = .7,
      main = 'Module associations (* age BH FDR < 0.05)'
    )
  },
  9,
  max(7, .33 * length(modules) + 2)
)
show <- head(assoc$module, 4)
plot_network(
  '15_module_age_relationships',
  function() {
    par(mfrow = c(2, 2))
    for (m in show) {
      plot(
        meta$age,
        ME[, m],
        pch = ifelse(meta$sex == 'Male', 16, 17),
        col = m,
        xlab = 'Age (years)',
        ylab = 'Module eigengene (SD units)',
        main = sprintf(
          '%s (%d genes), FDR %.3g',
          m,
          sum(colors == m),
          assoc$FDR[match(m, assoc$module)]
        )
      )
      for (se in levels(meta$sex)) {
        ii <- meta$sex == se
        abline(
          lm(ME[ii, m] ~ meta$age[ii]),
          col = ifelse(se == 'Male', '#225588', '#AA4477'),
          lwd = 2
        )
      }
      legend(
        'topright',
        c('Male', 'Female'),
        pch = c(16, 17),
        col = c('#225588', '#AA4477'),
        bty = 'n',
        cex = .7
      )
    }
  },
  11,
  8
)
plot_network(
  '16_kME_gene_age',
  function() {
    par(mfrow = c(2, 2))
    for (m in show) {
      module_genes <- genes[genes$module == m, ]
      plot(
        module_genes$kME,
        module_genes$GS_partial_age,
        pch = 16,
        cex = .6,
        col = m,
        xlab = 'Assigned-module kME (bicor)',
        ylab = 'Gene-age partial Pearson r | sex',
        main = paste(m, 'module')
      )
      hh <- which(module_genes$hub_rank <= 3)
      text(
        module_genes$kME[hh],
        module_genes$GS_partial_age[hh],
        module_genes$symbol[hh],
        cex = .65,
        pos = 2
      )
    }
  },
  11,
  8
)
plot_network(
  '17_module_function',
  function() {
    oo <- head(ora, 20)
    lab <- paste(oo$module, sub('HALLMARK_', '', oo$pathway), sep = ': ')
    oo <- oo[nrow(oo):1, ]
    lab <- rev(lab)
    par(mar = c(4, 24, 3, 1))
    barplot(
      -log10(pmax(oo$FDR, 1e-100)),
      names.arg = lab,
      horiz = TRUE,
      las = 1,
      col = oo$module,
      cex.names = .6,
      xlab = '-log10(BH FDR across module x pathway tests)',
      main = 'Functional annotation of modules'
    )
    abline(v = -log10(.05), lty = 2)
  },
  12,
  8
)
plot_network(
  '18_hub_coexpression',
  function() {
    par(mfrow = c(1, 2), mar = c(2, 2, 3, 2))
    for (m in head(show, 2)) {
      hub_genes <- genes[genes$module == m, ]
      hub_genes <- hub_genes[order(hub_genes$hub_rank), ]
      hub_genes <- head(hub_genes, 20)
      co <- bicor(x[, hub_genes$gene_id], maxPOutliers = .05, pearsonFallback = 'individual')
      adj <- ((1 + co) / 2)^power
      diag(adj) <- 0
      ed <- which(upper.tri(adj), arr.ind = TRUE)
      ed <- ed[order(adj[ed], decreasing = TRUE)[1:min(40, nrow(ed))], , drop = FALSE]
      angle <- seq(0, 2 * pi, length.out = nrow(hub_genes) + 1)[-1]
      xy <- cbind(cos(angle), sin(angle))
      plot(
        xy,
        type = 'n',
        axes = FALSE,
        xlab = '',
        ylab = '',
        xlim = c(-1.5, 1.5),
        ylim = c(-1.3, 1.3),
        asp = 1,
        main = paste(m, ': top 20 kME genes')
      )
      for (j in seq_len(nrow(ed))) {
        ii <- ed[j, ]
        segments(
          xy[ii[1], 1],
          xy[ii[1], 2],
          xy[ii[2], 1],
          xy[ii[2], 2],
          col = adjustcolor(m, alpha.f = .3),
          lwd = .5 + 3 * adj[ii[1], ii[2]]
        )
      }
      points(xy, pch = 21, bg = m, cex = 1 + hub_genes$kME)
      text(xy * 1.22, labels = hub_genes$symbol, cex = .6)
    }
  },
  12,
  6
)
summary <- list(
  samples = nrow(x),
  eligible_genes = sum(eligible),
  network_genes = ncol(x),
  modules = length(modules),
  grey_genes = sum(colors == 'grey'),
  power = power,
  power_rule = choice,
  scale_free_R2 = fi$signed_R2[fi$Power == power],
  mean_connectivity = fi$mean.k.[fi$Power == power],
  age_FDR05 = sum(assoc$FDR < .05),
  age_HC3_FDR05 = sum(assoc$FDR_HC3 < .05),
  ORA_FDR05 = sum(ora$FDR < .05),
  WGCNA_version = as.character(packageVersion('WGCNA'))
)
write_json(summary, 'results/tables/wgcna/summary.json', pretty = TRUE, auto_unbox = TRUE)
saveRDS(
  list(
    x = x,
    colors = colors,
    modules = modules,
    pcs = pcs,
    ME = ME,
    genes = genes,
    assoc = assoc,
    power = power,
    net = net,
    cfg = cfg,
    meta = meta
  ),
  'data/derived/wgcna/discovery.rds'
)
export_pc_loadings(list(modules = modules, pcs = pcs, x = x))
