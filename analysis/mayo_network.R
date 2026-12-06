#!/usr/bin/env Rscript
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(WGCNA)
  library(data.table)
  library(jsonlite)
})
source('analysis/wgcna_helpers.R')
discovery <- readRDS('data/derived/wgcna/discovery.rds')
mayo <- readRDS('data/derived/external_analysis.rds')
set.seed(discovery$cfg$seed + 1)
allowWGCNAThreads(nThreads = 4)
stopifnot(identical(colnames(mayo$logcpm), mayo$meta$sample_id))

common <- intersect(colnames(discovery$x), rownames(mayo$logcpm))
external_x <- t(mayo$logcpm[common, , drop = FALSE])
good <- goodSamplesGenes(external_x, verbose = 1)
stopifnot(good$allOK)
coverage <- data.frame(
  module = discovery$modules,
  discovery_genes = sapply(discovery$pcs, function(module_pc) {
    length(module_pc$genes)
  }),
  common_genes = sapply(discovery$pcs, function(module_pc) {
    sum(module_pc$genes %in% common)
  })
)
coverage$fraction <- coverage$common_genes / coverage$discovery_genes
coverage$projected <- coverage$common_genes >= discovery$cfg$external_projection$minimum_genes &
  coverage$fraction >= discovery$cfg$external_projection$minimum_fraction
fwrite(coverage, 'results/tables/wgcna/external_coverage.tsv', sep = '\t')
mods <- coverage$module[coverage$projected]
stopifnot(length(mods) > 0)

# 発見コホートの負荷量を固定して外部コホートに投影する。
ME <- project_modules(mods, discovery$pcs, common, external_x)
rownames(ME) <- mayo$meta$sample_id
fwrite(
  data.frame(sample_id = mayo$meta$sample_id, ME),
  'results/tables/wgcna/external_projected_eigengenes.tsv',
  sep = '\t'
)
meta <- mayo$meta
meta$group <- factor(meta$group, levels = c('Young', 'Old'))
meta$file <- factor(meta$file)
ass <- module_association(ME, meta, ~group, 'groupOld')
sen <- module_association(ME, meta, ~ file + group, 'groupOld')
fwrite(ass, 'results/tables/wgcna/external_module_age.tsv', sep = '\t')
fwrite(sen, 'results/tables/wgcna/external_sensitivity_file.tsv', sep = '\t')
comparison <- merge(
  discovery$assoc[, c('module', 'size', 'effect', 'PValue', 'FDR')],
  ass[, c('module', 'effect', 'PValue', 'FDR')],
  by = 'module',
  all.x = TRUE,
  suffixes = c('_primary', '_external')
)
comparison$same_direction <- sign(comparison$effect_primary) == sign(comparison$effect_external)
comparison$replicated <- !is.na(comparison$FDR_external) & comparison$FDR_primary < .05 &
  comparison$FDR_external < .05 &
  comparison$same_direction
comparison <- merge(comparison, coverage, by = 'module', sort = FALSE)
fwrite(comparison, 'results/tables/wgcna/module_age_replication.tsv', sep = '\t')
km <- bicor(external_x, ME, maxPOutliers = .05, pearsonFallback = 'individual', use = 'p')
kmout <- data.frame(
  gene_id = common,
  module = unname(discovery$colors[common]),
  external_kME = NA_real_
)
for (m in mods) {
  ii <- which(kmout$module == m)
  kmout$external_kME[ii] <- km[ii, match(m, mods)]
}
kmout$primary_kME <- discovery$genes$kME[match(kmout$gene_id, discovery$genes$gene_id )]
kmout$symbol <- discovery$genes$symbol[match(kmout$gene_id, discovery$genes$gene_id )]
fwrite(kmout, 'results/tables/wgcna/external_gene_membership.tsv', sep = '\t')
ks <- rbindlist(lapply(mods, function(m) {
  module_kme <- kmout[kmout$module == m, ]
  data.frame(
    module = m,
    genes = nrow(module_kme),
    kME_spearman = stats::cor(
      module_kme$primary_kME,
      module_kme$external_kME,
      method = 'spearman'
    )
  )
}))
fwrite(ks, 'results/tables/wgcna/kME_cross_cohort.tsv', sep = '\t')
plot_network(
  '19_external_module_association',
  function() {
    oo <- comparison[comparison$projected, ]
    plot(
      oo$effect_primary,
      oo$effect_external,
      pch = 21,
      bg = oo$module,
      cex = 1.3,
      xlab = 'Discovery ME SD / decade (sex adjusted)',
      ylab = 'External projected ME SD: old minus young',
      main = 'Frozen modules: age associations in two cohorts'
    )
    abline(h = 0, v = 0, lty = 2, col = 'grey50')
    text(oo$effect_primary, oo$effect_external, oo$module, pos = 3, cex = .65)
  },
  10,
  7
)
saveRDS(
  list(
    ME = ME,
    meta = meta,
    common = common,
    coverage = coverage,
    comparison = comparison,
    external_x = external_x
  ),
  'data/derived/wgcna/external_projection.rds'
)
cat('EXTERNAL PROJECTION COMPLETE; starting preservation with 200 permutations\n')
mp <- modulePreservation(
  list(
    GESTALT = list(data = as.data.frame(discovery$x[, common, drop = FALSE])),
    Mayo = list(data = as.data.frame(external_x))
  ),
  list(GESTALT = unname(discovery$colors[common])),
  referenceNetworks = 1,
  testNetworks = 2,
  networkType = 'signed',
  corFnc = 'bicor',
  corOptions = "use = 'p', maxPOutliers = 0.05, pearsonFallback = 'individual'",
  nPermutations = discovery$cfg$preservation$nPermutations,
  randomSeed = discovery$cfg$seed + 1,
  maxModuleSize = discovery$cfg$preservation$maxModuleSize,
  maxGoldModuleSize = 1000,
  greyName = 'grey',
  goldName = 'random_reference',
  quickCor = 0,
  savePermutedStatistics = FALSE,
  parallelCalculation = FALSE,
  verbose = 3
)
preservation_z <- mp$preservation$Z[[1]][[2]]
preservation_observed <- mp$preservation$observed[[1]][[2]]
preservation_z$module <- rownames(preservation_z)
preservation_observed$module <- rownames(preservation_observed)
fwrite(preservation_z, 'results/tables/wgcna/preservation_Z.tsv', sep = '\t')
fwrite(preservation_observed, 'results/tables/wgcna/preservation_observed.tsv', sep = '\t')
pres <- merge(
  preservation_z[, c(
    'module',
    'moduleSize',
    'Zsummary.pres',
    'Zdensity.pres',
    'Zconnectivity.pres'
  )],
  preservation_observed[, c('module', 'medianRank.pres')],
  by = 'module'
)
pres <- pres[pres$module %in% discovery$modules, ]
pres <- merge(pres, coverage, by = 'module', sort = FALSE)
pres$heuristic_evidence <- ifelse(
  pres$Zsummary.pres > 10,
  'strong',
  ifelse(pres$Zsummary.pres >= 2, 'moderate', 'no_evidence')
)
fwrite(pres, 'results/tables/wgcna/preservation_summary.tsv', sep = '\t')
plot_module_preservation(pres)
summary <- list(
  common_genes = length(common),
  projected_modules = length(mods),
  external_age_FDR05 = sum(ass$FDR < .05),
  replicated_age_modules = sum(comparison$replicated),
  strong_preservation = sum(pres$Zsummary.pres > 10),
  moderate_preservation = sum(pres$Zsummary.pres >= 2 & pres$Zsummary.pres <= 10),
  permutations = discovery$cfg$preservation$nPermutations,
  cap_per_module = discovery$cfg$preservation$maxModuleSize
)
write_json(
  summary,
  'results/tables/wgcna/external_summary.json',
  auto_unbox = TRUE,
  pretty = TRUE
)
