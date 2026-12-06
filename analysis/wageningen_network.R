#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(WGCNA)
  library(data.table)
  library(jsonlite)
  library(doParallel)
})
source('analysis/wgcna_helpers.R')

plot_network <- function(name, draw, w = 10, h = 6) {
  plot_cohort(paste0('GSE159217_', name), draw, w, h)
}
discovery <- readRDS('data/derived/wgcna/discovery.rds')
wageningen <- readRDS('data/derived/three_cohort/GSE159217.rds')
set.seed(159218)
disableWGCNAThreads()
registerDoParallel(cores = 4)

common <- intersect(colnames(discovery$x), rownames(wageningen$logcpm))
x <- t(wageningen$logcpm[common, , drop = FALSE])
stopifnot(goodSamplesGenes(x, verbose = 1)$allOK)
cov <- data.frame(
  module = discovery$modules,
  discovery_genes = sapply(discovery$pcs, function(p) length(p$genes)),
  common_genes = sapply(discovery$pcs, function(p) sum(p$genes %in% common))
)
cov$fraction <- cov$common_genes / cov$discovery_genes
cov$projected <- cov$common_genes >= 20 & cov$fraction >= .5
fwrite(cov, 'results/tables/three_cohort/GSE159217_module_coverage.tsv', sep = '\t')
mods <- cov$module[cov$projected]
ME <- project_modules(mods, discovery$pcs, common, x)
rownames(ME) <- wageningen$meta$sample_id
ass <- module_association(ME, wageningen$meta, ~group, 'groupOld')
fwrite(ass, 'results/tables/three_cohort/GSE159217_module_age.tsv', sep = '\t')
fwrite(
  data.frame(sample_id = rownames(ME), ME),
  'results/tables/three_cohort/GSE159217_projected_ME.tsv',
  sep = '\t'
)
km <- bicor(x, ME, maxPOutliers = .05, pearsonFallback = 'individual')
out <- data.frame(
  gene_id = common,
  module = unname(discovery$colors[common]),
  external_kME = NA_real_
)
for (m in mods) {
  ii <- which(out$module == m)
  out$external_kME[ii] <- km[ii, match(m, mods)]
}
out$primary_kME <- discovery$genes$kME[match(common, discovery$genes$gene_id)]
out$symbol <- discovery$genes$symbol[match(common, discovery$genes$gene_id)]
fwrite(out, 'results/tables/three_cohort/GSE159217_kME.tsv', sep = '\t')
ks <- rbindlist(lapply(mods, function(m) {
  module_kme <- out[out$module == m, ]
  data.frame(
    module = m,
    n = nrow(module_kme),
    Spearman_rho = stats::cor(
      module_kme$primary_kME,
      module_kme$external_kME,
      method = 'spearman'
    )
  )
}))
fwrite(ks, 'results/tables/three_cohort/GSE159217_kME_concordance.tsv', sep = '\t')
saveRDS(
  list(ME = ME, meta = wageningen$meta, coverage = cov, external_x = x, association = ass),
  'data/derived/three_cohort/GSE159217_projection.rds'
)
cat('GSE159217 MODULE PROJECTION COMPLETE; preservation 200 permutations, 4 workers\n')
mp <- modulePreservation(
  list(
    GESTALT = list(data = as.data.frame(discovery$x[, common, drop = FALSE])),
    Wageningen = list(data = as.data.frame(x))
  ),
  list(GESTALT = unname(discovery$colors[common])),
  referenceNetworks = 1,
  testNetworks = 2,
  networkType = 'signed',
  corFnc = 'bicor',
  corOptions = "use = 'p', maxPOutliers = 0.05, pearsonFallback = 'individual'",
  nPermutations = 200,
  randomSeed = 159218,
  maxModuleSize = 1000,
  maxGoldModuleSize = 1000,
  greyName = 'grey',
  goldName = 'random_reference',
  quickCor = 0,
  savePermutedStatistics = FALSE,
  parallelCalculation = TRUE,
  verbose = 3
)
preservation_z <- mp$preservation$Z[[1]][[2]]
preservation_observed <- mp$preservation$observed[[1]][[2]]
preservation_z$module <- rownames(preservation_z)
preservation_observed$module <- rownames(preservation_observed)
fwrite(preservation_z, 'results/tables/three_cohort/GSE159217_preservation_Z.tsv', sep = '\t')
fwrite(
  preservation_observed,
  'results/tables/three_cohort/GSE159217_preservation_observed.tsv',
  sep = '\t'
)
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
pres <- merge(pres[pres$module %in% discovery$modules, ], cov, by = 'module')
pres$heuristic_evidence <- ifelse(
  pres$Zsummary.pres > 10,
  'strong',
  ifelse(pres$Zsummary.pres >= 2, 'moderate', 'no_evidence')
)
fwrite(pres, 'results/tables/three_cohort/GSE159217_preservation_summary.tsv', sep = '\t')
plot_module_preservation(pres)
write_json(
  list(
    common_genes = length(common),
    projected_modules = length(mods),
    age_FDR05 = sum(ass$FDR < .05),
    strong_preservation = sum(pres$Zsummary.pres > 10),
    moderate_preservation = sum(pres$Zsummary.pres >= 2 & pres$Zsummary.pres <= 10),
    permutations = 200,
    parallel_workers = 4,
    parallelCalculation = TRUE,
    randomSeed = 159218
  ),
  'results/tables/three_cohort/GSE159217_network_summary.json',
  auto_unbox = TRUE,
  pretty = TRUE
)
stopImplicitCluster()
