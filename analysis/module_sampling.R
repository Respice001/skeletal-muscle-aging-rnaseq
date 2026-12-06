#!/usr/bin/env Rscript
# 固定済みモジュールに対する標本サイズ感度を調べる。
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(data.table)
})
source('analysis/wgcna_helpers.R')

discovery <- readRDS('data/derived/wgcna/discovery.rds')
mayo <- readRDS('data/derived/wgcna/external_projection.rds')
wageningen <- readRDS('data/derived/three_cohort/GSE159217_projection.rds')
set.seed(159220)
B <- 500
idx <- (discovery$meta$age < 40 | discovery$meta$age >= 65) & discovery$meta$sex == 'Male'
gestalt_meta <- discovery$meta[idx, ]
gestalt_meta$group <- factor(
  ifelse(gestalt_meta$age >= 65, 'Old', 'Young'),
  levels = c('Young', 'Old')
)
mods <- Reduce(
  intersect,
  list(colnames(discovery$ME), colnames(mayo$ME), colnames(wageningen$ME))
)
allmeta <- list(GESTALT_male = gestalt_meta, Mayo = mayo$meta, Wageningen = wageningen$meta)
mat <- list(
  GESTALT_male = discovery$ME[idx, mods, drop = FALSE],
  Mayo = mayo$ME[, mods, drop = FALSE],
  Wageningen = wageningen$ME[, mods, drop = FALSE]
)
cohort_effects <- list()
for (cohort in names(mat)) {
  association <- module_association(mat[[cohort]], allmeta[[cohort]], ~group, 'groupOld')
  association$cohort <- cohort
  cohort_effects[[cohort]] <- association
}
full <- rbindlist(cohort_effects)
fwrite(full, 'results/tables/three_cohort/module_group_harmonized.tsv', sep = '\t')
ny <- sum(gestalt_meta$group == 'Young')
no <- sum(gestalt_meta$group == 'Old')
stopifnot(ny == 11, no == 13)

# 発見コホート男性の群別人数に合わせ、各外部コホートから500回部分抽出する。
subsets <- list()
for (cohort in c('Mayo', 'Wageningen')) {
  sample_metadata <- allmeta[[cohort]]
  young_rows <- which(sample_metadata$group == 'Young')
  old_rows <- which(sample_metadata$group == 'Old')
  iterations <- vector('list', B)
  for (iteration in seq_len(B)) {
    selected <- c(sample(young_rows, ny), sample(old_rows, no))
    scores <- mat[[cohort]][selected, , drop = FALSE]
    association <- module_association(scores, sample_metadata[selected, ], ~group, 'groupOld')
    association$iteration <- iteration
    association$cohort <- cohort
    iterations[[iteration]] <- association
  }
  subsets[[cohort]] <- rbindlist(iterations)
}
samples <- rbindlist(subsets)
fwrite(samples, 'results/tables/three_cohort/module_downsampling_iterations.tsv', sep = '\t')
subset_summary_by_module <- samples[,
  .(
    median_effect = median(effect),
    effect_q025 = as.numeric(quantile(effect, .025)),
    effect_q975 = as.numeric(quantile(effect, .975)),
    FDR05_fraction = mean(FDR < .05),
    median_SE = median(SE),
    iterations = .N
  ),
  by = .(cohort, module)
]
fwrite(
  subset_summary_by_module,
  'results/tables/three_cohort/module_downsampling_summary.tsv',
  sep = '\t'
)
plot_cohort(
  '06_module_sample_size_sensitivity',
  function() {
    par(mfrow = c(1, 2))
    for (n in c('Mayo', 'Wageningen')) {
      subset_summary <- subset_summary_by_module[subset_summary_by_module$cohort == n, ]
      full_cohort <- full[full$cohort == n, ]
      j <- match(subset_summary$module, full_cohort$module)
      vals <- rbind(full = full_cohort$FDR[j] < .05, downsampled = subset_summary$FDR05_fraction)
      barplot(
        vals,
        beside = TRUE,
        names.arg = subset_summary$module,
        col = c('#333333', '#9BAFBF'),
        ylim = c(0, 1.08),
        ylab = 'BH-significant indicator / sampling fraction',
        main = paste(n, ': n=24 stress test'),
        cex.names = .65
      )
      legend(
        'topright',
        c('Full cohort', '500 samples of 11 young + 13 old'),
        fill = c('#333333', '#9BAFBF'),
        bty = 'n',
        cex = .6
      )
    }
  },
  12,
  6
)

# 全標本での有意判定は記述的な比較に用いる。
plot_cohort(
  '07_module_age_three_cohorts',
  function() {
    par(mfrow = c(2, 4), mar = c(5, 4, 3, 1))
    for (mod in mods) {
      module_effects <- full[full$module == mod, ]
      plot(
        module_effects$effect,
        1:3,
        pch = 19,
        col = c('#2878B5', '#B44848', '#2E8B57'),
        xlim = range(c(module_effects$CI_low, module_effects$CI_high)),
        ylim = c(.5, 3.5),
        yaxt = 'n',
        xlab = 'Old-young module score SD difference',
        ylab = '',
        main = mod
      )
      axis(2, at = 1:3, labels = c('G male', 'Mayo', 'WUR'), cex.axis = .65)
      segments(module_effects$CI_low, 1:3, module_effects$CI_high, 1:3)
      abline(v = 0, lty = 2)
      text(module_effects$effect, 1:3, ifelse(module_effects$FDR < .05, '*', ''), pos = 3)
    }
  },
  13,
  8
)

# 発見コホートのハブ順位を固定し、Wageningenの若年・高齢群の共発現密度を比べる。
set.seed(159221)
lab <- wageningen$meta$group == 'Old'
Bden <- 1000
perms <- replicate(Bden, sample(lab))
x <- wageningen$external_x
records <- list()
density_coverage <- list()
for (mod in discovery$modules) {
  module_genes <- discovery$genes[discovery$genes$module == mod, ]
  ids <- head(module_genes$gene_id[order(module_genes$hub_rank)], 30)
  ids <- intersect(ids, colnames(x))
  density_coverage[[mod]] <- data.frame(
    module = mod,
    planned_hubs = 30,
    available = length(ids),
    tested = length(ids) >= 10,
    reason = ifelse(length(ids) >= 10, 'tested', 'fewer_than_10_fixed_hub_genes')
  )
  if (length(ids) < 10) {
    next
  }
  xx <- x[, ids, drop = FALSE]
  for (v in c(FALSE, TRUE)) {
    ii <- lab == v
    xx[ii, ] <- scale(xx[ii, , drop = FALSE], center = TRUE, scale = FALSE)
  }
  density <- function(ii) {
    cr <- stats::cor(xx[ii, , drop = FALSE])
    r <- cr[upper.tri(cr)]
    mean(atanh(pmax(-.999999, pmin(.999999, r))))
  }
  young <- density(!lab)
  old <- density(lab)
  obs <- old - young
  null <- apply(perms, 2, function(l) density(l) - density(!l))
  stopifnot(all(is.finite(null)))
  p <- min(1, 2 * min((1 + sum(null <= obs)) / (Bden + 1), (1 + sum(null >= obs)) / (Bden + 1)))
  records[[mod]] <- data.frame(
    module = mod,
    genes = length(ids),
    Young = sum(!lab),
    Old = sum(lab),
    young_mean_FisherZ = young,
    old_mean_FisherZ = old,
    delta_FisherZ = obs,
    PValue = p,
    permutations = Bden
  )
}
fwrite(
  rbindlist(density_coverage),
  'results/tables/three_cohort/GSE159217_density_coverage.tsv',
  sep = '\t'
)
den <- rbindlist(records)
den$FDR <- p.adjust(den$PValue, 'BH')
fwrite(den, 'results/tables/three_cohort/GSE159217_differential_coexpression.tsv', sep = '\t')
