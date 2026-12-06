project_modules <- function(modules, pcs, common_ids, expression) {
  sapply(modules, function(module) {
    ids <- intersect(pcs[[module]]$genes, common_ids)
    loadings <- pcs[[module]]$loading[ids]
    loadings <- loadings / sqrt(sum(loadings^2))
    as.numeric(scale(scale(expression[, ids, drop = FALSE]) %*% loadings))
  })
}

source('figures/save_plot.R')
plot_network <- function(name, draw, w = 10, h = 6) {
  save_plot(name, draw, w, h, 'results/figures/wgcna', 5)
}
module_association <- function(ME, meta, formula, coefficient) {
  design <- model.matrix(formula, meta)
  stopifnot(qr(design)$rank == ncol(design), nrow(ME) == nrow(design))
  k <- match(coefficient, colnames(design))
  stopifnot(!is.na(k))
  n <- nrow(design)
  p <- ncol(design)
  df <- n - p
  inv <- solve(crossprod(design))
  leverage <- rowSums((design %*% inv) * design)
  result <- lapply(colnames(ME), function(m) {
    fit <- lm.fit(design, ME[, m])
    se <- sqrt(diag(inv) * sum(fit$residuals^2) / df)
    tt <- fit$coefficients[k] / se[k]
    prob <- 2 * pt(-abs(tt), df)
    u <- fit$residuals / (1 - leverage)
    covhc <- inv %*% crossprod(design * u) %*% inv
    seh <- sqrt(covhc[k, k])
    ph <- 2 * pt(-abs(fit$coefficients[k] / seh), df)
    data.frame(
      module = m,
      n = n,
      effect = fit$coefficients[k],
      SE = se[k],
      CI_low = fit$coefficients[k] - qt(.975, df) * se[k],
      CI_high = fit$coefficients[k] + qt(.975, df) * se[k],
      t = tt,
      df = df,
      PValue = prob,
      partial_cor = sign(tt) * sqrt(tt^2 / (tt^2 + df)),
      SE_HC3 = seh,
      PValue_HC3 = ph
    )
  })
  out <- do.call(rbind, result)
  rownames(out) <- NULL
  out$FDR <- p.adjust(out$PValue, 'BH')
  out$FDR_HC3 <- p.adjust(out$PValue_HC3, 'BH')
  out
}
export_pc_loadings <- function(
  discovery,
  path = 'results/tables/wgcna/PC1_loadings.tsv'
) {
  loadings <- data.table::rbindlist(lapply(discovery$modules, function(m) {
    ids <- discovery$pcs[[m]]$genes
    data.frame(
      module = m,
      gene_id = ids,
      loading = unname(discovery$pcs[[m]]$loading[ids]),
      discovery_mean = colMeans(discovery$x[, ids, drop = FALSE]),
      discovery_SD = apply(discovery$x[, ids, drop = FALSE], 2, sd)
    )
  }))
  data.table::fwrite(loadings, path, sep = '\t')
}
plot_module_preservation <- function(pres) {
  xrange <- c(min(pres$common_genes) / 1.35, max(pres$common_genes) * 2)
  plot_network(
    '20_module_preservation',
    function() {
      par(mfrow = c(1, 2))
      plot(
        pres$common_genes,
        pres$Zsummary.pres,
        pch = 21,
        bg = pres$module,
        cex = 1.2,
        log = 'x',
        xlim = xrange,
        ylim = c(min(0, min(pres$Zsummary.pres)) - 1, max(pres$Zsummary.pres) * 1.15),
        xlab = 'Common module genes (log scale)',
        ylab = 'Zsummary (not a p-value)',
        main = 'A  External structural preservation'
      )
      abline(h = c(2, 10), lty = 2, col = 'grey50')
      text(pres$common_genes, pres$Zsummary.pres, pres$module, pos = 3, cex = .6)
      plot(
        pres$common_genes,
        pres$medianRank.pres,
        pch = 21,
        bg = pres$module,
        cex = 1.2,
        log = 'x',
        xlim = xrange,
        ylim = c(0, max(pres$medianRank.pres) + 1),
        xlab = 'Common module genes (log scale)',
        ylab = 'Median rank (lower = more preserved)',
        main = 'B  Relative preservation ranking'
      )
      text(pres$common_genes, pres$medianRank.pres, pres$module, pos = 3, cex = .6)
    },
    12,
    6
  )
}
