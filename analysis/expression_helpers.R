read_geo_field <- function(lines, key) {
  matched <- lines[startsWith(lines, paste0(key, '\t'))]
  lapply(matched, function(line) {
    values <- strsplit(line, '\t', fixed = TRUE)[[1]][-1]
    gsub('^"|"$', '', values)
  })
}

fit_ql <- function(y, design, coefficient) {
  y <- edgeR::estimateDisp(y, design, robust = TRUE)
  fit <- edgeR::glmQLFit(y, design, robust = TRUE)
  test <- edgeR::glmQLFTest(fit, coef = coefficient)
  list(y = y, fit = fit, table = edgeR::topTags(test, n = Inf, sort.by = 'none')$table)
}

hallmark_fit <- function(result, pathways, seed = NULL) {
  if (!is.null(seed)) {
    set.seed(seed)
  }
  # FDR順の表からシンボルごとに先頭のIDを採用する。Fの微小な負値は順位計算で0とする。
  ranked_genes <- result[!duplicated(result$symbol) & nzchar(result$symbol), ]
  ranks <- sort(
    setNames(sign(ranked_genes$logFC) * sqrt(pmax(ranked_genes$F, 0)), ranked_genes$symbol),
    decreasing = TRUE
  )
  stopifnot(all(is.finite(ranks)))
  g <- fgsea::fgseaMultilevel(pathways, ranks, minSize = 15, maxSize = 500, eps = 0, nproc = 1)
  g <- g[order(padj)]
  g$leadingEdge <- vapply(g$leadingEdge, paste, collapse = ';', FUN.VALUE = '')
  g
}

camera_hallmark <- function(voom_data, design, contrast, symbols, pathways) {
  indices <- lapply(pathways, function(genes) which(symbols %in% genes))
  result <- limma::camera(
    voom_data,
    index = indices,
    design = design,
    contrast = contrast,
    inter.gene.cor = 0.01
  )
  result$pathway <- rownames(result)
  result
}

ql_fit <- function(y, design, coefficient, annotation) {
  stopifnot(qr(design)$rank == ncol(design))
  model <- fit_ql(y, design, coefficient)
  y <- model$y
  fit <- model$fit
  de_table <- model$table
  de_table$gene_id <- rownames(de_table)
  de_table$symbol <- annotation$symbol[match(de_table$gene_id, annotation$gene_id )]
  de_table$symbol[is.na(de_table$symbol)] <- de_table$gene_id[is.na(de_table$symbol )]
  list(y = y, fit = fit, table = de_table[order(de_table$FDR), ])
}
