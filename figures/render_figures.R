args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript --vanilla render_figures.R AUDIT_OUTPUT FIGURE_OUTPUT")
}
if (!capabilities("cairo")) {
  stop("This script needs R built with Cairo support.")
}
dir.create(args[2], recursive = TRUE, showWarnings = FALSE)
read_audit <- function(name) {
  read.delim(file.path(args[1], name), check.names = FALSE)
}
library(grid)
cohorts <- c("GESTALT_group", "Mayo", "Wageningen")
short <- c("GESTALT", "Mayo", "Wageningen")
ink <- "#25323B"
muted <- "#5B6268"
gridc <- "#DFE1DC"
navy <- "#405A73"
green <- "#186C69"
orange <- "#AE5740"
gold <- "#B18B4F"
cohort_colour <- c(navy, green, orange)
paper <- "#F5F6F2"
faint <- "#FFFEFB"
rule <- "#A1A8A0"
num <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
fmt_fdr <- function(v) {
  if (v < 0.001) {
    formatC(v, format = "e", digits = 2)
  } else {
    formatC(v, format = "fg", digits = 3, flag = "#")
  }
}
label <- function(
  text,
  x,
  y,
  size = 11,
  colour = ink,
  bold = FALSE,
  just = "left"
) {
  grid.text(
    text,
    x,
    y,
    just = just,
    gp = gpar(fontsize = size, col = colour, fontface = if (bold) "bold" else "plain")
  )
}
box <- function(x, y, w, h, fill, border = NA) {
  grid.rect(x, y, w, h, gp = gpar(fill = fill, col = border))
}
seg <- function(x0, y0, x1, y1, col = gridc, lwd = .8) {
  grid.segments(x0, y0, x1, y1, gp = gpar(col = col, lwd = lwd))
}
make_pdf <- function(name, h, fn) {
  cairo_pdf(
    file.path(args[2], name),
    width = 7.10,
    height = h,
    family = "sans",
    bg = "white",
    onefile = TRUE
  )
  on.exit(dev.off())
  grid.newpage()
  fn()
}

call_overlap <- read_audit("fig2_call_overlap.tsv")
call_overlap <- call_overlap[match(cohorts, call_overlap$cohort), ]
stopifnot(
  !anyNA(call_overlap),
  rowSums(call_overlap[c("edgeR_only", "both", "voom_only")]) == call_overlap$union,
  call_overlap$both + call_overlap$edgeR_only == call_overlap$edgeR,
  call_overlap$both + call_overlap$voom_only == call_overlap$voom,
  call_overlap$edgeR_only + call_overlap$voom_only == c(2, 433, 340)
)

# 白黒印刷でも区別できるよう斜線を用いる。
hatch <- function(left, right, bottom, top, by = .008, colour = rule) {
  if (right <= left) {
    return(invisible())
  }
  box((left + right) / 2, (bottom + top) / 2, right - left, top - bottom, "white")
  sl <- 1.8
  for (k in seq(left - (top - bottom) / sl, right, by = by)) {
    x0 <- max(k, left)
    x1 <- min(k + (top - bottom) / sl, right)
    if (x1 > x0) {
      seg(x0, bottom + (x0 - k) * sl, x1, bottom + (x1 - k) * sl, colour, .6)
    }
  }
  box((left + right) / 2, (bottom + top) / 2, right - left, top - bottom, NA, colour)
}
make_pdf("figure_2_R.pdf", 4.25, function() {
  for (i in seq_along(short)) {
    yy <- .77 - (i - 1) * .268
    label(short[i], .035, yy + .073, 13, navy, TRUE)
    label(
      sprintf("Union: %s     Jaccard: %.3f", num(call_overlap$union[i]), call_overlap$jaccard[i]),
      .965,
      yy + .073,
      10,
      muted,
      FALSE,
      "right"
    )
    vals <- as.numeric(call_overlap[i, c("both", "edgeR_only", "voom_only")])
    cols <- c(navy, green, orange)
    ww <- .93 * vals / call_overlap$union[i]
    edges <- .035 + c(0, cumsum(ww))
    for (j in 1:3) {
      if (ww[j] > 0) {
        if (j == 2) {
          hatch(edges[j], edges[j + 1], yy - .031, yy + .031, colour = green)
        } else {
          box(edges[j] + ww[j] / 2, yy, ww[j], .062, cols[j])
        }
      }
    }
    for (j in 1:3) {
      label(
        paste0(c("Both: ", "edgeR only: ", "limma-voom only: ")[j], num(vals[j])),
        c(.035, .35, .65)[j],
        yy - .065,
        10,
        cols[j],
        j == 1
      )
    }
  }
  for (j in 1:3) {
    xx <- c(.035, .35, .65)[j]
    if (j == 2) {
      hatch(xx, xx + .024, .944, .972, by = .005, colour = green)
    } else {
      box(xx + .012, .958, .024, .028, c(navy, green, orange)[j])
    }
    label(c("Both", "edgeR only", "limma-voom only")[j], xx + .034, .958, 10)
  }
})

g <- read_audit("fig3_key_gene_intervals.tsv")
genes <- c("MYH8", "TFAM", "PPARGC1A")
stopifnot(
  nrow(g) == 9L,
  length(unique(paste(g$cohort, g$gene))) == 9L,
  all(g$ci_low <= g$log2FC),
  all(g$ci_high >= g$log2FC),
  all(g$bh_fdr >= 0 & g$bh_fdr <= 1)
)
make_pdf("figure_3_R.pdf", 5.05, function() {
  xmin <- floor(min(g$ci_low))
  xmax <- ceiling(max(g$ci_high))
  ticks <- seq(xmin, xmax)
  xx <- function(v) .28 + (v - xmin) / (xmax - xmin) * .52
  label("BH FDR", .960, .962, 10.5, muted, TRUE, "right")
  for (i in seq_along(genes)) {
    hi <- .900 - (i - 1) * .269
    box(.50, hi - .085, .94, .228, if (i %% 2) paper else "white")
    label(genes[i], .035, hi, 12, navy, TRUE)
  }
  for (v in ticks) {
    seg(xx(v), .155, xx(v), .925, if (v == 0) gold else gridc, if (v == 0) 1.2 else .6)
  }
  for (i in seq_along(genes)) {
    for (j in seq_along(cohorts)) {
      gene_row <- g[g$gene == genes[i] & g$cohort == cohorts[j], ]
      stopifnot(nrow(gene_row) == 1L)
      y <- .845 - (i - 1) * .269 - (j - 1) * .058
      label(short[j], .035, y, 10.5, cohort_colour[j])
      cl <- cohort_colour[j]
      seg(xx(gene_row$ci_low), y, xx(gene_row$ci_high), y, cl, 1.25)
      for (v in c(gene_row$ci_low, gene_row$ci_high)) {
        seg(xx(v), y - .014, xx(v), y + .014, cl, 1.0)
      }
      grid.points(
        unit(xx(gene_row$log2FC), "npc"),
        unit(y, "npc"),
        pch = if (gene_row$bh_fdr < .05) 19 else 1,
        size = unit(2.15, "mm"),
        gp = gpar(col = cl, lwd = 1.05)
      )
      label(fmt_fdr(gene_row$bh_fdr), .960, y, 10.5, cl, gene_row$bh_fdr < .05, "right")
    }
  }
  seg(xx(xmin), .155, xx(xmax), .155, rule)
  for (v in ticks) {
    seg(xx(v), .155, xx(v), .143, rule)
    label(as.character(v), xx(v), .117, 10, muted, FALSE, "centre")
  }
  label(expression(log[2] * "FC (older vs. younger)"), .54, .043, 11, ink, FALSE, "centre")
})

h <- read_audit("fig4_hallmark.tsv")
paths <- c(
  "OXIDATIVE_PHOSPHORYLATION",
  "TNFA_SIGNALING_VIA_NFKB",
  "INTERFERON_ALPHA_RESPONSE",
  "TGF_BETA_SIGNALING",
  "EPITHELIAL_MESENCHYMAL_TRANSITION",
  "MYOGENESIS"
)
names_out <- c(
  "Oxidative phosphorylation (OXPHOS)",
  "TNF-α signaling via NF-κB",
  "IFN-α response",
  "TGF-β signaling",
  "Epithelial-mesenchymal transition",
  "Myogenesis"
)
make_pdf("figure_4_R.pdf", 4.35, function() {
  xc <- c(.475, .677, .879)
  lim <- 3.5
  lighter <- function(v) {
    colors <- if (v < 0) c("#FAF9F4", navy) else c("#FAF9F4", orange)
    ramp <- colorRamp(colors)
    rgb(ramp(pmin(abs(v) / lim, 1)), maxColorValue = 255)
  }
  label("Hallmark gene set", .032, .944, 10.5, ink, TRUE)
  for (j in 1:3) {
    label(short[j], xc[j], .944, 11, cohort_colour[j], TRUE, "centre")
  }
  seg(.027, .911, .973, .911, rule, .8)
  for (i in seq_along(paths)) {
    y <- .837 - (i - 1) * .114
    if (i == 1L) {
      box(.018, y, .008, .102, navy)
    }
    label(names_out[i], .034, y, 9.15, ink, i == 1L)
    for (j in 1:3) {
      pathway_row <- h[h$cohort == cohorts[j] & h$pathway == paste0("HALLMARK_", paths[i]),]
      stopifnot(
        nrow(pathway_row) == 1L,
        is.finite(pathway_row$NES),
        abs(pathway_row$NES) <= lim,
        is.finite(pathway_row$GSEA_FDR),
        is.finite(pathway_row$camera_FDR)
      )
      col <- lighter(pathway_row$NES)
      label_ink <- if (pathway_row$NES < -2.1 || pathway_row$NES > 2.4) {
        "#FFFFFF"
      } else {
        ink
      }
      flags <- c("G", "C")[c(pathway_row$GSEA_FDR, pathway_row$camera_FDR) < .05]
      box(xc[j], y, .191, .100, col)
      label(sprintf("%+.2f", pathway_row$NES), xc[j], y + .016, 12.4, label_ink, TRUE, "centre")
      label(
        if (length(flags)) paste(flags, collapse = "  +  ") else "-",
        xc[j],
        y - .023,
        8.1,
        label_ink,
        FALSE,
        "centre"
      )
    }
  }
  lx <- .039
  rx <- .313
  ly <- .091
  seqx <- seq(lx, rx, length.out = 71L)
  vals <- seq(-lim, lim, length.out = 70L)
  for (j in 1:70) {
    box(mean(seqx[j:(j + 1)]), ly, diff(seqx)[j] + .00015, .026, lighter(vals[j]))
  }
  label("GSEA NES", lx, .125, 8.9, muted, TRUE)
  for (j in 1:3) {
    label(
      c("-3.5", "0", "+3.5")[j],
      c(lx, (lx + rx) / 2, rx)[j],
      .057,
      8.5,
      muted,
      FALSE,
      "centre"
    )
  }
  label("FDR < 0.05:  G = GSEA;  C = camera", .424, .098, 9.2, ink, TRUE)
  label("The dash indicates neither test reached FDR < 0.05.", .424, .058, 8.4, muted)
})
mods <- c("black", "blue", "brown", "green", "red", "turquoise", "yellow")
ext <- c("Mayo", "Wageningen")
s1 <- read_audit("fig5_structure_and_scores.tsv")
s2 <- read_audit("fig6_sampling.tsv")
stopifnot(
  nrow(s1) == 14L,
  nrow(s2) == 14L,
  nrow(unique(s1[c("cohort", "module")])) == 14L,
  nrow(unique(s2[c("cohort", "module")])) == 14L,
  all(s1$group_fdr >= 0 & s1$group_fdr <= 1),
  all(s2$iterations == 500),
  all(abs(s2$significant / s2$iterations - s2$significant_fraction) < 1e-10)
)
make_pdf("figure_S1_R.pdf", 3.42, function() {
  label("Mayo", .198, .935, 12, green, TRUE, "centre")
  label("GESTALT", .5, .935, 12, navy, TRUE, "centre")
  label("Wageningen", .802, .935, 12, orange, TRUE, "centre")
  label("BH FDR", .10, .855, 9, muted, FALSE, "right")
  label("Zsummary", .205, .855, 9, muted, FALSE, "right")
  label("Fixed module", .5, .855, 9, muted, FALSE, "centre")
  label("Zsummary", .795, .855, 9, muted)
  label("BH FDR", .9, .855, 9, muted)
  seg(.025, .82, .975, .82, rule)
  box(.5, .434, .155, .736, faint)
  for (i in seq_along(mods)) {
    y <- .761 - (i - 1) * .111
    label(mods[i], .5, y, 10, navy, TRUE, "centre")
    for (j in 1:2) {
      module_row <- s1[s1$cohort == ext[j] & s1$module == mods[i], ]
      stopifnot(nrow(module_row) == 1L)
      xx <- c(.223, .777)[j]
      inward <- c(.408, .592)[j]
      lty <- if (module_row$Z_preservation < 2) {
        "dotted"
      } else if (module_row$Z_preservation > 10) {
        "solid"
      } else {
        "dashed"
      }
      grid.segments(xx, y, inward, y, gp = gpar(col = c(green, orange)[j], lwd = 1.05, lty = lty))
      grid.points(
        unit(xx, "npc"),
        unit(y, "npc"),
        pch = 21,
        size = unit(1.9, "mm"),
        gp = gpar(
          fill = if (module_row$group_fdr < .05) {
            c(green, orange)[j]
          } else {
            "white"
          },
          col = c(green, orange)[j]
        )
      )
      label(
        sprintf("%.2f", module_row$Z_preservation),
        c(.205, .795)[j],
        y,
        9,
        ink,
        FALSE,
        c("right", "left")[j]
      )
      label(
        fmt_fdr(module_row$group_fdr),
        c(.10, .9)[j],
        y,
        9,
        muted,
        FALSE,
        c("right", "left")[j]
      )
    }
  }
})
make_pdf("figure_S2_R.pdf", 1.48, function() {
  lo <- .165
  span <- .755
  x <- function(v) lo + v * span
  box(.172, .91, .018, .062, green)
  label("Mayo", .189, .91, 8.6, green)
  hatch(.311, .329, .878, .943, by = .004, colour = orange)
  label("Wageningen", .34, .91, 8.6, orange)
  for (v in seq(0, 1, .25)) {
    seg(x(v), .18, x(v), .78, gridc, .6)
    label(sprintf("%d%%", round(100 * v)), x(v), .085, 8, muted, FALSE, "centre")
  }
  for (i in seq_along(c("blue", "green", "red"))) {
    m <- c("blue", "green", "red")[i]
    yy <- .739 - (i - 1) * .21
    label(m, .035, yy - .025, 8.6, ink, TRUE)
    for (j in 1:2) {
      sampling_row <- s2[s2$cohort == ext[j] & s2$module == m, ]
      stopifnot(nrow(sampling_row) == 1L)
      v <- sampling_row$significant_fraction
      y <- yy - (j - 1) * .085
      if (v > 0) {
        if (j == 1) {
          box((lo + x(v)) / 2, y, x(v) - lo, .056, green)
        } else {
          hatch(lo, x(v), y - .026, y + .026, by = .006, colour = orange)
        }
      }
      label(sprintf("%.1f%%", 100 * v), x(v) + .011, y, 7.9, muted)
    }
  }
})
