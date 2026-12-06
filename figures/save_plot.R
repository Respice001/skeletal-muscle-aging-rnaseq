save_plot <- function(
  name,
  draw,
  w = 10,
  h = 5,
  folder = 'results/figures',
  left_margin = 4.5
) {
  for (ext in c('pdf', 'png')) {
    path <- file.path(folder, paste0(name, '.', ext))
    if (ext == 'pdf') {
      pdf(path, width = w, height = h)
    } else {
      png(path, width = round(w * 160), height = round(h * 160), res = 160)
    }
    tryCatch(
      {
        par(mar = c(4.5, left_margin, 3, 1), las = 1, bty = 'l')
        draw()
      },
      finally = dev.off()
    )
  }
}

plot_cohort <- function(name, draw, w = 10, h = 6) {
  save_plot(name, draw, w, h, 'results/figures/three_cohort', 5)
}
