suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr); library(readr); library(grid) })

args <- commandArgs(trailingOnly = TRUE)
proj <- if (length(args) >= 1) args[1] else getwd()
OUT <- file.path(proj, "figures_v7")
DATA <- file.path(proj, "figure_data_v7")
dir.create(OUT, showWarnings = FALSE)
dir.create(DATA, showWarnings = FALSE)

COL <- c(orange = "#D55E00", blue = "#0072B2", sky = "#56B4E9", gold = "#E69F00", grey = "#808080")

theme_v7 <- function(base = 11) {
  theme_classic(base_size = base) +
    theme(axis.text = element_text(colour = "black"),
          axis.line = element_line(colour = "black", linewidth = 0.4),
          axis.ticks = element_line(colour = "black", linewidth = 0.4),
          strip.background = element_blank(),
          strip.text = element_text(face = "bold"),
          legend.title = element_blank(),
          legend.key = element_blank(),
          plot.margin = margin(22, 8, 6, 8))
}

read_res <- function(f) {
  p <- file.path(proj, f)
  if (!file.exists(p)) stop("missing result file: ", f)
  read_tsv(p, show_col_types = FALSE, progress = FALSE)
}

save_composite <- function(name, plots, heights, labels, w, h) {
  draw <- function() {
    grid.newpage()
    pushViewport(viewport(layout = grid.layout(length(plots), 1, heights = unit(heights, "null"))))
    for (i in seq_along(plots)) {
      print(plots[[i]], vp = viewport(layout.pos.row = i, layout.pos.col = 1))
      grid.text(labels[i], x = unit(2, "mm"), y = unit(1, "npc") - unit(2, "mm"),
                just = c("left", "top"), gp = gpar(fontface = "bold", fontsize = 15),
                vp = viewport(layout.pos.row = i, layout.pos.col = 1))
    }
    popViewport()
  }
  fpng <- file.path(OUT, paste0(name, ".png"))
  fpdf <- file.path(OUT, paste0(name, ".pdf"))
  if (capabilities("cairo")) {
    png(fpng, width = w, height = h, units = "in", res = 300, type = "cairo")
  } else {
    png(fpng, width = w, height = h, units = "in", res = 300)
  }
  draw()
  invisible(dev.off())
  pdf(fpdf, width = w, height = h)
  draw()
  invisible(dev.off())
  message("saved ", fpng)
  message("saved ", fpdf)
}
