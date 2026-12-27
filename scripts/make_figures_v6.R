suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(readr) })
args <- commandArgs(trailingOnly = TRUE)
PROJ <- if (length(args) > 0) args[1] else "E:/Self Project/vibrio cholerae IS"
IN  <- file.path(PROJ, "figure_data_v4")
OUT <- file.path(PROJ, "figures_v6")
if (dir.exists(OUT) && length(list.files(OUT)) > 0) stop("figures_v6/ already has files - nothing overwritten.")
dir.create(OUT, showWarnings = FALSE)
pal <- c(blue = "#0072B2", orange = "#E69F00", grey = "#7F7F7F", sky = "#56B4E9", red = "#D55E00")
th <- theme_classic(base_size = 11) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
                                           legend.position = "top", plot.title = element_text(face = "bold", size = 11))
save_fig <- function(p, name, w, h) {
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h); message("saved ", name) }
mlab <- c(between_genes_both_persistent = "Both\nneighbours\npersistent", between_genes_persistent_plus_accessory = "One\npersistent,\none accessory",
          between_genes_both_accessory = "Both\nneighbours\naccessory", in_RGP_given_between = "Inside\nan RGP")
tests <- read_tsv(file.path(IN, "fig2_junction_tests.tsv"), show_col_types = FALSE, progress = FALSE) |>
  filter(measure %in% names(mlab), set == "main_set") |>
  mutate(measure = factor(mlab[measure], levels = mlab), stratum = factor(stratum, levels = c("all", "chr1", "chr2")))
analysis_lab <- c(no_correction = "All IS", no_interrupting_IS = "Interrupting IS removed",
                  `lineage_ANI99.9` = "One count per insertion\n(99.9% ANI groups)", `lineage_ANI99.99` = "One count per insertion\n(99.99% ANI groups)")
cap <- "177 genomes: the 4 single-contig assemblies are left out because their IS cannot be assigned to chromosome 1 or 2."
d2 <- tests |> filter(analysis == "lineage_ANI99.9")
p2 <- ggplot(d2, aes(measure)) +
  geom_linerange(aes(ymin = expected_2.5pct, ymax = expected_97.5pct, colour = "Random positions\n(mean, 2.5-97.5%)"), linewidth = 3, alpha = .5) +
  geom_point(aes(y = expected_mean, colour = "Random positions\n(mean, 2.5-97.5%)"), shape = 95, size = 6) +
  geom_point(aes(y = observed, colour = "Observed IS"), size = 2.5) +
  scale_colour_manual(NULL, values = c("Observed IS" = unname(pal["red"]), "Random positions\n(mean, 2.5-97.5%)" = unname(pal["grey"]))) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  facet_wrap(~stratum, labeller = as_labeller(c(all = "Chromosomes 1 + 2", chr1 = "Chromosome 1", chr2 = "Chromosome 2"))) +
  labs(x = NULL, y = "Share of IS insertion sites", title = "Where IS sit relative to neighbouring genes and RGPs (predicted)", caption = cap) +
  th + theme(axis.text.x = element_text(size = 7))
save_fig(p2, "fig2_observed_vs_random_excl4", 10, 4.6)
d2b <- tests |> filter(stratum == "all", analysis %in% names(analysis_lab)) |> mutate(analysis = factor(analysis_lab[analysis], levels = analysis_lab))
p2b <- ggplot(d2b, aes(measure, observed_over_expected, fill = analysis)) + geom_col(position = position_dodge(.8), width = .75) +
  geom_hline(yintercept = 1, linetype = 2) + scale_fill_manual(NULL, values = unname(pal[c("grey", "sky", "blue", "orange")])) +
  labs(x = NULL, y = "Observed / random expectation", title = "Does the result depend on how IS are counted?", caption = cap) + th +
  theme(axis.text.x = element_text(size = 7), legend.text = element_text(size = 7))
save_fig(p2b, "fig2B_ratio_by_analysis_excl4", 9, 4.2)
cat("done - files are in", OUT, "\n")
