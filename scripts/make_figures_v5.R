# Figures for the Vibrio cholerae insertion-sequence (IS) project.
# Reads ONLY the tables in <project>/figure_data_v3/ and writes NEW files into <project>/figures/.
# Run in RStudio: open this file, press the "Source" button (top right of the editor).
# Or in a terminal: Rscript make_figures.R "<project folder>"
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr); library(readr) })
args <- commandArgs(trailingOnly = TRUE)
PROJ <- if (length(args) > 0) args[1] else "E:/Self Project/vibrio cholerae IS"   # <- change if needed
IN  <- file.path(PROJ, "figure_data_v3")
OUT <- file.path(PROJ, "figures_v5")
if (dir.exists(OUT) && length(list.files(OUT)) > 0) stop("figures_v5/ already has files - nothing overwritten. Rename or move it first.")
dir.create(OUT, showWarnings = FALSE)
rd <- function(f) read_tsv(file.path(IN, f), show_col_types = FALSE, progress = FALSE)

pal <- c(blue = "#0072B2", orange = "#E69F00", green = "#009E73", red = "#D55E00", grey = "#7F7F7F", sky = "#56B4E9", purple = "#CC79A7")
th <- theme_classic(base_size = 11) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
                                           legend.position = "top", plot.title = element_text(face = "bold", size = 11))
save_fig <- function(p, name, w, h) {
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h)
  message("saved ", name)
}
mlab <- c(between_genes_both_persistent = "Both\nneighbours\npersistent",
          between_genes_persistent_plus_accessory = "One\npersistent,\none accessory",
          between_genes_both_accessory = "Both\nneighbours\naccessory",
          in_RGP_given_between = "Inside\nan RGP")
meta  <- rd("genome_meta.tsv")
tests <- rd("fig2_junction_tests.tsv") |> filter(measure %in% names(mlab), set == "main_set") |>
  mutate(measure = factor(mlab[measure], levels = mlab), stratum = factor(stratum, levels = c("all", "chr1", "chr2")))
analysis_lab <- c(no_correction = "All IS", no_interrupting_IS = "Interrupting IS removed",
                  `lineage_ANI99.9` = "One count per insertion\n(99.9% ANI groups)", `lineage_ANI99.99` = "One count per insertion\n(99.99% ANI groups)")

# ---- Figure 1: how many IS, which families ------------------------------------------------------
f1b <- rd("fig1b_is_per_genome_chromosome.tsv") |> filter(set == "main_set") |>
  complete(genome = meta$genome, contig_rank = c("chr1", "chr2", "other"), fill = list(n_IS = 0, set = "main_set"))
p1a <- ggplot(f1b, aes(n_IS)) + geom_histogram(binwidth = 2, boundary = 0, fill = pal["blue"], colour = "white") +
  facet_wrap(~contig_rank, ncol = 1, scales = "free_y", labeller = as_labeller(c(chr1 = "Chromosome 1", chr2 = "Chromosome 2", other = "Other contigs"))) + labs(x = "IS per genome (main set)", y = "Number of genomes", title = "A", caption = sprintf("A few genomes have many IS (up to %d on chromosome 1);\ntheir bars are too thin to see.", max(f1b$n_IS[f1b$contig_rank == "chr1"]))) + th
f1 <- rd("fig1_is_per_genome_family.tsv") |> filter(set == "main_set") |> group_by(family) |> summarise(n = sum(n_IS)) |>
  mutate(family = reorder(family, n))
p1b <- ggplot(f1, aes(n, family)) + geom_col(fill = pal["blue"]) + labs(x = "IS copies in 181 genomes (main set)", y = NULL, title = "B") + th
save_fig(p1a, "fig1A_is_per_genome", 4, 4); save_fig(p1b, "fig1B_is_per_family", 5, 5)

# ---- Figure 2: observed vs random junction types (one count per insertion, 99.9% ANI groups) ------
d2 <- tests |> filter(analysis == "lineage_ANI99.9")
p2 <- ggplot(d2, aes(measure)) +
  geom_linerange(aes(ymin = expected_2.5pct, ymax = expected_97.5pct, colour = "Random positions\n(mean, 2.5-97.5%)"), linewidth = 3, alpha = .5) +
  geom_point(aes(y = expected_mean, colour = "Random positions\n(mean, 2.5-97.5%)"), shape = 95, size = 6) +
  geom_point(aes(y = observed, colour = "Observed IS"), size = 2.5) +
  scale_colour_manual(NULL, values = c("Observed IS" = unname(pal["red"]), "Random positions\n(mean, 2.5-97.5%)" = unname(pal["grey"]))) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  facet_wrap(~stratum, labeller = as_labeller(c(all = "Chromosomes 1 + 2", chr1 = "Chromosome 1", chr2 = "Chromosome 2"))) +
  labs(x = NULL, y = "Share of IS insertion sites", title = "Where IS sit relative to neighbouring genes and RGPs (predicted)") +
  th + theme(axis.text.x = element_text(size = 7))
save_fig(p2, "fig2_observed_vs_random", 10, 4.4)
# ratios across analyses (observed / expected_mean); all chromosomes
d2b <- tests |> filter(stratum == "all", analysis %in% names(analysis_lab)) |> mutate(analysis = factor(analysis_lab[analysis], levels = analysis_lab))
p2b <- ggplot(d2b, aes(measure, observed_over_expected, fill = analysis)) + geom_col(position = position_dodge(.8), width = .75) +
  geom_hline(yintercept = 1, linetype = 2) + scale_fill_manual(NULL, values = unname(pal[c("grey", "sky", "blue", "orange")])) +
  labs(x = NULL, y = "Observed / random expectation", title = "Does the result depend on how IS are counted?") + th +
  theme(axis.text.x = element_text(size = 7), legend.text = element_text(size = 7))
save_fig(p2b, "fig2B_ratio_by_analysis", 9, 4)

# ---- Figure 3: RGP status ---------------------------------------------------------------------------
base <- rd("fig3_rgp_baseline.tsv")
f3 <- rd("fig3_rgp_status.tsv") |> filter(set == "main_set") |> group_by(contig_rank, rgp_status) |> summarise(n = sum(n_IS), .groups = "drop") |>
  group_by(contig_rank) |> mutate(share = n / sum(n)) |> ungroup() |>
  mutate(rgp_status = factor(rgp_status, levels = c("inside", "partial_edge", "no"), labels = c("Inside an RGP", "Overlaps an RGP edge", "Outside RGPs")))
p3 <- ggplot(f3, aes(contig_rank, share, fill = rgp_status)) + geom_col(width = .6) +
  scale_fill_manual(NULL, values = unname(pal[c("red", "orange", "grey")])) + scale_y_continuous(labels = scales::percent) +
  scale_x_discrete(labels = c(chr1 = "Chromosome 1", chr2 = "Chromosome 2", other = "Other contigs")) +
  labs(x = NULL, y = "Share of IS (main set)", title = "IS and regions of genome plasticity (RGPs)",
       caption = sprintf("RGPs make up %.1f%% of the genome sequence (181 genomes).\nOther contigs are plasmid-like; their RGP status is not informative.", 100 * base$rgp_share)) + th
save_fig(p3, "fig3_rgp_status", 5, 4)

# ---- Figure 5: gene interruption (protein-spanning IS, DIAMOND method) -------------------------------
f5 <- rd("fig5_interrupt_by_is_family.tsv") |> filter(n_tested >= 20) |> mutate(is_family = reorder(is_family, share_spanning))
p5a <- ggplot(f5, aes(share_spanning, is_family)) + geom_col(fill = pal["blue"]) +
  geom_text(aes(label = paste0(n_spanning, "/", n_tested)), hjust = -.1, size = 3) + scale_x_continuous(labels = scales::percent, expand = expansion(mult = c(0, .25))) +
  labs(x = "IS whose junction is spanned by a protein alignment", y = NULL, title = "A  Predicted gene interruptions by IS family", subtitle = "IS families with at least 20 IS tested (all tested IS, 181 genomes)") + th
save_fig(p5a, "fig5A_interruption_by_family", 6, 4.5)
f5g <- rd("fig5_interrupted_gene_families_named.tsv") |> slice_max(n_IS, n = 15, with_ties = FALSE) |> mutate(product = ifelse(nchar(product) > 46, paste0(substr(product, 1, 43), "..."), product), gene_family = reorder(paste0(product, "  [", gene_family, "]"), n_IS))
p5b <- ggplot(f5g, aes(n_IS, gene_family, fill = partition)) + geom_col() +
  scale_fill_manual(NULL, values = c(persistent = unname(pal["blue"]), shell = unname(pal["orange"]), cloud = unname(pal["red"]))) +
  labs(x = "IS interrupting the gene family", y = "Gene family: product [PPanGGOLiN ID]", title = "B  The 15 most often interrupted gene families") + th
save_fig(p5b, "fig5B_interrupted_gene_families", 8.5, 4.5)
cat("done - files are in", OUT, "\n")
