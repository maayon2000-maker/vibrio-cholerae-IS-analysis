suppressMessages({library(ggplot2); library(dplyr); library(readr)})
args <- commandArgs(trailingOnly = TRUE); proj <- args[1]
d <- read_tsv(file.path(proj, "figure_data_v3/fig5_interrupted_families_lineage_v2.tsv"), show_col_types = FALSE)
names(d) <- make.names(names(d))
d <- d |> arrange(desc(n_ANI99.9_groups), desc(n_IS)) |> slice_head(n = 15) |>
  mutate(product = ifelse(nchar(product) > 46, paste0(substr(product, 1, 43), "..."), product),
         lab = paste0(product, "  [", gene_family, "]"),
         lab = factor(lab, levels = rev(lab)),
         note = sprintf("%d IS in %d genomes", n_IS, n_IS_genomes))
cols <- c(cloud = "#D55E00", persistent = "#0072B2", shell = "#E69F00")
p <- ggplot(d, aes(n_ANI99.9_groups, lab, fill = partition)) +
  geom_col(width = 0.9) +
  geom_text(aes(label = note), hjust = -0.05, size = 3.4) +
  scale_fill_manual(values = cols, name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.55)), breaks = scales::breaks_pretty()) +
  labs(x = "ANI 99.9% groups with an interrupting IS",
       y = "Gene family: product [PPanGGOLiN ID]",
       title = "C  Interrupted gene families, counted by lineage group (predicted)",
       caption = "Groups are near-identical genomes (ANI 99.9%), so a family hit in many genomes of one group counts once.") +
  theme_classic(base_size = 13) +
  theme(legend.position = "top", plot.title.position = "plot", plot.caption.position = "plot",
        plot.title = element_text(face = "bold"), plot.caption = element_text(hjust = 0))
dir.create(file.path(proj, "figures_v5"), showWarnings = FALSE)
ggsave(file.path(proj, "figures_v5/fig5C_interrupted_families_by_lineage.png"), p, width = 9.5, height = 4.8, dpi = 300)
ggsave(file.path(proj, "figures_v5/fig5C_interrupted_families_by_lineage.pdf"), p, width = 9.5, height = 4.8)
cat("saved fig5C_interrupted_families_by_lineage\n")
