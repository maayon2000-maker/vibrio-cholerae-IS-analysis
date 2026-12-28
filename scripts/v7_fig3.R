args <- commandArgs(trailingOnly = TRUE)
source(file.path(args[1], "R_scripts", "v7_common.R"))

main <- read_res("junction_chronly_cluster_ANI99.9_excl_single_contig_results.tsv") %>% filter(set == "main_set")
meas <- c(between_genes_both_persistent = "Both neighbours persistent",
          between_genes_persistent_plus_accessory = "One persistent, one accessory",
          between_genes_both_accessory = "Both neighbours accessory",
          in_RGP_given_between = "Inside an island (RGP)")
strata <- c(chromosomes = "Chromosomes 1 + 2", chr1 = "Chromosome 1", chr2 = "Chromosome 2")
da <- main %>%
  filter(measure %in% names(meas), stratum %in% names(strata)) %>%
  mutate(x = length(meas) + 1 - match(measure, names(meas)),
         stratum_lab = factor(strata[stratum], levels = unname(strata)),
         lo = `expected_2.5%`, hi = `expected_97.5%`)
stopifnot(nrow(da) == 12)
write_tsv(da %>% select(stratum, measure, n_events, observed_proportion, expected_mean, lo, hi, p_two_sided),
          file.path(DATA, "fig3a_observed_vs_random.tsv"))

pa <- ggplot(da) +
  geom_rect(aes(xmin = x - 0.25, xmax = x + 0.25, ymin = lo, ymax = hi, fill = "Random positions: mean and 2.5-97.5% range")) +
  geom_segment(aes(x = x - 0.25, xend = x + 0.25, y = expected_mean, yend = expected_mean), colour = "grey35", linewidth = 0.6) +
  geom_point(aes(x = x, y = observed_proportion, colour = "Observed IS"), size = 3) +
  facet_wrap(~ stratum_lab, nrow = 1) +
  scale_x_continuous(breaks = rev(seq_along(meas)), labels = unname(meas), limits = c(0.5, length(meas) + 0.5)) +
  scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1), labels = c("0%", "25%", "50%", "75%", "100%")) +
  scale_colour_manual(values = c("Observed IS" = unname(COL["orange"]))) +
  scale_fill_manual(values = c("Random positions: mean and 2.5-97.5% range" = "grey80")) +
  guides(colour = guide_legend(order = 1), fill = guide_legend(order = 2)) +
  coord_flip(ylim = c(0, 1)) +
  labs(x = NULL, y = "Share of IS insertion events") +
  theme_v7(10) + theme(legend.position = "top", panel.spacing = unit(1, "lines"))

E <- function(g, lab, lvl, f) data.frame(g = g, lab = lab, lvl = lvl, f = f, stringsAsFactors = FALSE)
L1 <- "99.9% ANI"
L2 <- "99.99% ANI"
L3 <- "No ANI grouping"
base <- "junction_chronly_cluster_ANI99.9_excl_single_contig"
base4 <- "junction_chronly_cluster_ANI99.99_excl_single_contig"
spec <- bind_rows(
  E("Main analysis", "PPanGGOLiN islands (RGPs)", L1, paste0(base, "_results.tsv")),
  E("Main analysis", "PPanGGOLiN islands (RGPs)", L2, paste0(base4, "_results.tsv")),
  E("How IS are counted", "All IS, no collapsing", L3, "junction_chronly_all_excl_single_contig_results.tsv"),
  E("How IS are counted", "Interrupting IS removed", L3, "junction_chronly_nospan_excl_single_contig_results.tsv"),
  E("How IS are counted", "One genome per ANI group (20 draws)", L3, sprintf("junction_chronly_nospan_excl_single_contig_oneper%d_results.tsv", 101:120)),
  E("How IS are counted", "One event per insertion site", L1, paste0(base, "_site_results.tsv")),
  E("How IS are counted", "Events from core tree (2 roots)", L1, c(paste0(base, "_tree_results.tsv"), paste0(base, "_treeroot2_results.tsv"))),
  E("Island calling controls", "IS genes removed from pangenome", L1, paste0(base, "_noIS_results.tsv")),
  E("Island calling controls", "IS genes removed from pangenome", L2, paste0(base4, "_noIS_results.tsv")),
  E("Island calling controls", "Random genes removed (3 runs)", L1, sprintf("%s_randgene%d_results.tsv", base, 101:103)),
  E("Island calling controls", "Weak IS families left out", L1, paste0(base, "_exweak_results.tsv")),
  E("Island calling controls", "Weak IS families left out", L2, paste0(base4, "_exweak_results.tsv")),
  E("Island definition", "Composition islands", L1, paste0(base, "_comp_results.tsv")),
  E("Island definition", "Composition islands", L2, paste0(base4, "_comp_results.tsv")),
  E("Island definition", "IslandPath-DIMOB", L1, paste0(base, "_isp_results.tsv")),
  E("Island definition", "IslandPath-DIMOB", L2, paste0(base4, "_isp_results.tsv"))
)

get_ratio <- function(f) {
  r <- read_res(f) %>% filter(set == "main_set", stratum == "chromosomes", measure == "in_RGP_given_between")
  stopifnot(nrow(r) == 1)
  tibble(n_events = r$n_events, observed = r$observed_proportion, expected = r$expected_mean,
         exp_lo = r$`expected_2.5%`, exp_hi = r$`expected_97.5%`,
         ratio = r$observed_proportion / r$expected_mean)
}
res <- bind_cols(spec, bind_rows(lapply(spec$f, get_ratio)))
write_tsv(res, file.path(DATA, "fig3b_robustness_ratios.tsv"))

summ <- res %>% group_by(g, lab, lvl) %>%
  summarise(files = n(), events = paste(range(n_events), collapse = "-"),
            ratio_min = round(min(ratio), 2), ratio_median = round(median(ratio), 2), ratio_max = round(max(ratio), 2), .groups = "drop")
print(as.data.frame(summ))

res$lab_f <- factor(res$lab, levels = rev(unique(spec$lab)))
res$g_f <- factor(res$g, levels = unique(spec$g))
res$lvl_f <- factor(res$lvl, levels = c(L1, L2, L3))

pb <- ggplot(res, aes(x = ratio, y = lab_f, colour = lvl_f)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "black", linewidth = 0.4) +
  geom_point(size = 2.4, alpha = 0.85, position = position_dodge(width = 0.55)) +
  facet_grid(g_f ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_x_continuous(breaks = 0:6) +
  coord_cartesian(xlim = c(0, max(3.2, max(res$ratio) + 0.25))) +
  scale_colour_manual(values = c(setNames(unname(COL[c("blue", "gold", "grey")]), c(L1, L2, L3)))) +
  labs(x = "Observed / random ratio", y = NULL) +
  theme_v7(10) +
  theme(legend.position = "top", strip.placement = "outside",
        strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold"))

save_composite("Figure_3_evidence", list(pa, pb), c(4.2, 5.4), c("(a)", "(b)"), 7.2, 9.4)
