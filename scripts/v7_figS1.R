args <- commandArgs(trailingOnly = TRUE)
source(file.path(args[1], "R_scripts", "v7_common.R"))

p <- file.path(proj, "figure_data_v4", "fig2_junction_tests.tsv")
if (!file.exists(p)) stop("missing table: fig2_junction_tests.tsv")
jt <- read_tsv(p, show_col_types = FALSE, progress = FALSE)

need <- c("analysis", "set", "stratum", "measure", "n_units", "observed", "expected_mean",
          "expected_2.5pct", "expected_97.5pct", "observed_over_expected")
stopifnot(all(need %in% names(jt)))

d <- jt %>% filter(set == "main_set", measure == "in_RGP_given_between")
an_lv <- c("no_correction", "no_interrupting_IS", "lineage_ANI99.9", "lineage_ANI99.99")
st_lv <- c("all", "chr1", "chr2")
stopifnot(setequal(unique(d$analysis), an_lv), nrow(d) == 12)
stopifnot(all(abs(d$observed_over_expected - d$observed / d$expected_mean) < 0.01))

all_row <- d %>% filter(stratum == "all")
stopifnot(all(all_row$n_units[match(an_lv, all_row$analysis)] == c(3103, 2836, 1450, 1893)))
stopifnot(identical(round(all_row$observed_over_expected[match(an_lv, all_row$analysis)], 2), c(2.95, 2.80, 2.36, 2.62)))

an_lab <- c(no_correction = "All IS", no_interrupting_IS = "Interrupting IS\nremoved",
            `lineage_ANI99.9` = "One count per\ninsertion, 99.9%\nANI groups",
            `lineage_ANI99.99` = "One count per\ninsertion, 99.99%\nANI groups")
st_lab <- c(all = "Chr 1+2", chr1 = "Chr 1", chr2 = "Chr 2")

d <- d %>% mutate(analysis_f = factor(an_lab[analysis], levels = an_lab[an_lv]),
                  stratum_f = factor(st_lab[stratum], levels = st_lab[st_lv]))
write_tsv(d %>% mutate(analysis_f = as.character(analysis_f), stratum_f = as.character(stratum_f)),
          file.path(DATA, "figS1_junction_tests_plotted.tsv"))

facet_lab <- d %>% filter(stratum == "all") %>%
  transmute(analysis_f, txt = paste0(prettyNum(n_units, big.mark = ","), " events"))

pa <- ggplot(d, aes(stratum_f)) +
  geom_col(aes(y = observed, fill = "Observed"), width = 0.6) +
  geom_linerange(aes(ymin = `expected_2.5pct`, ymax = `expected_97.5pct`, colour = "Random placement"), linewidth = 0.7) +
  geom_point(aes(y = expected_mean, colour = "Random placement"), shape = 18, size = 3.2) +
  geom_text(data = facet_lab, aes(x = Inf, y = Inf, label = txt), inherit.aes = FALSE,
            hjust = 1.05, vjust = 1.6, size = 3) +
  facet_wrap(~analysis_f, nrow = 1) +
  scale_fill_manual(values = c(Observed = COL[["blue"]])) +
  scale_colour_manual(values = c(`Random placement` = COL[["orange"]])) +
  scale_y_continuous(limits = c(0, 1), labels = function(x) paste0(100 * x, "%"), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Insertion events inside an RGP") +
  theme_v7(10) + theme(legend.position = "bottom", strip.text = element_text(size = 8),
                       axis.text.x = element_text(size = 8.5))

lv <- levels(d$analysis_f)
off <- c(`Chr 1+2` = 0.25, `Chr 1` = 0, `Chr 2` = -0.25)
dd <- d %>% mutate(yidx = length(lv) + 1 - as.integer(analysis_f),
                   ypos = yidx + off[as.character(stratum_f)],
                   lab = sprintf("%.2f", observed_over_expected),
                   stratum_f = factor(as.character(stratum_f), levels = names(off)))
d_all <- dd %>% filter(stratum == "all")

pb <- ggplot(dd, aes(observed_over_expected, ypos)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.5) +
  geom_segment(aes(x = 1, xend = observed_over_expected, yend = ypos, colour = stratum_f), linewidth = 0.5, alpha = 0.5) +
  geom_point(aes(colour = stratum_f, shape = stratum_f, size = stratum_f)) +
  geom_text(aes(label = lab, colour = stratum_f), hjust = -0.6, size = 3, show.legend = FALSE) +
  scale_colour_manual(values = c(`Chr 1+2` = COL[["blue"]], `Chr 1` = COL[["gold"]], `Chr 2` = COL[["orange"]])) +
  scale_shape_manual(values = c(`Chr 1+2` = 16, `Chr 1` = 17, `Chr 2` = 15)) +
  scale_size_manual(values = c(`Chr 1+2` = 3.6, `Chr 1` = 2.8, `Chr 2` = 2.8)) +
  scale_y_continuous(breaks = rev(seq_along(lv)), labels = lv, limits = c(0.5, length(lv) + 0.5), expand = expansion(0)) +
  scale_x_continuous(limits = c(0, 6), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Observed / random (1 = no excess inside RGPs)", y = NULL) +
  theme_v7(10) + theme(legend.position = "bottom")

print(d %>% select(analysis, stratum, n_units, observed, expected_mean, `expected_2.5pct`, `expected_97.5pct`, observed_over_expected))
cat("CHECK analyses:", length(an_lv), " strata:", length(st_lv), " rows:", nrow(d), "\n")
cat("CHECK ratios (chr1+2):", paste(round(d_all$observed_over_expected, 2), collapse = " "), "\n")

save_composite("Supplementary_Figure_1_junction_tests", list(pa, pb), c(3.1, 3.2), c("(a)", "(b)"), 7.2, 7.1)
