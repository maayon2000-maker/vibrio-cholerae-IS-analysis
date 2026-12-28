args <- commandArgs(trailingOnly = TRUE)
source(file.path(args[1], "R_scripts", "v7_common.R"))
mock <- Sys.getenv("V7_MOCK") == "1"

prof <- read_tsv(file.path(proj, "motif_oriented_uniquewin_profile.tsv"), show_col_types = FALSE, progress = FALSE)
stopifnot(all(c("family", "n_sites", "position", "pA", "pC", "pG", "pT", "bits_obs", "bits_null_mean") %in% names(prof)))
prof$side <- substr(prof$position, 1, 1)
prof$k <- as.integer(substring(prof$position, 2))
stopifnot(all(prof$side %in% c("L", "R")), all(prof$k %in% 1:10))
prof$x <- ifelse(prof$side == "L", -prof$k, prof$k)
cnt <- prof %>% count(family)
stopifnot(all(cnt$n == 20))
psum <- abs(prof$pA + prof$pC + prof$pG + prof$pT - 1)
stopifnot(all(psum < 0.001))

win <- prof %>% filter(k <= 4) %>% group_by(family) %>%
  summarise(n_sites = first(n_sites), obs = sum(bits_obs), nul = sum(bits_null_mean), .groups = "drop")
ref <- tibble(family = c("IS481", "IS200/IS605", "IS4", "IS6", "IS3", "IS5", "ISAS1"),
              ref = c(2.458, 0.864, 0.788, 0.918, 0.313, 0.183, 0.467))
cmp <- win %>% left_join(ref, by = "family") %>% mutate(match = !is.na(ref) & abs(obs - ref) < 0.001)
print(as.data.frame(cmp))
if (!mock) stopifnot(all(cmp$match))

win <- win %>% arrange(desc(obs))
win$lab <- paste0(win$family, " (", win$n_sites, " sites)")
win$lab_f <- factor(win$lab, levels = win$lab)
prof <- prof %>% left_join(win %>% select(family, lab_f), by = "family")
write_tsv(prof %>% select(family, n_sites, position, x, pA, pC, pG, pT, bits_obs, bits_null_mean), file.path(DATA, "fig5a_profile_by_position.tsv"))
write_tsv(win %>% select(family, n_sites, obs, nul), file.path(DATA, "fig5b_window_sums.tsv"))
message("CHECK families plotted: ", paste(win$family, collapse = ", "))

pa <- ggplot(prof, aes(x = x)) +
  annotate("rect", xmin = -4.5, xmax = -0.5, ymin = -Inf, ymax = Inf, fill = COL["gold"], alpha = 0.15) +
  annotate("rect", xmin = 0.5, xmax = 4.5, ymin = -Inf, ymax = Inf, fill = COL["gold"], alpha = 0.15) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  geom_col(aes(y = bits_obs, fill = "Observed"), width = 0.8) +
  geom_segment(aes(x = x - 0.4, xend = x + 0.4, y = bits_null_mean, yend = bits_null_mean, colour = "Random expectation (mean)"), linewidth = 0.6) +
  scale_fill_manual(values = c("Observed" = unname(COL["blue"]))) +
  scale_colour_manual(values = c("Random expectation (mean)" = unname(COL["orange"]))) +
  scale_x_continuous(breaks = c(-10, -5, -1, 1, 5, 10), labels = c("L10", "L5", "L1", "R1", "R5", "R10")) +
  facet_wrap(~lab_f, ncol = 2) +
  labs(x = "Position relative to the insertion point", y = "Information (bits)", fill = NULL, colour = NULL) +
  theme_v7(9) + theme(legend.position = "top", strip.text = element_text(hjust = 0, face = "bold"))

pb <- ggplot(win, aes(y = lab_f)) +
  geom_col(aes(x = obs, fill = "Observed"), width = 0.6) +
  geom_point(aes(x = nul, colour = "Random expectation (mean)"), shape = 18, size = 3.5) +
  geom_text(aes(x = max(obs) * 1.04, label = sprintf("%.2f", obs)), hjust = 0, size = 3) +
  scale_fill_manual(values = c("Observed" = unname(COL["blue"]))) +
  scale_colour_manual(values = c("Random expectation (mean)" = unname(COL["orange"]))) +
  scale_y_discrete(limits = rev(levels(win$lab_f))) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = "Information in the 4 + 4 positions nearest the insertion point (bits)", y = NULL, fill = NULL, colour = NULL) +
  theme_v7(10) + theme(legend.position = "top")

save_composite("Figure_5_target_sites", list(pa, pb), c(5.4, 2.6), c("(a)", "(b)"), 7.2, 8.4)
