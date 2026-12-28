args <- commandArgs(trailingOnly = TRUE)
source(file.path(args[1], "R_scripts", "v7_common.R"))
mock <- Sys.getenv("V7_MOCK") == "1"

tal <- read_tsv(file.path(proj, "island_marker_tally_v2.tsv"), show_col_types = FALSE, progress = FALSE, guess_max = 100000)
stopifnot(all(c("region", "size_bp", "markers", "n_IS") %in% names(tal)))
tal$n_IS <- as.numeric(tal$n_IS)
stopifnot(all(tal$size_bp > 0))
message("CHECK islands: ", nrow(tal), " (earlier summary: 4084); IS in islands: ", sum(tal$n_IS), " (old tally had 2138 before the wrapped islands were fixed)")

type_levels <- c("TCP / VPI-1 type", "CTX phage", "sialic acid genes", "LPS / O-antigen / capsule", "integron integrase",
                 "toxin-antitoxin rich (5 or more genes)", "none")
short <- c("TCP / VPI-1 type" = "TCP / VPI-1 type", "CTX phage" = "CTX phage", "sialic acid genes" = "Sialic acid genes",
           "LPS / O-antigen / capsule" = "LPS / O-antigen / capsule", "integron integrase" = "Integron integrase",
           "toxin-antitoxin rich (5 or more genes)" = "Toxin-antitoxin rich", "none" = "No marker")

long <- tal %>% mutate(mk = strsplit(markers, ";")) %>% unnest(mk) %>% mutate(mk = trimws(mk))
stopifnot(all(long$mk %in% type_levels))

summ <- long %>% group_by(mk) %>%
  summarise(islands = n(), with_IS = sum(n_IS > 0), kb = sum(size_bp) / 1000, median_kb = median(size_bp) / 1000,
            IS = sum(n_IS), per100kb = sum(n_IS) / sum(size_bp) * 1e5, .groups = "drop")

boot_ci <- function(sz, is, B = 2000) {
  set.seed(1)
  n <- length(sz)
  d <- replicate(B, { i <- sample.int(n, n, replace = TRUE); sum(is[i]) / sum(sz[i]) * 1e5 })
  quantile(d, c(0.025, 0.975))
}
ci <- bind_rows(lapply(type_levels, function(m) {
  x <- long %>% filter(mk == m)
  q <- boot_ci(x$size_bp, x$n_IS)
  tibble(mk = m, lo = q[[1]], hi = q[[2]])
}))
summ <- summ %>% left_join(ci, by = "mk")

expd <- tibble(mk = type_levels, islands_exp = c(114, 147, 162, 186, 10, 169, 3323), IS_exp = c(23, 108, 200, 160, 57, 715, NA),
               kb_exp = c(6255, 2930, 8899, 7217, 1277, 20308, NA))
cmp <- summ %>% left_join(expd, by = "mk") %>%
  mutate(match = islands == islands_exp & (is.na(IS_exp) | IS == IS_exp) & (is.na(kb_exp) | abs(kb - kb_exp) < 1))
print(as.data.frame(cmp %>% select(mk, islands, islands_exp, IS, IS_exp, kb, kb_exp, per100kb, median_kb, match)))
if (!mock) stopifnot(all(cmp$match))
added <- sum(tal$n_IS) - 2138
none_IS <- summ$IS[summ$mk == "none"]
message("CHECK IS added by the wrapped-island fix: ", added, "; no-marker IS = 906 + ", added, " = ", 906 + added, " (found ", none_IS, ")")
if (!mock) stopifnot(none_IS == 906 + added)

allrate <- sum(tal$n_IS) / sum(tal$size_bp) * 1e5
message("CHECK all islands together: ", round(allrate, 2), " IS per 100 kb")

summ$lab <- paste0(short[summ$mk], "\n", format(summ$islands, big.mark = ","), " islands")
summ <- summ %>% arrange(per100kb)
summ$lab_f <- factor(summ$lab, levels = summ$lab)
summ$kind <- ifelse(summ$mk == "none", "No marker", "Marker island")
write_tsv(summ %>% select(mk, islands, with_IS, kb, median_kb, IS, per100kb, lo, hi), file.path(DATA, "fig4a_density_by_marker_v2.tsv"))

pa <- ggplot(summ, aes(y = lab_f)) +
  geom_vline(xintercept = allrate, linetype = "dashed", colour = "grey30", linewidth = 0.4) +
  geom_text(data = summ[nrow(summ), ], aes(x = allrate, y = lab_f, label = sprintf("all islands: %.2f", allrate)), nudge_y = 0.55, hjust = -0.05, size = 2.8, inherit.aes = FALSE) +
  geom_col(aes(x = per100kb, fill = kind), width = 0.65) +
  geom_segment(aes(x = lo, xend = hi, y = lab_f, yend = lab_f), linewidth = 0.5, colour = "black") +
  geom_text(aes(x = max(hi) + 0.2, label = sprintf("%.2f", per100kb)), hjust = 0, size = 3) +
  scale_fill_manual(values = c("Marker island" = unname(COL["blue"]), "No marker" = "grey65")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.1))) +
  scale_y_discrete(limits = levels(summ$lab_f), expand = expansion(add = c(0.6, 1.1))) +
  labs(x = "IS per 100 kb of island sequence", y = NULL) +
  theme_v7(10) + theme(legend.position = "top")

asg <- read_tsv(file.path(proj, "island_IS_assignment_v2.tsv"), show_col_types = FALSE, progress = FALSE, guess_max = 100000)
per_island <- asg %>% count(region, name = "n_found")
chk2 <- tal %>% select(region, n_IS) %>% left_join(per_island, by = "region") %>% mutate(n_found = ifelse(is.na(n_found), 0, n_found))
nbad <- sum(chk2$n_IS != chk2$n_found)
message("CHECK islands whose IS count differs between tally and assignment table: ", nbad)
stopifnot(nbad == 0)

fb0 <- asg %>% select(region, family) %>%
  inner_join(long %>% select(region, mk), by = "region", relationship = "many-to-many") %>%
  count(mk, family, name = "n") %>%
  group_by(mk) %>% mutate(total = sum(n), share = n / total) %>% ungroup()
tot_chk <- fb0 %>% distinct(mk, total) %>% left_join(summ %>% select(mk, IS), by = "mk")
stopifnot(all(tot_chk$total == tot_chk$IS))

overall <- asg %>% count(family, sort = TRUE)
maxshare <- fb0 %>% group_by(family) %>% summarise(ms = max(share), .groups = "drop")
shown <- overall %>% left_join(maxshare, by = "family") %>% filter(ms >= 0.15) %>% slice_head(n = 9) %>% pull(family)
message("CHECK families shown in panel (b): ", paste(shown, collapse = ", "))
fam_levels <- c(shown, "Other families")
pal <- c("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#D55E00", "#56B4E9", "#F0E442", "#882255", "#332288")
fam_cols <- setNames(c(pal[seq_along(shown)], "#999999"), fam_levels)

fb <- fb0 %>% mutate(fam = ifelse(family %in% shown, family, "Other families")) %>%
  group_by(mk, fam, total) %>% summarise(n = sum(n), .groups = "drop") %>%
  mutate(share = n / total) %>%
  left_join(summ %>% select(mk, lab_f), by = "mk")
fb$fam <- factor(fb$fam, levels = rev(fam_levels))
write_tsv(fb %>% select(mk, fam, n, total, share), file.path(DATA, "fig4b_family_by_marker_v2.tsv"))
message("CHECK IS per marker type in panel (b): ", paste(unique(paste0(fb$mk, "=", fb$total)), collapse = "; "))
tot <- fb %>% distinct(mk, total, lab_f)

pb <- ggplot(fb, aes(y = lab_f)) +
  geom_col(aes(x = share, fill = fam), width = 0.65, colour = "white", linewidth = 0.2) +
  geom_text(data = tot, aes(x = 1.02, label = paste0("n = ", total)), hjust = 0, size = 3) +
  scale_fill_manual(values = fam_cols, breaks = fam_levels) +
  scale_x_continuous(limits = c(0, 1.16), breaks = c(0, 0.25, 0.5, 0.75, 1), labels = c("0%", "25%", "50%", "75%", "100%")) +
  scale_y_discrete(limits = levels(summ$lab_f)) +
  guides(fill = guide_legend(nrow = 2)) +
  labs(x = "Share of IS in the islands of each type", y = NULL) +
  theme_v7(10) + theme(legend.position = "top", legend.text = element_text(size = 8))

save_composite("Figure_4_island_types_v2b", list(pa, pb), c(3.0, 3.4), c("(a)", "(b)"), 7.2, 6.6)
