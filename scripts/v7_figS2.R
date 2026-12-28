args <- commandArgs(trailingOnly = TRUE)
source(file.path(args[1], "R_scripts", "v7_common.R"))

pt <- file.path(proj, "rearrangement_junctions.tsv")
px <- file.path(proj, "rearrangement_junctions.txt")
if (!file.exists(pt) || !file.exists(px)) stop("missing rearrangement_junctions.tsv or .txt")
j <- read_tsv(pt, show_col_types = FALSE, progress = FALSE)
txt <- readLines(px)

need <- c("group", "genome", "gap_bp", "IS_in_gap", "rRNA_in_gap", "genomes_with_junction", "group_size")
stopifnot(all(need %in% names(j)))
j <- j %>% mutate(IS_in_gap = as.logical(IS_in_gap), rRNA_in_gap = as.logical(rRNA_in_gap))
stopifnot(!any(is.na(j$IS_in_gap)), !any(is.na(j$rRNA_in_gap)))

N_EV <- 26
stopifnot(nrow(j) == N_EV, sum(j$IS_in_gap) == 7, sum(j$rRNA_in_gap) == 20)
gs <- j %>% group_by(group) %>% summarise(n_sizes = n_distinct(group_size), .groups = "drop")
stopifnot(all(gs$n_sizes == 1))

parse_line <- function(prefix) {
  l <- grep(prefix, txt, fixed = TRUE, value = TRUE)
  stopifnot(length(l) == 1)
  m <- regmatches(l, regexec("events\\s+([0-9]+)\\s+observed\\s+([0-9]+)\\s+\\(\\s*([0-9.]+)%\\)\\s+expected\\s+([0-9.]+)\\s+\\(\\s*([0-9.]+)%\\)\\s+ratio\\s+([0-9.]+)", l))[[1]]
  stopifnot(length(m) == 7)
  tibble(events = as.integer(m[2]), obs = as.integer(m[3]), obs_pct = as.numeric(m[4]),
         exp = as.numeric(m[5]), exp_pct = as.numeric(m[6]), ratio = as.numeric(m[7]))
}
li <- parse_line("collapsed events: IS in gap")
lr <- parse_line("collapsed events: rRNA in gap")
stopifnot(li$events == N_EV, lr$events == N_EV, li$obs == sum(j$IS_in_gap), lr$obs == sum(j$rRNA_in_gap))

cmp <- bind_rows(li %>% mutate(what = "IS in the gap"), lr %>% mutate(what = "rRNA in the gap")) %>%
  mutate(obs_share = obs / events, exp_share = exp_pct / 100,
         what = factor(what, levels = rev(c("IS in the gap", "rRNA in the gap"))),
         txt = sprintf("%d of %d events\nrandom expectation %.1f (ratio %.2f)", obs, events, exp, ratio))
write_tsv(cmp %>% mutate(what = as.character(what)), file.path(DATA, "figS2a_observed_vs_random.tsv"))

pa <- ggplot(cmp, aes(y = what)) +
  geom_col(aes(x = obs_share), fill = COL[["blue"]], width = 0.55) +
  geom_point(aes(x = exp_share), shape = 18, size = 4, colour = COL[["orange"]]) +
  geom_text(aes(x = obs_share, label = txt), hjust = 0, nudge_x = 0.015, size = 3, lineheight = 0.95) +
  scale_x_continuous(limits = c(0, 1.5), breaks = seq(0, 1, 0.25), labels = function(x) paste0(100 * x, "%"),
                     expand = expansion(mult = c(0, 0))) +
  labs(x = "Share of collapsed junction events", y = NULL) +
  theme_v7(10)

cat_of <- function(i, r) ifelse(i & r, "both", ifelse(i, "IS only", ifelse(r, "rRNA only", "neither")))
j <- j %>% mutate(cat = cat_of(IS_in_gap, rRNA_in_gap))
tab <- table(factor(j$cat, levels = c("rRNA only", "IS only", "both", "neither")))
cat("CHECK gap content:", paste(names(tab), tab, collapse = "; "), "\n")

cat_lv <- c("rRNA only", "IS only", "both")
stopifnot(sum(tab[cat_lv]) == N_EV)
cat_lab <- setNames(sprintf("%s (%d)", c("rRNA in the gap only", "IS in the gap only", "IS and rRNA in the gap"), as.integer(tab[cat_lv])), cat_lv)
cat_col <- c(`rRNA only` = COL[["orange"]], `IS only` = COL[["blue"]], both = COL[["gold"]])

grp <- j %>% group_by(group) %>% summarise(n_events = n(), group_size = first(group_size), .groups = "drop") %>%
  arrange(desc(group_size), group) %>%
  mutate(glab = sprintf("99.9%% ANI group %s\n(%d genomes, %d events)", group, group_size, n_events))
j <- j %>% left_join(grp %>% select(group, glab), by = "group") %>%
  mutate(glab = factor(glab, levels = grp$glab), cat = factor(cat, levels = cat_lv)) %>%
  arrange(glab, gap_bp) %>% group_by(glab) %>% mutate(row = row_number()) %>% ungroup()

write_tsv(j %>% mutate(glab = as.character(glab), cat = as.character(cat)), file.path(DATA, "figS2b_junction_events.tsv"))

bins <- j %>% mutate(bin = cut(gap_bp, c(0, 1000, 5000, 20000, Inf), right = FALSE,
                               labels = c("0-1000", "1000-5000", "5000-20000", "20000-up"))) %>%
  group_by(bin, .drop = FALSE) %>% summarise(events = n(), with_IS = sum(IS_in_gap), .groups = "drop")
print(as.data.frame(bins))

pb <- ggplot(j, aes(gap_bp, row, colour = cat)) +
  geom_vline(xintercept = c(5000, 20000), linetype = "dashed", linewidth = 0.4, colour = "grey50") +
  geom_point(aes(size = genomes_with_junction), alpha = 0.9) +
  facet_grid(glab ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_x_log10(breaks = c(5000, 10000, 20000, 50000), labels = c("5 kb", "10 kb", "20 kb", "50 kb"),
                expand = expansion(mult = c(0.05, 0.08))) +
  scale_y_continuous(breaks = NULL, expand = expansion(add = 0.8)) +
  scale_colour_manual(values = cat_col, labels = cat_lab) +
  scale_size_area(max_size = 5, breaks = function(x) { b <- pretty(x); b[b == round(b)] }) +
  guides(colour = guide_legend(order = 1, nrow = 2, title = "Gap contains", override.aes = list(size = 3)),
         size = guide_legend(order = 2, nrow = 1, title = "Genomes with the junction")) +
  labs(x = "Gap between the two neighbouring core genes (log scale)", y = NULL) +
  theme_v7(9) + theme(legend.position = "bottom", legend.box = "vertical", legend.title = element_text(size = 8),
                      strip.placement = "outside", strip.text.y.left = element_text(angle = 0, size = 7.5, hjust = 1),
                      panel.spacing.y = unit(2, "mm"))

cat("CHECK events:", nrow(j), " groups:", nrow(grp), " IS in gap:", sum(j$IS_in_gap), " rRNA in gap:", sum(j$rRNA_in_gap), "\n")
save_composite("Supplementary_Figure_2_rearrangement_junctions", list(pa, pb), c(1.7, 5.3), c("(a)", "(b)"), 7.2, 7.4)
