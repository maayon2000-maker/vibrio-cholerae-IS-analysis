args <- commandArgs(trailingOnly = TRUE)
source(file.path(args[1], "R_scripts", "v7_common.R"))

DUP <- "GCF_900205735.1"
rdp <- function(f) {
  p <- file.path(proj, f)
  if (!file.exists(p)) stop("missing file: ", f)
  read_tsv(p, show_col_types = FALSE, progress = FALSE)
}
fl   <- rdp("interrupt_flags_v3.tsv")
ii   <- rdp("is_interrupt.tsv")
clu  <- read_csv(file.path(proj, "vibrio_ANI_clusters.csv"), show_col_types = FALSE, progress = FALSE)
fam3 <- rdp(file.path("figure_data_v4", "fig5_interrupted_families_lineage_v3.tsv"))

need <- c("genome", "is_id", "IS_family", "gene_family", "sign")
stopifnot(all(need %in% names(fl)))
fl <- fl %>% mutate(set_aside = grepl("^1 ", sign))

iit <- ii %>% filter(genome != DUP, status %in% c("spanning_protein_hit", "no_spanning_hit"))
stopifnot(nrow(iit) == 4334)
stopifnot(sum(iit$status == "spanning_protein_hit") == 297, nrow(fl) == 297, !any(fl$genome == DUP))
stopifnot(all(fl$is_id %in% iit$is_id[iit$status == "spanning_protein_hit"]))
stopifnot(sum(fl$set_aside) == 44, sum(!fl$set_aside) == 253)

N_GROUPS_999 <- n_distinct(clu[["cluster_ANI99.9"]])
N_GROUPS_9999 <- n_distinct(clu[["cluster_ANI99.99"]])
stopifnot(nrow(clu) == 182 || nrow(clu) == 181, N_GROUPS_999 == 76, N_GROUPS_9999 == 112)

wilson <- function(x, n, z = 1.96) {
  p <- x / n
  d <- 1 + z^2 / n
  ctr <- (p + z^2 / (2 * n)) / d
  hw <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d
  list(lo = pmax(0, ctr - hw), hi = pmin(1, ctr + hw))
}

tested <- iit %>% count(family, name = "n_tested")
span_all <- fl %>% count(IS_family, name = "n_all")
span_cnt <- fl %>% filter(!set_aside) %>% count(IS_family, name = "n_counted")
ia <- tested %>% left_join(span_all, by = c("family" = "IS_family")) %>%
  left_join(span_cnt, by = c("family" = "IS_family")) %>%
  mutate(n_all = coalesce(n_all, 0L), n_counted = coalesce(n_counted, 0L),
         share = n_counted / n_tested, share_all = n_all / n_tested,
         lo = wilson(n_counted, n_tested)$lo, hi = wilson(n_counted, n_tested)$hi)
stopifnot(sum(ia$n_tested) == 4334, sum(ia$n_all) == 297, sum(ia$n_counted) == 253)
chk <- function(f, k, n) stopifnot(ia$n_counted[ia$family == f] == k, ia$n_tested[ia$family == f] == n)
chk("IS3", 161, 1113); chk("IS256", 6, 118); chk("IS5", 33, 677); chk("IS4", 15, 524); chk("IS91", 15, 71)
write_tsv(ia %>% arrange(desc(share)), file.path(DATA, "fig6a_interruption_by_family_filtered.tsv"))

MIN_N <- 20
hid <- ia %>% filter(n_tested < MIN_N)
cat("CHECK families not shown (fewer than", MIN_N, "tested):", paste(hid$family, collapse = ", "),
    " IS:", sum(hid$n_tested), " counted:", sum(hid$n_counted), "\n")
shw <- ia %>% filter(n_tested >= MIN_N) %>% arrange(share, n_tested) %>%
  mutate(family = factor(family, levels = family),
         lab = paste0(n_counted, "/", prettyNum(n_tested, big.mark = ",")))
overall <- 253 / 4334
ntop <- nrow(shw)
LABX <- 0.34

long_a <- bind_rows(
  shw %>% transmute(family, x = share, kind = "Counted interruptions"),
  shw %>% transmute(family, x = share_all, kind = "Before setting aside IS-embedded hits")
) %>% mutate(kind = factor(kind, levels = c("Counted interruptions", "Before setting aside IS-embedded hits")))

pa <- ggplot() +
  geom_vline(xintercept = overall, linetype = "dashed", linewidth = 0.5) +
  geom_linerange(data = shw, aes(y = family, xmin = lo, xmax = hi), orientation = "y", colour = COL[["blue"]], linewidth = 0.6) +
  geom_point(data = long_a, aes(x, family, shape = kind, colour = kind, size = kind)) +
  geom_text(data = shw, aes(x = LABX, y = family, label = lab), hjust = 0, size = 3) +
  annotate("text", x = overall + 0.006, y = ntop + 0.85, label = sprintf("all tested IS: %.1f%%", 100 * overall), hjust = 0, size = 3.1) +
  annotate("text", x = LABX, y = ntop + 0.85, label = "counted / tested", hjust = 0, size = 3.1, fontface = "bold") +
  scale_shape_manual(values = c(16, 1)) +
  scale_colour_manual(values = c(COL[["blue"]], "grey40")) +
  scale_size_manual(values = c(2.6, 2.6)) +
  scale_x_continuous(limits = c(0, 0.46), breaks = seq(0, 0.3, 0.1), labels = function(x) paste0(100 * x, "%"),
                     expand = expansion(mult = c(0.01, 0))) +
  scale_y_discrete(expand = expansion(add = c(0.6, 1.4))) +
  guides(shape = guide_legend(nrow = 1), colour = guide_legend(nrow = 1), size = guide_legend(nrow = 1)) +
  labs(shape = NULL, colour = NULL, size = NULL) +
  labs(x = "Share of tested IS whose junction is spanned by a protein alignment", y = NULL) +
  theme_v7(10) + theme(legend.position = "bottom", legend.text = element_text(size = 8))

cl <- clu %>% transmute(genome, g999 = .data[["cluster_ANI99.9"]], g9999 = .data[["cluster_ANI99.99"]])
cnt <- fl %>% filter(!set_aside) %>% left_join(cl, by = "genome")
stopifnot(!any(is.na(cnt$g999)))
gsum <- cnt %>% group_by(gene_family) %>%
  summarise(n_IS = n(), n_genomes = n_distinct(genome), g999 = n_distinct(g999), g9999 = n_distinct(g9999), .groups = "drop") %>%
  left_join(fam3 %>% select(gene_family, partition, product), by = "gene_family")
stopifnot(!any(is.na(gsum$partition)))
TOP_MIN <- 3
gtop <- gsum %>% filter(n_IS >= TOP_MIN) %>% arrange(desc(n_IS), desc(g999), gene_family)
stopifnot(nrow(gtop) == 9, gtop$n_IS[1] == 86, gtop$n_genomes[1] == 84, gtop$g999[1] == 7, gtop$g9999[1] == 30)
stopifnot(gtop$n_IS[2] == 15, gtop$g999[2] == 4, gtop$g9999[2] == 9)
write_tsv(gsum %>% arrange(desc(n_IS), desc(g999), gene_family), file.path(DATA, "fig6b_gene_families_filtered_full_names.tsv"))

trunc_txt <- function(x, n = 40) ifelse(nchar(x) > n, paste0(substr(x, 1, n - 3), "..."), x)
gtop <- gtop %>% mutate(lab = paste0(trunc_txt(product), "\n", gene_family),
                        partition = factor(partition, levels = c("persistent", "shell", "cloud")))
gtop <- gtop %>% mutate(lab = factor(lab, levels = rev(lab)))
cat("CHECK gene families shown:", nrow(gtop), " IS in them:", sum(gtop$n_IS), " of 253 counted\n")

M1 <- "IS copies\n(genomes)"
M2 <- sprintf("99.9%% ANI groups\n(of %d)", N_GROUPS_999)
M3 <- sprintf("99.99%% ANI groups\n(of %d)", N_GROUPS_9999)
long <- bind_rows(
  gtop %>% transmute(lab, partition, measure = M1, value = n_IS, txt = paste0(n_IS, " (", n_genomes, ")")),
  gtop %>% transmute(lab, partition, measure = M2, value = g999, txt = as.character(g999)),
  gtop %>% transmute(lab, partition, measure = M3, value = g9999, txt = as.character(g9999))
) %>% mutate(measure = factor(measure, levels = c(M1, M2, M3)))
write_tsv(long %>% mutate(lab = as.character(lab), partition = as.character(partition), measure = as.character(measure)),
          file.path(DATA, "fig6b_plotted_filtered.tsv"))

pcol <- c(persistent = COL[["blue"]], shell = COL[["sky"]], cloud = COL[["orange"]])
plab <- c(persistent = "Persistent", shell = "Shell", cloud = "Cloud")

pb <- ggplot(long, aes(value, lab, fill = partition)) +
  geom_col(width = 0.72) +
  geom_text(aes(label = txt), hjust = -0.2, size = 3) +
  facet_wrap(~measure, nrow = 1, scales = "free_x") +
  scale_fill_manual(values = pcol, labels = plab) +
  scale_x_continuous(breaks = function(l) { b <- pretty(l, n = 3); b[b == round(b)] }, expand = expansion(mult = c(0, 0.7))) +
  labs(x = NULL, y = NULL) +
  theme_v7(9) + theme(legend.position = "bottom", axis.text.y = element_text(size = 7.5, lineheight = 0.9),
                      strip.text = element_text(size = 8))

cat("CHECK IS tested:", nrow(iit), " spanned:", 297, " set aside:", 44, " counted:", 253, "\n")
print(shw %>% select(family, n_counted, n_all, n_tested, share, share_all) %>% mutate(across(c(share, share_all), ~ round(.x, 3))))
print(gtop %>% select(gene_family, partition, n_IS, n_genomes, g999, g9999))

save_composite("Figure_6_interruption", list(pa, pb), c(3.7, 4.3), c("(a)", "(b)"), 7.2, 8.4)
