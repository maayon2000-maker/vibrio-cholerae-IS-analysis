args <- commandArgs(trailingOnly = TRUE)
source(file.path(args[1], "R_scripts", "v7_common.R"))

D4 <- file.path(proj, "figure_data_v4")
rd <- function(f) {
  p <- file.path(D4, f)
  if (!file.exists(p)) stop("missing table: ", f)
  read_tsv(p, show_col_types = FALSE, progress = FALSE)
}

fam  <- rd("fig1_is_per_genome_family.tsv")
chrt <- rd("fig1b_is_per_genome_chromosome.tsv")
rgp  <- rd("fig3_rgp_status.tsv")
base <- rd("fig3_rgp_baseline.tsv")
meta <- rd("genome_meta.tsv")

FOUR <- c("GCF_000969235.1", "GCF_000969265.1", "GCF_003574155.1", "GCF_055389885.1")
N_GEN <- 181
N_IS <- 3298

fam  <- fam  %>% filter(set == "main_set")
chrm <- chrt %>% filter(set == "main_set")
rgpm <- rgp  %>% filter(set == "main_set")
chr_sens <- chrt %>% filter(set == "sens_set")

stopifnot(nrow(meta) == N_GEN)
stopifnot(length(unique(fam$genome)) == N_GEN, setequal(unique(fam$genome), meta$genome))
stopifnot(sum(fam$n_IS) == N_IS, sum(chrm$n_IS) == N_IS, sum(rgpm$n_IS) == N_IS)

g_fam <- fam %>% group_by(genome) %>% summarise(n = sum(n_IS))
g_chr <- chrm %>% group_by(genome) %>% summarise(n = sum(n_IS))
stopifnot(all(g_fam$n == g_chr$n[match(g_fam$genome, g_chr$genome)]))

per_contig_chr <- chrm %>% group_by(contig_rank) %>% summarise(n = sum(n_IS))
per_contig_rgp <- rgpm %>% group_by(contig_rank) %>% summarise(n = sum(n_IS))
stopifnot(all(per_contig_chr$n[order(per_contig_chr$contig_rank)] == per_contig_rgp$n[order(per_contig_rgp$contig_rank)]))
fam_chr <- fam %>% group_by(family) %>% summarise(n = sum(n_IS))
fam_rgp <- rgpm %>% group_by(family) %>% summarise(n = sum(n_IS))
stopifnot(all(fam_chr$n == fam_rgp$n[match(fam_chr$family, fam_rgp$family)]))

no_chr2_sens <- setdiff(meta$genome, chr_sens$genome[chr_sens$contig_rank == "chr2"])
stopifnot(setequal(no_chr2_sens, FOUR))
stopifnot(setequal(unique(chr_sens$genome[chr_sens$contig_rank == "chr1"]), meta$genome))

genomes_chr1 <- meta$genome
genomes_chr2 <- setdiff(meta$genome, FOUR)
genomes_oth  <- unique(chrm$genome[chrm$contig_rank == "other"])

per_genome <- function(rank, genomes) {
  x <- chrm %>% filter(contig_rank == rank)
  tibble(genome = genomes) %>%
    left_join(x %>% select(genome, n_IS), by = "genome") %>%
    mutate(n_IS = ifelse(is.na(n_IS), 0L, n_IS))
}
pg1 <- per_genome("chr1", genomes_chr1)
pg2 <- per_genome("chr2", genomes_chr2)
pgo <- per_genome("other", genomes_oth)
stopifnot(sum(pg1$n_IS) == per_contig_chr$n[per_contig_chr$contig_rank == "chr1"])
stopifnot(sum(pg2$n_IS) == per_contig_chr$n[per_contig_chr$contig_rank == "chr2"])
stopifnot(sum(pgo$n_IS) == per_contig_chr$n[per_contig_chr$contig_rank == "other"])

lab1 <- sprintf("Chromosome 1\n(%d genomes)", nrow(pg1))
lab2 <- sprintf("Chromosome 2\n(%d genomes)", nrow(pg2))
labo <- sprintf("Other contigs\n(%d genomes with IS)", nrow(pgo))
lvl <- c(lab1, lab2, labo)

hist_df <- bind_rows(
  pg1 %>% mutate(panel = lab1, contig = "chr1"),
  pg2 %>% mutate(panel = lab2, contig = "chr2"),
  pgo %>% mutate(panel = labo, contig = "other")
) %>%
  group_by(panel, contig, n_IS) %>% summarise(n_genomes = n(), .groups = "drop") %>%
  mutate(panel = factor(panel, levels = lvl))

med_df <- bind_rows(
  tibble(panel = lab1, med = median(pg1$n_IS), mx = max(pg1$n_IS)),
  tibble(panel = lab2, med = median(pg2$n_IS), mx = max(pg2$n_IS)),
  tibble(panel = labo, med = median(pgo$n_IS), mx = max(pgo$n_IS))
) %>% mutate(panel = factor(panel, levels = lvl),
             txt = paste0("median ", med, ", max ", mx))

write_tsv(hist_df, file.path(DATA, "fig2a_is_per_genome_hist.tsv"))
write_tsv(med_df, file.path(DATA, "fig2a_is_per_genome_median.tsv"))

pa <- ggplot(hist_df, aes(n_IS, n_genomes, fill = contig)) +
  geom_col(width = 0.85) +
  geom_text(data = med_df, aes(x = Inf, y = Inf, label = txt), inherit.aes = FALSE,
            hjust = 1.05, vjust = 1.6, size = 3.1) +
  facet_wrap(~panel, nrow = 1, scales = "free") +
  scale_fill_manual(values = c(chr1 = COL[["blue"]], chr2 = COL[["sky"]], other = COL[["grey"]]), guide = "none") +
  scale_x_continuous(breaks = function(l) { b <- pretty(l); b[b == round(b)] }) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = "IS per genome (main set)", y = "Genomes") +
  theme_v7(10) + theme(strip.text = element_text(size = 8.5))

fam_tot <- fam %>% group_by(family) %>%
  summarise(n_IS = sum(n_IS), n_genomes = n_distinct(genome), .groups = "drop") %>%
  arrange(desc(n_IS), family)
stopifnot(sum(fam_tot$n_IS) == N_IS)
fam_tot <- fam_tot %>% mutate(lab = paste0(prettyNum(n_IS, big.mark = ","), "  (", n_genomes, ifelse(n_genomes == 1, " genome)", " genomes)")),
                              family = factor(family, levels = rev(family)))
write_tsv(fam_tot %>% mutate(family = as.character(family)), file.path(DATA, "fig2b_is_per_family.tsv"))

pb <- ggplot(fam_tot, aes(n_IS, family)) +
  geom_col(fill = COL[["blue"]], width = 0.75) +
  geom_text(aes(label = lab), hjust = -0.05, size = 3) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.32))) +
  labs(x = sprintf("IS copies in %d genomes (main set, %s IS)", N_GEN, format(N_IS, big.mark = ",")), y = NULL) +
  theme_v7(10)

stat_lv <- c("outside", "edge", "inside")
stat_lab <- c(outside = "Outside RGPs", edge = "Overlaps an RGP edge", inside = "Inside an RGP")
rank_lab <- c(chr1 = "Chromosome 1", chr2 = "Chromosome 2", other = "Other contigs")
rgp_df <- rgpm %>%
  mutate(status = recode(rgp_status, no = "outside", partial_edge = "edge", inside = "inside")) %>%
  group_by(contig_rank, status) %>% summarise(n = sum(n_IS), .groups = "drop") %>%
  complete(contig_rank, status = stat_lv, fill = list(n = 0L)) %>%
  group_by(contig_rank) %>% mutate(total = sum(n), share = n / total) %>% ungroup()
stopifnot(sum(rgp_df$n) == N_IS)
rgp_df <- rgp_df %>%
  mutate(row = factor(sprintf("%s\n(%s IS)", rank_lab[contig_rank], prettyNum(total, big.mark = ",")),
                      levels = rev(sprintf("%s\n(%s IS)", rank_lab[c("chr1", "chr2", "other")],
                                           prettyNum(per_contig_chr$n[match(c("chr1", "chr2", "other"), per_contig_chr$contig_rank)], big.mark = ",")))),
         status = factor(status, levels = stat_lv))
write_tsv(rgp_df %>% mutate(row = as.character(row), status = as.character(status)), file.path(DATA, "fig2c_rgp_status.tsv"))

stopifnot(nrow(base) == 1, base$genomes == N_GEN)
bshare <- base$rgp_share
fill_cols <- c(outside = COL[["sky"]], edge = COL[["gold"]], inside = COL[["orange"]])

pc <- ggplot(rgp_df, aes(share, row, fill = status)) +
  geom_col(width = 0.7, orientation = "y") +
  geom_text(data = rgp_df %>% filter(share >= 0.05),
            aes(label = paste0(round(100 * share), "%")),
            position = position_stack(vjust = 0.5), size = 3.2) +
  geom_vline(xintercept = bshare, linetype = "dashed", linewidth = 0.5) +
  annotate("text", x = bshare + 0.01, y = 3.62, label = sprintf("RGPs cover %.1f%% of genome sequence", 100 * bshare),
           hjust = 0, size = 3.1) +
  scale_fill_manual(values = fill_cols, labels = stat_lab, breaks = rev(stat_lv)) +
  scale_x_continuous(labels = function(x) paste0(100 * x, "%"), expand = expansion(mult = c(0, 0.02))) +
  scale_y_discrete(expand = expansion(add = c(0.6, 0.75))) +
  labs(x = "Share of IS (main set)", y = NULL) +
  theme_v7(10) + theme(legend.position = "bottom")

cat("CHECK genomes:", N_GEN, " IS main set:", N_IS, "\n")
cat("CHECK per contig:", paste(per_contig_chr$contig_rank, per_contig_chr$n, collapse = "; "), "\n")
cat("CHECK histogram genomes:", nrow(pg1), nrow(pg2), nrow(pgo), "\n")
print(med_df)
print(rgp_df %>% select(row, status, n, share) %>% mutate(share = round(share, 4)))
cat("CHECK baseline RGP share:", bshare, "\n")

save_composite("Figure_2_census", list(pa, pb, pc), c(2.7, 3.8, 2.5), c("(a)", "(b)", "(c)"), 7.2, 9)
