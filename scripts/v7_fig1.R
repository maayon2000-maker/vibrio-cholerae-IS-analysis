args <- commandArgs(trailingOnly = TRUE)
source(file.path(args[1], "R_scripts", "v7_common.R"))

G <- "GCF_000006745.1"

cm <- read_tsv(file.path(proj, "bedtools_out", G, "contig_map.tsv"), col_names = c("contig", "accession", "length_bp"),
               show_col_types = FALSE, progress = FALSE) %>% filter(grepl("^contig_", contig))
stopifnot(nrow(cm) == 2)
cm$chrom <- ifelse(cm$contig == "contig_1", "Chromosome 1", "Chromosome 2")
cm$chrom_lab <- sprintf("%s (%.2f Mb)", cm$chrom, cm$length_bp / 1e6)
chrom_levels <- cm$chrom_lab[order(cm$contig)]

reg <- read_tsv(file.path(proj, "ppanggolin_out_unique", "regions_of_genomic_plasticity.tsv"), show_col_types = FALSE, progress = FALSE) %>%
  filter(genome == G) %>%
  left_join(cm %>% select(contig, chrom_lab), by = "contig") %>%
  mutate(chrom_lab = factor(chrom_lab, levels = chrom_levels), start_mb = start / 1e6, stop_mb = stop / 1e6)
stopifnot(nrow(reg) == 23)

named <- tibble(
  region = paste0(G, c("_contig_1_RGP_4", "_contig_1_RGP_3", "_contig_1_RGP_1", "_contig_1_RGP_2", "_contig_1_RGP_0", "_contig_2_RGP_0")),
  label = c("LPS /\nO-antigen", "VSP-II\n(candidate)", "VPI-1", "CTX\nprophage", "VPI-2\n(candidate)", "Superintegron\n(candidate)"),
  lab_y = c(-0.58, -0.30, -0.30, -0.58, -0.30, -0.30),
  exp_start = c(232709, 523156, 863379, 1564152, 1896092, 311034),
  exp_stop = c(268925, 550021, 914124, 1584382, 1952831, 436632))
chk <- reg %>% inner_join(named, by = "region")
stopifnot(nrow(chk) == 6, all(chk$start == chk$exp_start), all(chk$stop == chk$exp_stop))
reg <- reg %>% left_join(named %>% select(region, label, lab_y), by = "region") %>%
  mutate(kind = ifelse(is.na(label), "Other island", "Labelled island"))
write_tsv(reg %>% select(region, contig, start, stop, length, label), file.path(DATA, "fig1a_islands_N16961.tsv"))

isd <- read_tsv(file.path(proj, "is_pangenome.tsv"), show_col_types = FALSE, progress = FALSE, guess_max = 100000) %>%
  filter(genome == G) %>%
  left_join(cm %>% select(accession, chrom_lab), by = c("contig" = "accession")) %>%
  mutate(chrom_lab = factor(chrom_lab, levels = chrom_levels),
         mid_mb = (start_1based + end) / 2 / 1e6,
         status = ifelse(rgp_status == "inside", "IS inside island", ifelse(rgp_status == "no", "IS outside islands", "IS at island edge")))
message("CHECK rgp_status values in N16961: ", paste(names(table(isd$rgp_status)), table(isd$rgp_status), collapse = "; "))
message("CHECK IS rows: ", nrow(isd), " (expected 19)")
stopifnot(nrow(isd) == 19, !any(is.na(isd$chrom_lab)))
isd$status <- factor(isd$status, levels = c("IS inside island", "IS at island edge", "IS outside islands"))
write_tsv(isd %>% select(is_id, contig, start_1based, end, family, rgp_status, rgp_id, status), file.path(DATA, "fig1a_IS_N16961.tsv"))

tracks <- cm %>% mutate(chrom_lab = factor(chrom_lab, levels = chrom_levels), len_mb = length_bp / 1e6)

pa <- ggplot() +
  geom_segment(data = tracks, aes(x = 0, xend = len_mb, y = 0, yend = 0), colour = "grey40", linewidth = 0.5) +
  geom_rect(data = reg, aes(xmin = start_mb, xmax = stop_mb, ymin = -0.16, ymax = 0.16, fill = kind)) +
  geom_segment(data = isd, aes(x = mid_mb, xend = mid_mb, y = 0.2, yend = 0.42), colour = "grey55", linewidth = 0.3) +
  geom_point(data = isd, aes(x = mid_mb, y = 0.5, shape = status), colour = COL["orange"], size = 2.6, stroke = 0.9, alpha = 0.85) +
  geom_segment(data = reg %>% filter(!is.na(label)), aes(x = (start_mb + stop_mb) / 2, xend = (start_mb + stop_mb) / 2, y = -0.17, yend = lab_y + 0.03), colour = "grey40", linewidth = 0.3) +
  geom_text(data = reg %>% filter(!is.na(label)), aes(x = (start_mb + stop_mb) / 2, y = lab_y, label = label),
            vjust = 1, size = 2.7, lineheight = 0.9) +
  facet_grid(chrom_lab ~ ., switch = "y") +
  scale_fill_manual(values = c("Other island" = unname(COL["sky"]), "Labelled island" = unname(COL["blue"]))) +
  scale_shape_manual(values = c("IS inside island" = 16, "IS at island edge" = 1, "IS outside islands" = 4)) +
  scale_x_continuous(breaks = seq(0, 3, 0.5), expand = expansion(mult = c(0.01, 0.01))) +
  scale_y_continuous(limits = c(-1.05, 0.62)) +
  labs(x = expression(italic("V. cholerae") ~ "N16961 position (Mb)"), y = NULL) +
  theme_v7(10) +
  theme(axis.line.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold"),
        legend.position = "top", legend.box = "vertical", legend.box.just = "left", legend.spacing.y = unit(0.05, "cm"),
        legend.text = element_text(size = 7.5), legend.key.size = unit(0.4, "cm"), legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, 0, 0), panel.spacing = unit(0.3, "lines"))

f9 <- "junction_chronly_cluster_ANI99.9_excl_single_contig_results.tsv"
f99 <- "junction_chronly_cluster_ANI99.99_excl_single_contig_results.tsv"
hb <- bind_rows(lapply(list(c(f9, "99.9% ANI groups"), c(f99, "99.99% ANI groups")), function(z) {
  r <- read_res(z[1]) %>% filter(set == "main_set", stratum == "chromosomes", measure == "in_RGP_given_between")
  stopifnot(nrow(r) == 1)
  tibble(analysis = z[2], n_events = r$n_events, observed = r$observed_proportion, expected = r$expected_mean,
         lo = r$`expected_2.5%`, hi = r$`expected_97.5%`, ratio = r$observed_proportion / r$expected_mean)
}))
hb$y <- c(2, 1)
hb$txt <- sprintf("%.2f x random (n = %s events)", hb$ratio, format(hb$n_events, big.mark = ","))
write_tsv(hb, file.path(DATA, "fig1b_headline.tsv"))
print(as.data.frame(hb))

pb <- ggplot(hb) +
  geom_rect(aes(xmin = lo, xmax = hi, ymin = y - 0.28, ymax = y + 0.28, fill = "Random positions: mean and 2.5-97.5% range")) +
  geom_segment(aes(x = expected, xend = expected, y = y - 0.28, yend = y + 0.28), colour = "grey35", linewidth = 0.6) +
  geom_point(aes(x = observed, y = y, colour = "Observed IS"), size = 3.2) +
  geom_text(aes(x = observed + 0.03, y = y, label = txt), hjust = 0, size = 3) +
  scale_y_continuous(breaks = hb$y, labels = hb$analysis, limits = c(0.5, 2.5)) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1), labels = c("0%", "25%", "50%", "75%", "100%")) +
  scale_colour_manual(values = c("Observed IS" = unname(COL["orange"]))) +
  scale_fill_manual(values = c("Random positions: mean and 2.5-97.5% range" = "grey80")) +
  guides(colour = guide_legend(order = 1), fill = guide_legend(order = 2)) +
  labs(x = "Share of IS insertion events inside an island (RGP)", y = NULL) +
  theme_v7(10) + theme(legend.position = "top")

save_composite("Figure_1_hook", list(pa, pb), c(4.0, 2.1), c("(a)", "(b)"), 7.2, 6.3)
