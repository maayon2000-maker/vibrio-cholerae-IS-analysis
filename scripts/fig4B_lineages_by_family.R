# Figure 4b. Run from the repository folder (the one that contains tables/): Rscript fig4B_lineages_by_family.R
# Needs tables/vibrio_ANI_clusters.csv and tables/interrupt_flags_v3.tsv
suppressMessages({library(ggplot2); library(dplyr); library(readr); library(tidyr)})
tb <- "tables"
f <- read_tsv(file.path(tb,"interrupt_flags_v3.tsv"), show_col_types=FALSE) %>% filter(is.na(IS_call_containing_hit_gene) | IS_call_containing_hit_gene=="")
a <- read_csv(file.path(tb,"vibrio_ANI_clusters.csv"), show_col_types=FALSE) %>%
  transmute(genome, g999=`cluster_ANI99.9`, g9999=`cluster_ANI99.99`)
f <- left_join(f, a, by="genome"); stopifnot(!any(is.na(f$g999)), nrow(f)==253)
d <- f %>% group_by(gene_family) %>% summarise(IS=n_distinct(is_id), Genomes=n_distinct(genome), A999=n_distinct(g999), A9999=n_distinct(g9999), .groups="drop") %>% filter(IS>=3) %>% arrange(desc(IS))
stopifnot(nrow(d)==9, d$IS[1]==86, d$Genomes[1]==84, d$A999[1]==7, d$A9999[1]==30)
lab <- c(ONMPKI_03602="Tape measure protein", HJEPDM_02836="FloR-type efflux transporter", KFHJOG_02653="Transferase",
         EDMJLD_03504="Hypothetical protein (EDMJLD_03504)", ACMILJ_00185="Tyr recombinase domain protein",
         ACMILJ_00506="Hypothetical protein (ACMILJ_00506)", ENINKD_01103="Type I restriction-modification\nspecificity protein",
         MBIAPD_00781="Histidine kinase", HBCFGM_02307="Inovirus Gp2 family protein")
d$name <- lab[d$gene_family]; stopifnot(!any(is.na(d$name)))
d$name <- factor(d$name, levels=rev(d$name))
write_tsv(d, "fig4B_data.tsv")
l <- d %>% pivot_longer(c(IS,A999,A9999), names_to="m", values_to="n")
l$m <- factor(l$m, levels=c("IS","A999","A9999"), labels=c("IS copies","ANI groups, 99.9%","ANI groups, 99.99%"))
l$y <- as.numeric(l$name) + c("IS copies"=0.22,"ANI groups, 99.9%"=0,"ANI groups, 99.99%"=-0.22)[as.character(l$m)]
l$y0 <- as.numeric(l$name)
rng <- l %>% group_by(name) %>% summarise(lo=min(n), hi=max(n), .groups="drop")
cols <- c("IS copies"="#000000","ANI groups, 99.9%"="#D55E00","ANI groups, 99.99%"="#0072B2")
shp <- c("IS copies"=16,"ANI groups, 99.9%"=17,"ANI groups, 99.99%"=15)
p <- ggplot(l, aes(n, y)) +
  geom_point(aes(colour=m, shape=m), size=2.6) +
  scale_y_continuous(breaks=seq_along(levels(l$name)), labels=levels(l$name), expand=expansion(add=0.5)) +
  scale_x_log10(breaks=c(1,2,5,10,20,50,100), limits=c(0.8,130)) +
  scale_colour_manual(values=cols, name=NULL) + scale_shape_manual(values=shp, name=NULL) +
  labs(x="Count (log scale)", y=NULL, title="(b)  Lineages behind the most interrupted gene families",
       subtitle="Gene families interrupted by at least 3 IS (253 counted interruptions)") +
  theme_classic(base_size=11) + theme(plot.title=element_text(face="bold", size=11), plot.title.position="plot",
    plot.subtitle=element_text(size=10), legend.position="bottom", legend.text=element_text(size=8.5), legend.margin=margin(0,0,0,0), plot.margin=margin(8,14,8,8))
ggsave("Figure_4B_raw.pdf", p, width=6, height=4.5)
ggsave("Figure_4B_raw.png", p, width=6, height=4.5, dpi=600)
print(as.data.frame(d))
