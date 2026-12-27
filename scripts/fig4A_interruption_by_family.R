# Figure 4a. Run from the repository folder (the one that contains tables/): Rscript fig4A_interruption_by_family.R
suppressMessages({library(ggplot2); library(dplyr); library(readr)})
setwd("tables")
dup <- "GCF_900205735.1"
x <- read_tsv("is_interrupt.tsv", show_col_types=FALSE) %>% filter(genome != dup, status %in% c("spanning_protein_hit","no_spanning_hit"))
fl <- read_tsv("interrupt_flags_v3.tsv", show_col_types=FALSE) %>% mutate(s=substr(sign,1,1)) %>% select(is_id, s)
x <- left_join(x, fl, by="is_id")
x$counted <- x$status=="spanning_protein_hit" & x$s != "1"
d <- x %>% group_by(family) %>% summarise(tested=n(), hits=sum(counted), .groups="drop") %>% filter(tested>=20)
d$rate <- d$hits/d$tested
d$family <- factor(d$family, levels=d$family[order(d$rate)])
d$lab <- paste0(d$hits, "/", d$tested)
cat(sum(x$counted), nrow(x), "\n"); print(as.data.frame(d[order(-d$rate),]))
p <- ggplot(d, aes(rate*100, family)) + geom_col(fill="#0072B2", width=0.9) +
  geom_text(aes(label=lab), hjust=-0.15, size=3) +
  scale_x_continuous(limits=c(0,30), breaks=c(0,10,20,30), labels=function(v) paste0(v,"%"), expand=expansion(mult=c(0,0))) +
  labs(x="IS whose junction is spanned by a protein alignment\n(hits to genes inside IS calls set aside)", y=NULL,
       title="(a)  Predicted gene interruptions by IS family",
       subtitle="IS families with at least 20 IS tested (181 genomes)") +
  theme_classic(base_size=11) + theme(plot.title=element_text(face="bold", size=11), plot.title.position="plot", plot.subtitle=element_text(size=10), plot.margin=margin(8,22,8,8))
ggsave("../Figure_4A_raw.pdf", p, width=6, height=4.5)
ggsave("../Figure_4A_raw.png", p, width=6, height=4.5, dpi=600)
