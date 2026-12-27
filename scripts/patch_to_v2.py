import sys
d = sys.argv[1] + "/R_scripts"
s = open(f"{d}/make_figures.R").read()
def rep(old, new):
    global s
    assert s.count(old) == 1, ("pattern not found exactly once", old[:70], s.count(old))
    s = s.replace(old, new)
rep('OUT <- file.path(PROJ, "figures")', 'OUT <- file.path(PROJ, "figures_v2")')
rep('figures/ already has files', 'figures_v2/ already has files')
rep('contig_rank = c("chr1", "chr2"), fill', 'contig_rank = c("chr1", "chr2", "other"), fill')
rep('facet_wrap(~contig_rank, ncol = 1, scales = "free_y")', 'facet_wrap(~contig_rank, ncol = 1, scales = "free_y", labeller = as_labeller(c(chr1 = "Chromosome 1", chr2 = "Chromosome 2", other = "Other contigs")))')
rep('"Both neighbours\\npersistent"', '"Both\\nneighbours\\npersistent"')
rep('"One persistent,\\none accessory"', '"One\\npersistent,\\none accessory"')
rep('"Both neighbours\\naccessory"', '"Both\\nneighbours\\naccessory"')
rep('in_RGP_given_between = "Inside an RGP"', 'in_RGP_given_between = "Inside\\nan RGP"')
rep('save_fig(p2, "fig2_observed_vs_random", 9, 4)', 'save_fig(p2, "fig2_observed_vs_random", 10, 4.4)')
rep('title = "A  Predicted gene interruptions by IS family (>= 20 IS tested)")', 'title = "A  Predicted gene interruptions by IS family", subtitle = "IS families with at least 20 IS tested")')
rep('scale_y_continuous(labels = scales::percent) +\n  labs(x = NULL, y = "Share of IS (main set)"', 'scale_y_continuous(labels = scales::percent) +\n  scale_x_discrete(labels = c(chr1 = "Chromosome 1", chr2 = "Chromosome 2", other = "Other contigs")) +\n  labs(x = NULL, y = "Share of IS (main set)"')
open(f"{d}/make_figures_v2.R", "w").write(s); print("wrote R_scripts/make_figures_v2.R")
