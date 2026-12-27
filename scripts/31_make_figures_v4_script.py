import sys
proj = sys.argv[1]
t = open(f"{proj}/R_scripts/make_figures_v3.R").read()
reps = [
 ("figures_v3", "figures_v4"),
 ('rd("fig5_interrupted_gene_families.tsv") |> slice_max(n_IS, n = 15, with_ties = FALSE) |> mutate(gene_family = reorder(gene_family, n_IS))',
  'rd("fig5_interrupted_gene_families_named.tsv") |> slice_max(n_IS, n = 15, with_ties = FALSE) |> mutate(product = ifelse(nchar(product) > 46, paste0(substr(product, 1, 43), "..."), product), gene_family = reorder(paste0(product, "  [", gene_family, "]"), n_IS))'),
 ('y = "Gene family (PPanGGOLiN name)"', 'y = "Gene family: product [PPanGGOLiN ID]"'),
 ('save_fig(p5b, "fig5B_interrupted_gene_families", 6, 4.5)', 'save_fig(p5b, "fig5B_interrupted_gene_families", 8.5, 4.5)'),
 ('subtitle = "IS families with at least 20 IS tested"', 'subtitle = "IS families with at least 20 IS tested (all tested IS, 181 genomes)"'),
 ('caption = sprintf("RGPs make up %.1f%% of the genome sequence (181 genomes).", 100 * base$rgp_share)',
  'caption = sprintf("RGPs make up %.1f%% of the genome sequence (181 genomes).\\nOther contigs are plasmid-like; their RGP status is not informative.", 100 * base$rgp_share)'),
 ('labs(x = "IS per genome (main set)", y = "Number of genomes", title = "A")',
  'labs(x = "IS per genome (main set)", y = "Number of genomes", title = "A", caption = sprintf("A few genomes have many IS (up to %d on chromosome 1); their bars are too thin to see.", max(f1b$n_IS[f1b$contig_rank == "chr1"])))'),
]
for old, new in reps:
    if t.count(old) == 0: print("SKIPPED (text not found):", old[:60]); continue
    t = t.replace(old, new)
open(f"{proj}/R_scripts/make_figures_v4.R", "w").write(t); print("wrote R_scripts/make_figures_v4.R")
