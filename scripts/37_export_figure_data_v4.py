import sys, os, shutil
proj = sys.argv[1]; D = f"{proj}/figure_data_v4"
if os.path.exists(D) and os.listdir(D): print("SKIPPED: figure_data_v4 already has files"); sys.exit(0)
src = [("no_correction", "junction_chronly_all_excl_single_contig_results.tsv"),
       ("no_interrupting_IS", "junction_chronly_nospan_excl_single_contig_results.tsv"),
       ("lineage_ANI99.9", "junction_chronly_cluster_ANI99.9_excl_single_contig_results.tsv"),
       ("lineage_ANI99.99", "junction_chronly_cluster_ANI99.99_excl_single_contig_results.tsv")]
miss = [f for _, f in src if not os.path.exists(f"{proj}/{f}")]
if miss: print("SKIPPED: missing", miss); sys.exit(0)
os.makedirs(D, exist_ok=True)
for f in os.listdir(f"{proj}/figure_data_v3"):
    if f != "fig2_junction_tests.tsv": shutil.copy(f"{proj}/figure_data_v3/{f}", D)
out = open(f"{D}/fig2_junction_tests.tsv", "w")
out.write("analysis\tset\tstratum\tmeasure\tn_units\tn_between_genes\tobserved\texpected_mean\texpected_2.5pct\texpected_97.5pct\tp_two_sided\tobserved_over_expected\n")
n = 0
for label, f in src:
    for i, line in enumerate(open(f"{proj}/{f}")):
        if i == 0: continue
        x = line.rstrip("\n").split("\t")
        if x[1] == "chromosomes": x[1] = "all"
        ratio = f"{float(x[5]) / float(x[6]):.3f}" if float(x[6]) > 0 else "NA"
        out.write("\t".join([label] + x + [ratio]) + "\n"); n += 1
out.close()
open(f"{D}/README_v4.txt", "w").write("figure_data_v4: copy of figure_data_v3 except fig2_junction_tests.tsv, rebuilt from the *_excl_single_contig results "
    "(177 genomes: the 4 single-contig assemblies GCF_000969235.1, GCF_000969265.1, GCF_003574155.1, GCF_055389885.1 left out, "
    "because their IS cannot be split into chromosome 1 and 2). Other tables are unchanged and still use all 181 genomes. Computational predictions only.\n")
print("wrote", D, "| fig2 rows:", n)
print("ratio observed/random, chromosomes 1+2 pooled, main set (without the 4 single-contig genomes):")
for line in open(f"{D}/fig2_junction_tests.tsv"):
    x = line.rstrip("\n").split("\t")
    if x[1] == "main_set" and x[2] == "all" and x[3] in ("between_genes_both_persistent", "between_genes_both_accessory", "in_RGP_given_between"):
        print(f"  {x[0]:20s} {x[3]:38s} n={x[5]:>5s} obs={x[6]} exp={x[7]} ratio={x[11]}")
