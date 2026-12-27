import sys, os, shutil
proj = sys.argv[1]; D = f"{proj}/figure_data_v3"
if os.path.exists(D) and os.listdir(D): print("SKIPPED: figure_data_v3 already has files"); sys.exit(0)
os.makedirs(D, exist_ok=True)
for f in os.listdir(f"{proj}/figure_data_v2"):
    if f != "fig2_junction_tests.tsv": shutil.copy(f"{proj}/figure_data_v2/{f}", D)
src = [("no_correction", "junction_chronly_all_results.tsv"), ("no_interrupting_IS", "junction_chronly_nospan_results.tsv"),
       ("lineage_ANI99.9", "junction_chronly_cluster_ANI99.9_results.tsv"), ("lineage_ANI99.99", "junction_chronly_cluster_ANI99.99_results.tsv")]
out = open(f"{D}/fig2_junction_tests.tsv", "w")
out.write("analysis\tset\tstratum\tmeasure\tn_units\tn_between_genes\tobserved\texpected_mean\texpected_2.5pct\texpected_97.5pct\tp_two_sided\tobserved_over_expected\n")
n = 0
for label, f in src:
    if not os.path.exists(f"{proj}/{f}"): print("  MISSING (skipped):", f); continue
    for i, line in enumerate(open(f"{proj}/{f}")):
        if i == 0: continue
        x = line.rstrip("\n").split("\t")          # set stratum measure n n_between obs exp lo hi p
        if x[1] == "chromosomes": x[1] = "all"      # 'all' now means chromosome 1 + chromosome 2 pooled
        ratio = f"{float(x[5]) / float(x[6]):.3f}" if float(x[6]) > 0 else "NA"
        out.write("\t".join([label] + x + [ratio]) + "\n"); n += 1
out.close()
open(f"{D}/README_v3.txt", "w").write("figure_data_v3: copy of figure_data_v2 except fig2_junction_tests.tsv, which now covers chromosome 1 and 2 only "
    "(plasmid-like 'other' contigs excluded); stratum 'all' = chromosome 1 + 2 pooled. All values are computational predictions.\n")
print("wrote", D, "| fig2 rows:", n)
