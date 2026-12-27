#!/usr/bin/env python3
"""Collect every table needed for the figures into a NEW folder <proj>/figure_data/ (stops if it already holds files).
Usage: python3 17_export_figure_data.py <proj>"""
import csv, os, sys, collections
proj = sys.argv[1]; out = f"{proj}/figure_data_v2"
if os.path.isdir(out) and os.listdir(out): sys.exit(f"{out} already has files - stop (nothing overwritten)")
os.makedirs(out, exist_ok=True)
tsv = lambda p: list(csv.DictReader(open(p), delimiter="\t"))
def write(name, header, rows):
    with open(f"{out}/{name}", "w") as o:
        o.write("\t".join(header) + "\n")
        for r in rows: o.write("\t".join(str(x) for x in r) + "\n")
    print(f"  {name}: {len(rows)} rows")
pang = [r for r in tsv(f"{proj}/is_pangenome_wrapfix.tsv") if r["duplicate_genome"] == "no"]
SETS = ("main_set", "sens_set")
print("writing to", out)
cl = list(csv.DictReader(open(f"{proj}/vibrio_ANI_clusters.csv")))
dup = {r["genome"]: r["status"] for r in tsv(f"{proj}/genome_duplicates.tsv")} if os.path.exists(f"{proj}/genome_duplicates.tsv") else {}
cols = [c for c in cl[0] if c != "genome"]
meta = [[r["genome"]] + [r[c] for c in cols] for r in cl if r["genome"] in {p["genome"] for p in pang} or dup.get(r["genome"]) != "dropped_identical_sequence"]
write("genome_meta.tsv", ["genome"] + cols, meta)
genomes = [m[0] for m in meta]
for name, key in (("fig1_is_per_genome_family.tsv", "family"), ("fig1b_is_per_genome_chromosome.tsv", "contig_rank")):
    rows = []
    for s in SETS:
        c = collections.Counter((r["genome"], r[key]) for r in pang if r[s] == "yes")
        rows += [[s, g, k, n] for (g, k), n in sorted(c.items())]
    write(name, ["set", "genome", key, "n_IS"], rows)
src = [("no_correction", "junction_wrapfix_all_results.tsv"), ("no_interrupting_IS", "junction_wrapfix_nospan_results.tsv"),
       ("lineage_ANI99.9", "junction_wrapfix_lineage_cluster_ANI99.9_results.tsv"), ("lineage_ANI99.99", "junction_wrapfix_lineage_cluster_ANI99.99_results.tsv")]
rows = []
for label, f in src:
    if not os.path.exists(f"{proj}/{f}"): print("  MISSING (skipped):", f); continue
    for i, line in enumerate(open(f"{proj}/{f}")):
        if i == 0: continue
        x = line.rstrip("\n").split("\t")
        ratio = f"{float(x[5]) / float(x[6]):.3f}" if float(x[6]) > 0 else "NA"
        rows.append([label] + x + [ratio])
write("fig2_junction_tests.tsv", ["analysis", "set", "stratum", "measure", "n_units", "n_between_genes", "observed", "expected_mean",
      "expected_2.5pct", "expected_97.5pct", "p_two_sided", "observed_over_expected"], rows)
for_rows = []
for s in SETS:
    c = collections.Counter((r["contig_rank"], r["family"], r["rgp_status"]) for r in pang if r[s] == "yes")
    for_rows += [[s, a, b, d, n] for (a, b, d), n in sorted(c.items())]
write("fig3_rgp_status.tsv", ["set", "contig_rank", "family", "rgp_status", "n_IS"], for_rows)
gset = set(genomes); rgp_bp = 0
for r in tsv(f"{proj}/ppanggolin_out_unique/regions_of_genomic_plasticity.tsv"):
    if r["genome"] in gset: rgp_bp += int(r["length"])
gbp = 0
for g in genomes:
    for line in open(f"{proj}/bedtools_out/{g}/contig_map.tsv"): gbp += int(line.rstrip("\n").split("\t")[2])
write("fig3_rgp_baseline.tsv", ["genomes", "rgp_bp", "genome_bp", "rgp_share"], [[len(genomes), rgp_bp, gbp, f"{rgp_bp / gbp:.4f}"]])
ii = [r for r in tsv(f"{proj}/is_interrupt.tsv") if r["genome"] in gset]
rows = []
for s in ("all",) + SETS:
    c = collections.Counter((r["class"], r["status"]) for r in ii if s == "all" or r[s] == "yes")
    rows += [[s, a, b, n] for (a, b), n in sorted(c.items())]
write("fig5_interrupt_by_class.tsv", ["set", "host_overlap_class", "status", "n_IS"], rows)
t = collections.defaultdict(lambda: [0, 0])
for r in ii:
    if r["status"] in ("spanning_protein_hit", "no_spanning_hit"):
        t[r["family"]][0] += 1; t[r["family"]][1] += r["status"] == "spanning_protein_hit"
write("fig5_interrupt_by_is_family.tsv", ["is_family", "n_tested", "n_spanning", "share_spanning"],
      [[k, v[0], v[1], f"{v[1] / v[0]:.4f}"] for k, v in sorted(t.items(), key=lambda kv: -kv[1][0])])
sf = f"{proj}/diamond_ex/spanning_families.tsv"
if os.path.exists(sf):
    c = collections.Counter()
    for line in open(sf):
        x = line.rstrip("\n").split("\t"); c[(x[0], x[1])] += 1
    write("fig5_interrupted_gene_families.tsv", ["gene_family", "partition", "n_IS"], [[a, b, n] for (a, b), n in c.most_common()])
else: print("  MISSING (skipped):", sf)
with open(f"{out}/README_figure_data.txt", "w") as o:
    o.write("Tables for figures. Duplicate genome GCF_900205735.1 excluded. set = main_set or sens_set (see is_table_flags.tsv).\n"
            "All values are computational predictions. fig2 observed_over_expected = observed / expected_mean (computed by this script).\n"
            "Counts of zero are not listed (complete them in R if needed). Wrap-around RGPs handled (split at the contig origin). RGP bp = sum of PPanGGOLiN length column.\n")
print("done")
