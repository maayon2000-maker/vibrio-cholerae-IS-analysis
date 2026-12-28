import sys, csv, collections
proj = sys.argv[1]
DUP = "GCF_900205735.1"
tsv = lambda p: csv.DictReader(open(p), delimiter="\t")
V2 = f"{proj}/figure_data_v4/fig5_interrupted_families_lineage_v2.tsv"
V3 = f"{proj}/figure_data_v4/fig5_interrupted_families_lineage_v3.tsv"
v2 = {r["gene_family"]: r for r in tsv(V2)}
clu = {r["genome"]: r for r in csv.DictReader(open(f"{proj}/vibrio_ANI_clusters.csv"))}
gene_fam = {}
for line in open(f"{proj}/ppanggolin_out_unique/gene_families.tsv"):
    f = line.rstrip("\n").split("\t")
    gene_fam[f[1]] = f[0]
rows = [r for r in tsv(f"{proj}/is_interrupt.tsv") if r["status"] == "spanning_protein_hit"]
print("spanning hits with the duplicate genome:", len(rows))
rows = [r for r in rows if r["genome"] != DUP]
print("spanning hits without the duplicate genome:", len(rows))
agg = collections.defaultdict(lambda: {"n": 0, "gen": set(), "g999": set(), "g9999": set(), "ev": set()})
missing = 0
for r in rows:
    locus = r["best_protein"].split("|")[-1]
    fam = gene_fam.get(locus)
    if fam is None:
        missing += 1
        continue
    a = agg[fam]
    a["n"] += 1
    a["gen"].add(r["genome"])
    a["g999"].add(clu[r["genome"]]["cluster_ANI99.9"])
    a["g9999"].add(clu[r["genome"]]["cluster_ANI99.99"])
    a["ev"].add((r["family"], clu[r["genome"]]["cluster_ANI99.9"]))
print("hits whose protein has no gene family:", missing)
tot = sum(a["n"] for a in agg.values())
print("IS assigned to gene families:", tot, "| gene families:", len(agg))
assert tot == len(rows) - missing and tot > 0
bad = [f for f in agg if f not in v2]
print("families not in the v2 table:", len(bad), bad[:5])
cols = ["gene_family", "partition", "product", "n_IS", "n_IS_genomes", "n_ANI99.9_groups", "n_ANI99.99_groups", "n_IS_family_x_ANI99.9_events"]
out = []
diffs = 0
for fam, a in agg.items():
    base = v2.get(fam, {"partition": "NA", "product": "NA"})
    new = [fam, base["partition"], base["product"], a["n"], len(a["gen"]), len(a["g999"]), len(a["g9999"]), len(a["ev"])]
    out.append(new)
    if fam in v2:
        old = [v2[fam][c] for c in cols[3:]]
        if [str(x) for x in new[3:]] != old:
            diffs += 1
            print("CHANGED", fam, "v2:", old, "v3:", new[3:])
print("families whose counts differ from v2:", diffs)
gone = [f for f in v2 if f not in agg]
print("families in v2 but absent now:", gone)
out.sort(key=lambda x: (-x[3], -x[5], x[0]))
w = open(V3, "x")
w.write("\t".join(cols) + "\n")
for x in out:
    w.write("\t".join(str(v) for v in x) + "\n")
w.close()
print("wrote", V3)
