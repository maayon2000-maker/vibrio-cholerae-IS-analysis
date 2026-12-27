import sys, os, glob, csv, collections, re
proj = sys.argv[1]
sf = f"{proj}/diamond_ex/spanning_families.tsv"; D = f"{proj}/figure_data_v3"
named = f"{D}/fig5_interrupted_gene_families_named.tsv"
outp = f"{D}/fig5_interrupted_families_lineage.tsv"
if os.path.exists(outp): print("SKIPPED:", outp, "already exists"); sys.exit(0)
def gid(s):
    m = re.search(r"GCF_\d+\.\d+|GCA_\d+\.\d+", s); return m.group(0) if m else s
ani = {}
with open(f"{proj}/vibrio_ANI_clusters.csv") as fh:
    for r in csv.DictReader(fh): ani[gid(r["genome"])] = (r["cluster_ANI99.9"], r["cluster_ANI99.99"])
rows = [l.rstrip("\n").split("\t") for l in open(sf)]
need = {x[4] for x in rows}; tag2g = {}
for d in glob.glob(f"{proj}/bakta_out/*/"):
    g = gid(os.path.basename(d.rstrip("/"))); f = f"{d}{os.path.basename(d.rstrip('/'))}.tsv"
    if not os.path.exists(f): continue
    for line in open(f):
        if line.startswith("#"): continue
        p = line.split("\t", 6)
        if len(p) > 5 and p[5] in need: tag2g[p[5]] = g
print("locus tags needed:", len(need), "| mapped to a genome:", len(tag2g))
prod = {}
if os.path.exists(named):
    for r in csv.DictReader(open(named), delimiter="\t"): prod[r["gene_family"]] = r["product"]
fam = collections.defaultdict(lambda: {"n": 0, "g": set(), "a1": set(), "a2": set(), "ev": set(), "part": ""})
for x in rows:
    f, part, ov, isf, tag = x[:5]; g = tag2g.get(tag)
    if g is None or g not in ani: continue
    e = fam[f]; e["n"] += 1; e["g"].add(g); e["a1"].add(ani[g][0]); e["a2"].add(ani[g][1]); e["part"] = part
    e["ev"].add((isf, ani[g][0]))
out = open(outp, "w")
out.write("gene_family\tpartition\tproduct\tn_IS\tn_genomes\tn_ANI99.9_groups\tn_ANI99.99_groups\tn_IS_family_x_ANI99.9_events\n")
for f, e in sorted(fam.items(), key=lambda kv: -kv[1]["n"]):
    out.write(f"{f}\t{e['part']}\t{prod.get(f,'')}\t{e['n']}\t{len(e['g'])}\t{len(e['a1'])}\t{len(e['a2'])}\t{len(e['ev'])}\n")
out.close(); print("wrote", outp)
