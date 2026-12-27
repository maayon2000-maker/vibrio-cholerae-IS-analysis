import sys, os, csv, collections, re
proj = sys.argv[1]
D = f"{proj}/figure_data_v3"
outp = f"{D}/fig5_interrupted_families_lineage_v2.tsv"
if os.path.exists(outp): print("SKIPPED:", outp, "already exists"); sys.exit(0)
def gid(s):
    m = re.search(r"GCF_\d+\.\d+|GCA_\d+\.\d+", s); return m.group(0) if m else s
ani = {}
for r in csv.DictReader(open(f"{proj}/vibrio_ANI_clusters.csv")): ani[gid(r["genome"])] = (r["cluster_ANI99.9"], r["cluster_ANI99.99"])
fam_of, part = {}, {}
for l in open(f"{proj}/diamond_ex/spanning_families.tsv"):
    x = l.rstrip("\n").split("\t"); fam_of[x[4]] = x[0]; part[x[0]] = x[1]
prod = {}
nm = f"{D}/fig5_interrupted_gene_families_named.tsv"
if os.path.exists(nm):
    for r in csv.DictReader(open(nm), delimiter="\t"): prod[r["gene_family"]] = r["product"]
rows = list(csv.DictReader(open(f"{proj}/is_interrupt.tsv"), delimiter="\t"))
print("status counts:", dict(collections.Counter(r["status"] for r in rows)))
fam = collections.defaultdict(lambda: {"n": 0, "g": set(), "a1": set(), "a2": set(), "ev": set()})
used = miss = 0
for r in rows:
    if r["status"] != "spanning_protein_hit": continue
    tag = r["best_protein"].split("|")[-1]; f = fam_of.get(tag); g = gid(r["genome"])
    if f is None or g not in ani: miss += 1; continue
    used += 1; e = fam[f]; e["n"] += 1; e["g"].add(g); e["a1"].add(ani[g][0]); e["a2"].add(ani[g][1]); e["ev"].add((r["family"], ani[g][0]))
print("spanning IS resolved to a gene family:", used, "| not resolved:", miss)
out = open(outp, "w")
out.write("gene_family\tpartition\tproduct\tn_IS\tn_IS_genomes\tn_ANI99.9_groups\tn_ANI99.99_groups\tn_IS_family_x_ANI99.9_events\n")
for f, e in sorted(fam.items(), key=lambda kv: -kv[1]["n"]):
    out.write(f"{f}\t{part.get(f,'')}\t{prod.get(f,'')}\t{e['n']}\t{len(e['g'])}\t{len(e['a1'])}\t{len(e['a2'])}\t{len(e['ev'])}\n")
out.close(); print("wrote", outp)
