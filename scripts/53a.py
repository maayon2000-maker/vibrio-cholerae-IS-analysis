import sys, csv, os
from collections import Counter, defaultdict
from statistics import median
proj, label, dup = sys.argv[1], sys.argv[2], sys.argv[3]
J = lambda *a: os.path.join(proj, *a)
hit = set()
for line in open(J("diamond_ex", "spanning_families.tsv")):
    p = line.rstrip("\n").split("\t")
    if len(p) >= 5 and p[0] == label:
        hit.add(p[4])
print("family", label, "hit genes", sorted(hit))
rows = [r for r in csv.DictReader(open(J("is_interrupt.tsv")), delimiter="\t")
        if r["status"] == "spanning_protein_hit" and r["genome"] != dup and r["best_protein"].split("|")[-1] in hit]
info, calls = {}, defaultdict(list)
for r in csv.DictReader(open(J("is_pangenome.tsv")), delimiter="\t"):
    info[r["is_id"]] = r
    calls[(r["genome"], r["contig"])].append(r)
print("interrupting IS:", len(rows))
print("IS families:", dict(Counter(r["family"] for r in rows)))
print("ISEScan clusters:", dict(Counter(info[r["is_id"]]["cluster"] for r in rows)))
print("ISEScan types:", dict(Counter(info[r["is_id"]]["isescan_type"] for r in rows)))
rng = lambda x: "min %s, median %s, max %s" % (min(x), median(x), max(x))
print("IS length bp:", rng([int(info[r["is_id"]]["length_bp"]) for r in rows]))
print("identity percent:", rng([float(r["best_pident"]) for r in rows]))
print("alignment aa:", rng([int(r["best_aa_len"]) for r in rows]))
