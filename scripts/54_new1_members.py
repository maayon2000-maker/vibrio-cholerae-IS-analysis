import sys, csv, os
from collections import Counter, defaultdict
from statistics import median
proj, label, dup, clus = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
J = lambda *a: os.path.join(proj, *a)
hit = set()
for line in open(J("diamond_ex", "spanning_families.tsv")):
    p = line.rstrip("\n").split("\t")
    if len(p) >= 5 and p[0] == label:
        hit.add(p[4])
allis = [r for r in csv.DictReader(open(J("is_pangenome.tsv")), delimiter="\t") if r["genome"] != dup]
bycontig = defaultdict(list)
for r in allis:
    bycontig[(r["genome"], r["contig"])].append(r)
mem = [r for r in allis if r["cluster"] == clus]
print("PART 1: all members of cluster", clus, "(duplicate genome left out)")
print("members:", len(mem), "| genomes:", len(set(r["genome"] for r in mem)))
print("ISEScan types:", dict(Counter(r["isescan_type"] for r in mem)))
print("IS families:", dict(Counter(r["family"] for r in mem)))
L = [int(r["length_bp"]) for r in mem]
print("length bp: min %s, median %s, max %s" % (min(L), median(L), max(L)))
print("members per genome:", dict(Counter(Counter(r["genome"] for r in mem).values())), "(copies: number of genomes)")
def names(gen):
    ids, lens = [], []
    for line in open(J("genomes", gen + ".fna")):
        if line.startswith(">"):
            ids.append(line[1:].split()[0]); lens.append(0)
        else:
            lens[-1] += len(line.strip())
    return ids, lens
def cds(gen):
    sl, f = {}, []
    for line in open(J("bakta_out", gen, gen + ".gff3")):
        if line.startswith("##sequence-region"):
            q = line.split(); sl[q[1]] = int(q[3])
        elif line.startswith("##FASTA"):
            break
        elif not line.startswith("#"):
            p = line.rstrip("\n").split("\t")
            if len(p) > 8 and p[2] == "CDS":
                at = dict(x.split("=", 1) for x in p[8].split(";") if "=" in x)
                f.append((at.get("locus_tag") or at.get("ID"), p[0], int(p[3]), int(p[4]), at.get("product", "")))
    ids, lens = names(gen)
    ok = len(ids) == len(sl) and all(sl.get("contig_%d" % i) == n for i, n in enumerate(lens, 1))
    nm = {"contig_%d" % i: c for i, c in enumerate(ids, 1)}
    return ok, [(t, nm.get(c, c), s, e, pr) for t, c, s, e, pr in f]
prod, ngene, bad = Counter(), Counter(), []
for gen in sorted(set(r["genome"] for r in mem)):
    ok, feats = cds(gen)
    if not ok: bad.append(gen)
    for r in [m for m in mem if m["genome"] == gen]:
        a, b = int(r["start_1based"]), int(r["end"])
        ins = [x for x in feats if x[1] == r["contig"] and min(x[3], b) - max(x[2], a) + 1 >= 0.5 * (x[3] - x[2] + 1)]
        ngene[len(ins)] += 1
        for x in ins:
            prod[x[4]] += 1
print("genome contig maps failing the length check:", bad)
print("genes inside each member (genes: number of members):", dict(sorted(ngene.items())))
print("products of genes inside members:", dict(prod.most_common(8)))
print("\nPART 2: the interrupting IS and the nearest", clus, "member in the same genome and contig")
rows = [r for r in csv.DictReader(open(J("is_interrupt.tsv")), delimiter="\t")
        if r["status"] == "spanning_protein_hit" and r["genome"] != dup and r["best_protein"].split("|")[-1] in hit]
isd = {r["is_id"]: r for r in allis}
cnt = Counter()
for r in rows:
    x = isd[r["is_id"]]
    a, b = int(x["start_1based"]), int(x["end"])
    best = None
    for m in bycontig[(x["genome"], x["contig"])]:
        if m["cluster"] != clus: continue
        c, d = int(m["start_1based"]), int(m["end"])
        gap = max(c - b, a - d)
        if best is None or gap < best[0]: best = (gap, m, c, d)
    if best is None:
        cnt["no member on this contig"] += 1
        print(r["is_id"], x["contig"], a, b, "| no", clus, "member on this contig")
    else:
        g, m, c, d = best
        cnt["overlaps or inside" if g < 0 else ("within 1000 bp" if g <= 1000 else "farther than 1000 bp")] += 1
        print(r["is_id"], x["contig"], a, b, "| nearest", m["is_id"], m["isescan_type"], c, d, "| gap bp", g, "(negative = overlap)")
print("summary of the", len(rows), "IS:", dict(cnt))
