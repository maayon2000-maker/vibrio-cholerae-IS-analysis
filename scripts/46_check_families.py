import csv, sys, glob
from collections import defaultdict

proj = sys.argv[1]

def read(p):
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))

def norm(g):
    return g.strip().split("/")[-1].replace(".fna", "").replace(".fasta", "")

pg = read(f"{proj}/is_pangenome.tsv")
it = read(f"{proj}/is_interrupt.tsv")
dup = {r["is_id"] for r in pg if r["duplicate_genome"] == "yes"}

ani = {}
with open(f"{proj}/vibrio_ANI_clusters.csv", newline="") as fh:
    for r in csv.DictReader(fh):
        ani[norm(r["genome"])] = (r["cluster_ANI99.9"], r["cluster_ANI99.99"])

# spanning_families.tsv has no header: family, partition, class, IS family, hit gene
gene2fam, fam2part, fam_rows, multi = {}, {}, [], 0
with open(f"{proj}/diamond_ex/spanning_families.tsv") as fh:
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if len(p) < 5:
            continue
        fam, part, cls, isfam, gene = p[:5]
        fam_rows.append(fam)
        if gene in gene2fam and gene2fam[gene] != fam:
            multi += 1
        gene2fam[gene] = fam
        fam2part[fam] = part
print("=== A. spanning_families.tsv as it is ===")
print("rows:", len(fam_rows), "| distinct gene families:", len(set(fam_rows)))
print("hit genes that map to more than one family (should be 0):", multi)

hits = [r for r in it if r["status"] == "spanning_protein_hit" and r["is_id"] not in dup]
fam_is, missing, no_ani = defaultdict(list), 0, 0
for r in hits:
    fam = gene2fam.get(r["best_protein"].split("|")[-1])
    if fam is None:
        missing += 1
        continue
    fam_is[fam].append(r)
    if norm(r["genome"]) not in ani:
        no_ani += 1
print("\n=== B. Without the duplicate genome ===")
print("spanning hits:", len(hits), "| with no family found:", missing, "| genomes missing from the ANI table:", no_ani)
print("distinct gene families:", len(fam_is))

prod = {}
need = set(fam_is)
for f in glob.glob(f"{proj}/bakta_out/*/*.faa"):
    if f.endswith(".hypotheticals.faa"):
        continue
    with open(f) as fh:
        for line in fh:
            if line.startswith(">"):
                gid, _, rest = line[1:].rstrip("\n").partition(" ")
                if gid in need:
                    prod[gid] = rest

stats = []
for fam, rows in fam_is.items():
    genomes = {r["genome"] for r in rows}
    g999 = {ani.get(norm(g), ("?", "?"))[0] for g in genomes}
    g9999 = {ani.get(norm(g), ("?", "?"))[1] for g in genomes}
    stats.append((len(rows), len(genomes), len(g999), len(g9999), fam2part.get(fam, "?"), fam, prod.get(fam, "?")))
stats.sort(key=lambda x: (-x[0], x[5]))

print("\n=== C. 15 most interrupted gene families ===")
print("n_IS | n_genomes | ANI99.9 groups | ANI99.99 groups | partition | family | product")
for s in stats[:15]:
    print(" ", s[0], "|", s[1], "|", s[2], "|", s[3], "|", s[4], "|", s[5], "|", s[6][:70])
print("most ANI99.9 groups reached by any family:", max(s[2] for s in stats))
print("most ANI99.99 groups reached by any family:", max(s[3] for s in stats))
print("of these 15, product is 'hypothetical protein':",
      sum(1 for s in stats[:15] if s[6].strip().lower().startswith("hypothetical protein")))

print("\n=== D. Tape measure and FloR families ===")
for s in stats:
    low = s[6].lower()
    if "tape measure" in low or "flor" in low or "florfenicol" in low:
        print(" ", s[0], "IS |", s[1], "genomes |", s[2], "ANI99.9 groups |", s[3], "ANI99.99 groups |", s[4], "|", s[5], "|", s[6][:70])
