import os, sys, collections

root = sys.argv[1]
genome = sys.argv[2]
pairs = sys.argv[3:]
fams = set()
for p in pairs:
    fams.update(p.split("|"))

fam_genes = {f: set() for f in fams}
with open(os.path.join(root, "ppanggolin_out_unique", "gene_families.tsv")) as fh:
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if len(p) >= 2 and p[0] in fams:
            fam_genes[p[0]].add(p[1])

bed = os.path.join(root, "bedtools_out", genome, "genes_all.bed")
genes = []
for line in open(bed):
    f = line.rstrip("\n").split("\t")
    genes.append((f[0], int(f[1]) + 1, int(f[2]), f[3], f[5], f[6] if len(f) > 6 else ""))
genes.sort(key=lambda g: (g[0], g[1]))
by_id = {g[3]: g for g in genes}
index = {g[3]: i for i, g in enumerate(genes)}

cmap = os.path.join(root, "bedtools_out", genome, "contig_map.tsv")
print("contig_map.tsv, first lines:")
for k, line in enumerate(open(cmap)):
    if k < 6:
        print("  ", line.rstrip("\n"))

def show(fam):
    hits = [by_id[i] for i in fam_genes[fam] if i in by_id]
    if not hits:
        print("  ", fam, ": no gene of this family in", genome)
        return None
    for g in hits:
        print("  ", fam, ":", g[3], g[0], str(g[1]) + "-" + str(g[2]), "strand", g[4], "|", g[5][:70])
    return hits[0]

for pr in pairs:
    a, b = pr.split("|")
    print("pair", pr)
    ga = show(a)
    gb = show(b)
    if ga and gb and ga[0] == gb[0]:
        lo, hi = sorted([ga, gb], key=lambda g: g[1])
        print("   gap between them:", hi[1] - lo[2], "bp; annotated genes between them:", abs(index[ga[3]] - index[gb[3]]) - 1)
    elif ga and gb:
        print("   the two genes are on different contigs")
print("done")
