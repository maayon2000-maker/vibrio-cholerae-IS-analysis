import sys, csv, collections
import numpy as np
proj, isl = sys.argv[1], sys.argv[2]
DUP = "GCF_900205735.1"
def load(path):
    d = collections.defaultdict(list)
    for r in csv.DictReader(open(path), delimiter="\t"):
        d[(r["genome"], r["contig"])].append((int(r["start"]) - 1, int(r["stop"])))
    return d
A = load(isl); R = load(f"{proj}/ppanggolin_out_unique/regions_of_genomic_plasticity.tsv")
tot = ia = ra = both = 0
genomes = sorted(d for d in __import__("os").listdir(f"{proj}/bedtools_out") if d.startswith("GCF_") and d != DUP)
def fill(arr, ivs, L):
    for a, b in ivs:
        if a > b: arr[a:L] = True; arr[0:b] = True
        else: arr[a:b] = True
for g in genomes:
    for line in open(f"{proj}/bedtools_out/{g}/contig_map.tsv"):
        f = line.rstrip("\n").split("\t"); c, L = f[0], int(f[2])
        x = np.zeros(L, dtype=bool); y = np.zeros(L, dtype=bool)
        fill(x, A.get((g, c), []), L); fill(y, R.get((g, c), []), L)
        tot += L; ia += int(x.sum()); ra += int(y.sum()); both += int((x & y).sum())
print(f"genome sequence: {tot} bp")
print(f"composition islands: {100*ia/tot:.1f}% of sequence; original RGPs: {100*ra/tot:.1f}%")
print(f"share of island bases inside an RGP: {100*both/ia:.1f}% (expected {100*ra/tot:.1f}% if unrelated)")
print(f"share of RGP bases inside an island: {100*both/ra:.1f}% (expected {100*ia/tot:.1f}% if unrelated)")
