#!/usr/bin/env python3
"""Permutation test: are IS in persistent/shell/cloud genes, and inside RGPs, more or less often than random?
Usage: python3 12_permutation.py <proj> [n_permutations=1000]"""
import csv, collections, random, sys, bisect
proj = sys.argv[1]; NPERM = int(sys.argv[2]) if len(sys.argv) > 2 else 1000
P = f"{proj}/ppanggolin_out_unique"; random.seed(12345)
tsv = lambda p: csv.DictReader(open(p), delimiter="\t")

fam_part = {}
for part in ("persistent", "shell", "cloud"):
    for line in open(f"{P}/partitions/{part}.txt"):
        if line.strip(): fam_part[line.strip()] = part
gene_fam = {}
for line in open(f"{P}/gene_families.tsv"):
    f = line.rstrip("\n").split("\t"); gene_fam[f[1]] = f[0]
def part_of(t): return fam_part.get(gene_fam.get(t), "other")

rgp_by = collections.defaultdict(list)
for r in tsv(f"{P}/regions_of_genomic_plasticity.tsv"):
    rgp_by[(r["genome"], r["contig"])].append((int(r["start"]) - 1, int(r["stop"])))

iss = [r for r in tsv(f"{proj}/is_pangenome.tsv") if r["duplicate_genome"] == "no"]
genomes = sorted({r["genome"] for r in iss})
NG = [0, 0]
G = {}
for g in genomes:
    o2b, length = {}, {}
    for line in open(f"{proj}/bedtools_out/{g}/contig_map.tsv"):
        b, o, l = line.rstrip("\n").split("\t")[:3]; o2b[o] = b; length[o] = int(l)
    b2o = {v: k for k, v in o2b.items()}
    genes = collections.defaultdict(list)
    for line in open(f"{proj}/bedtools_out/{g}/genes_host.bed"):
        f = line.rstrip("\n").split("\t"); c = b2o.get(f[0], f[0]); NG[0] += 1
        if c not in length: continue
        NG[1] += 1; genes[c].append((int(f[1]), int(f[2]), part_of(f[3])))
    for c in length:
        gl = sorted(genes.get(c, []))
        rg = sorted(rgp_by.get((g, o2b[c]), []))
        G[(g, c)] = dict(L=length[c], gs=[x[0] for x in gl], genes=gl,
                         maxlen=max([x[1] - x[0] for x in gl], default=0), rgp=rg, rs=[x[0] for x in rg])

print(f"host genes read: {NG[0]} | matched to a known contig: {NG[1]}")
if NG[0] == 0 or NG[1] < 0.99 * NG[0]: sys.exit("gene contig names do not match contig_map.tsv - stop and check")

def label(c, s, e):
    d = G[c]; best, bo = "none", 0
    i = bisect.bisect_left(d["gs"], e)
    j = i - 1
    while j >= 0 and d["gs"][j] >= s - d["maxlen"]:
        gs, ge, p = d["genes"][j]; ov = min(e, ge) - max(s, gs)
        if ov > bo: best, bo = p, ov
        j -= 1
    inside = False
    k = bisect.bisect_right(d["rs"], s) - 1
    if k >= 0 and d["rgp"][k][0] <= s and e <= d["rgp"][k][1]: inside = True
    return best, inside

KEYS = ["gene_persistent", "gene_shell", "gene_cloud", "gene_other_rna", "no_gene_overlap", "inside_RGP"]
def tally(items):
    t = dict.fromkeys(KEYS, 0)
    for lab, ins in items:
        t[{"persistent": "gene_persistent", "shell": "gene_shell", "cloud": "gene_cloud",
           "other": "gene_other_rna", "none": "no_gene_overlap"}[lab]] += 1
        t["inside_RGP"] += ins
    return t

out = open(f"{proj}/permutation_results.tsv", "w")
out.write("set\tstratum\tmeasure\tn_IS\tobserved\texpected_mean\texpected_2.5%\texpected_97.5%\tp_two_sided\n")
for setname in ("main_set", "sens_set"):
    sel = [r for r in iss if r[setname] == "yes" and (r["genome"], r["contig"]) in G]
    for stratum in ("all", "chr1", "chr2"):
        sub = [r for r in sel if stratum == "all" or r["contig_rank"] == stratum]
        if not sub: continue
        pos = [((r["genome"], r["contig"]), int(r["start_1based"]) - 1, int(r["end"])) for r in sub]
        obs = tally([label(c, s, e) for c, s, e in pos])
        sims = {k: [] for k in KEYS}
        for _ in range(NPERM):
            items = []
            for c, s, e in pos:
                ln = e - s; ns = random.randrange(0, max(1, G[c]["L"] - ln + 1))
                items.append(label(c, ns, ns + ln))
            t = tally(items)
            for k in KEYS: sims[k].append(t[k])
        for k in KEYS:
            v = sorted(sims[k]); m = sum(v) / len(v)
            lo, hi = v[int(0.025 * (len(v) - 1))], v[int(0.975 * (len(v) - 1))]
            ge = sum(x >= obs[k] for x in v); le = sum(x <= obs[k] for x in v)
            p = min(1.0, 2 * (min(ge, le) + 1) / (NPERM + 1))
            out.write(f"{setname}\t{stratum}\t{k}\t{len(sub)}\t{obs[k]}\t{m:.1f}\t{lo}\t{hi}\t{p:.4f}\n")
            print(f"{setname:9s} {stratum:5s} {k:17s} n={len(sub):5d} obs={obs[k]:5d} exp={m:8.1f} [{lo},{hi}] p={p:.4f}")
out.close(); print("wrote", f"{proj}/permutation_results.tsv")
