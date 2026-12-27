#!/usr/bin/env python3
"""Corrected permutation test (junction null). Writes NEW file <proj>/junction_null_results.tsv
Usage: python3 13_junction_null.py <proj> [n_permutations=1000]"""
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
RAW = {}; NG = [0, 0]
for g in genomes:
    o2b, length = {}, {}
    for line in open(f"{proj}/bedtools_out/{g}/contig_map.tsv"):
        b, o, l = line.rstrip("\n").split("\t")[:3]; o2b[o] = b; length[o] = int(l)
    b2o = {v: k for k, v in o2b.items()}; genes = collections.defaultdict(list)
    for line in open(f"{proj}/bedtools_out/{g}/genes_host.bed"):
        f = line.rstrip("\n").split("\t"); c = b2o.get(f[0], f[0]); NG[0] += 1
        if c not in length: continue
        NG[1] += 1; genes[c].append((int(f[1]), int(f[2]), part_of(f[3])))
    for c in length: RAW[(g, c)] = (length[c], genes.get(c, []), rgp_by.get((g, o2b[c]), []))
print(f"host genes read: {NG[0]} | matched to a known contig: {NG[1]}")
if NG[0] == 0 or NG[1] < 0.99 * NG[0]: sys.exit("gene contig names do not match contig_map.tsv - stop and check")

def merge(iv):
    out = []
    for a, b in sorted(iv):
        if out and a <= out[-1][1]: out[-1][1] = max(out[-1][1], b)
        else: out.append([a, b])
    return out
class Cut:
    def __init__(self, key, is_iv):
        L, genes, rgps = RAW[key]; self.m = merge(is_iv)
        self.starts = [a for a, b in self.m]; self.cum = [0]
        for a, b in self.m: self.cum.append(self.cum[-1] + b - a)
        self.L = L - self.cum[-1]
        gl = []
        for gs, ge, p in genes:
            a, b = self.f(gs), self.f(ge)
            if b > a: gl.append((a, b, p))
        gl.sort(); self.genes = gl; self.gs = [x[0] for x in gl]
        self.maxlen = max([x[1] - x[0] for x in gl], default=0)
        self.rgp = sorted((self.f(a), self.f(b)) for a, b in rgps); self.rs = [x[0] for x in self.rgp]
    def f(self, x):
        i = bisect.bisect_left(self.starts, x)
        removed = self.cum[i]
        if i > 0 and self.m[i - 1][1] > x: removed -= self.m[i - 1][1] - x
        return x - removed
    def classify(self, j):
        span = None; left = right = None; lend = -1; rstart = 1 << 60
        i = bisect.bisect_left(self.gs, j + 1) - 1
        while i >= 0 and self.gs[i] >= j - self.maxlen:
            a, b, p = self.genes[i]
            if a < j < b: span = p
            if b <= j and b > lend: lend, left = b, p
            i -= 1
        k = bisect.bisect_left(self.gs, j)
        while k < len(self.gs) and self.gs[k] < rstart:
            a, b, p = self.genes[k]
            if a >= j: rstart, right = a, p; break
            k += 1
        if span: cat = "inside_gene_" + span
        else:
            t = (left, right)
            if None in t or "other" in t: cat = "between_genes_other_or_contig_edge"
            elif t == ("persistent", "persistent"): cat = "between_genes_both_persistent"
            elif "persistent" in t: cat = "between_genes_persistent_plus_accessory"
            else: cat = "between_genes_both_accessory"
        r = bisect.bisect_right(self.rs, j) - 1
        return cat, (r >= 0 and self.rgp[r][0] <= j <= self.rgp[r][1])
CATS = ["inside_gene_persistent", "inside_gene_shell", "inside_gene_cloud", "inside_gene_other",
        "between_genes_both_persistent", "between_genes_persistent_plus_accessory",
        "between_genes_both_accessory", "between_genes_other_or_contig_edge", "in_RGP"]
def tally(items):
    t = dict.fromkeys(CATS, 0)
    for cat, ins in items: t[cat] += 1; t["in_RGP"] += ins
    return t
out = open(f"{proj}/junction_null_results.tsv", "w")
out.write("set\tstratum\tmeasure\tn_IS\tobserved\texpected_mean\texpected_2.5%\texpected_97.5%\tp_two_sided\n")
for setname in ("main_set", "sens_set"):
    sel = [r for r in iss if r[setname] == "yes" and (r["genome"], r["contig"]) in RAW]
    byc = collections.defaultdict(list)
    for r in sel: byc[(r["genome"], r["contig"])].append((int(r["start_1based"]) - 1, int(r["end"]), r["contig_rank"]))
    cuts = {k: Cut(k, [(a, b) for a, b, _ in v]) for k, v in byc.items()}
    for stratum in ("all", "chr1", "chr2"):
        obs_items, targets = [], []
        for k, v in byc.items():
            for a, b, rank in v:
                if stratum != "all" and rank != stratum: continue
                obs_items.append(cuts[k].classify(cuts[k].f(a))); targets.append(k)
        if not obs_items: continue
        obs = tally(obs_items); sims = {c: [] for c in CATS}
        for _ in range(NPERM):
            t = tally([cuts[k].classify(random.randint(0, cuts[k].L)) for k in targets])
            for c in CATS: sims[c].append(t[c])
        for c in CATS:
            v = sorted(sims[c]); m = sum(v) / len(v)
            lo, hi = v[int(0.025 * (len(v) - 1))], v[int(0.975 * (len(v) - 1))]
            ge = sum(x >= obs[c] for x in v); le = sum(x <= obs[c] for x in v)
            p = min(1.0, 2 * (min(ge, le) + 1) / (NPERM + 1))
            out.write(f"{setname}\t{stratum}\t{c}\t{len(targets)}\t{obs[c]}\t{m:.1f}\t{lo}\t{hi}\t{p:.4f}\n")
            print(f"{setname:9s} {stratum:5s} {c:42s} n={len(targets):5d} obs={obs[c]:5d} exp={m:8.1f} [{lo},{hi}] p={p:.4f}")
out.close(); print("wrote", f"{proj}/junction_null_results.tsv")
