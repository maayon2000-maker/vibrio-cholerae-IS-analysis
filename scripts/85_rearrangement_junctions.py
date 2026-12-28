import sys, csv, collections, random, os
proj = sys.argv[1]
COL = os.environ.get("CLUCOL", "cluster_ANI99.9")
MINGRP = int(os.environ.get("MINGRP", "3"))
NPERM = int(os.environ.get("NPERM", "1000"))
MINCORE = int(os.environ.get("MINCORE", "50"))
SKIP = {"GCF_000969235.1", "GCF_000969265.1", "GCF_003574155.1", "GCF_055389885.1"}
BINS = [(0, 1000), (1000, 5000), (5000, 20000), (20000, 10**9)]
def binof(x):
    for i, (lo, hi) in enumerate(BINS):
        if lo <= x < hi:
            return i
clu = {}
for r in csv.DictReader(open(f"{proj}/vibrio_ANI_clusters.csv")):
    clu[r["genome"]] = r[COL]
genomes = [g for g in clu if os.path.isdir(f"{proj}/bedtools_out/{g}")]
print("genomes with gene files:", len(genomes), "of", len(clu))
genes = {}
clen = {}
g_of_gene = {}
for g in genomes:
    for line in open(f"{proj}/bedtools_out/{g}/contig_map.tsv"):
        f = line.rstrip("\n").split("\t")
        clen[(g, f[1])] = int(f[2])
    d = collections.defaultdict(list)
    for line in open(f"{proj}/bedtools_out/{g}/genes_all.bed"):
        f = line.rstrip("\n").split("\t")
        d[f[0]].append((int(f[1]) + 1, int(f[2]), f[3], f[7]))
        g_of_gene[f[3]] = g
    genes[g] = d
core_ex = set(l.strip() for l in open(f"{proj}/ppanggolin_out_unique/partitions/exact_core.txt") if l.strip())
cnt = collections.defaultdict(lambda: collections.Counter())
fam_of_gene = {}
for line in open(f"{proj}/ppanggolin_out_unique/gene_families.tsv"):
    f = line.rstrip("\n").split("\t")
    if f[0] in core_ex and f[1] in g_of_gene:
        cnt[f[0]][g_of_gene[f[1]]] += 1
        fam_of_gene[f[1]] = f[0]
have = set(g for fam in cnt for g in cnt[fam])
genomes = [g for g in genomes if g in have]
print("genomes present in the family file:", len(genomes))
single = set(fam for fam in cnt if len(cnt[fam]) == len(genomes) and all(v == 1 for v in cnt[fam].values()))
print("exact-core families:", len(core_ex), "| single-copy core families used:", len(single))
isrows = collections.defaultdict(list)
for r in csv.DictReader(open(f"{proj}/is_pangenome.tsv"), delimiter="\t"):
    if r["main_set"].strip().lower() in ("yes", "true", "1"):
        isrows[(r["genome"], r["contig"])].append((int(r["start_1based"]), int(r["end"]), r["family"]))
adj = {}
nis_matched = 0
nis_total = sum(len(v) for v in isrows.values())
for g in genomes:
    if g in SKIP:
        continue
    adj[g] = {}
    for c, gl in genes[g].items():
        core = sorted((s, e, fam_of_gene[i]) for s, e, i, t in gl if i in fam_of_gene and fam_of_gene[i] in single)
        if len(core) < MINCORE:
            continue
        L = clen.get((g, c), 0)
        rr = [(s, e) for s, e, i, t in gl if "rRNA" in t]
        iss = isrows.get((g, c), [])
        nis_matched += len(iss)
        n = len(core)
        for i in range(n):
            a, b = core[i], core[(i + 1) % n]
            if i < n - 1:
                iv = [(a[1] + 1, b[0] - 1)]
                gl_len = b[0] - a[1] - 1
            else:
                iv = [(a[1] + 1, L), (1, b[0] - 1)]
                gl_len = L - a[1] + b[0] - 1
            iv = [(lo, hi) for lo, hi in iv if lo <= hi]
            ish = sorted(set(f for s, e, f in iss for lo, hi in iv if s <= hi and e >= lo))
            rrh = any(s <= hi and e >= lo for s, e in rr for lo, hi in iv)
            adj[g][tuple(sorted((a[2], b[2])))] = (c, max(gl_len, 0), ish, rrh)
print("IS rows matched to a replicon with enough core genes:", nis_matched, "of", nis_total)
grp = collections.defaultdict(list)
for g in adj:
    grp[clu[g]].append(g)
used = {k: sorted(v) for k, v in grp.items() if len(v) >= MINGRP}
print("groups with at least", MINGRP, "genomes:", len(used), "| genomes in them:", sum(len(v) for v in used.values()))
events = []
pool_g = collections.defaultdict(list)
pool_a = collections.defaultdict(list)
pergenome = []
for k, gl in used.items():
    c = collections.Counter(p for g in gl for p in adj[g])
    cons = set(p for p, v in c.items() if v > len(gl) / 2)
    for g in gl:
        for p, (ct, ln, ish, rrh) in adj[g].items():
            if p in cons:
                pool_g[(g, binof(ln))].append((bool(ish), rrh))
                pool_a[binof(ln)].append((bool(ish), rrh))
    seen = {}
    for g in gl:
        for p, (ct, ln, ish, rrh) in adj[g].items():
            if p not in cons:
                pergenome.append((g, p, ln, bool(ish), rrh))
                if p not in seen:
                    seen[p] = g
                    events.append((k, g, p, ct, ln, ish, rrh, c[p], len(gl)))
print("novel adjacencies, per genome (not collapsed):", len(pergenome), "| collapsed rearrangement junction events:", len(events))
w = open(f"{proj}/rearrangement_junctions.tsv", "w")
w.write("group\tgenome\tfamily_pair\treplicon\tgap_bp\tIS_in_gap\tIS_families\trRNA_in_gap\tgenomes_with_junction\tgroup_size\n")
for k, g, p, ct, ln, ish, rrh, nc, ng in events:
    w.write(f"{k}\t{g}\t{p[0]}|{p[1]}\t{ct}\t{ln}\t{bool(ish)}\t{','.join(ish) or '-'}\t{rrh}\t{nc}\t{ng}\n")
w.close()
def test(ev, label, idx):
    obs = sum(1 for e in ev if e[idx])
    prob = []
    pools = []
    for e in ev:
        b = binof(e[2])
        pl = pool_g.get((e[0], b)) or pool_a[b]
        pools.append(pl)
        prob.append(sum(1 for x in pl if x[0 if idx == 3 else 1]) / len(pl))
    exp = sum(prob)
    random.seed(1)
    ge = 0
    for _ in range(NPERM):
        s = sum(1 for pl in pools if random.choice(pl)[0 if idx == 3 else 1])
        if s >= obs:
            ge += 1
    p = (ge + 1) / (NPERM + 1)
    print(f"{label:34s} events {len(ev):5d}  observed {obs:4d} ({100*obs/max(len(ev),1):5.1f}%)  expected {exp:7.1f} ({100*exp/max(len(ev),1):5.1f}%)  ratio {obs/exp if exp else float('nan'):5.2f}  p {p:.3f}")
ev1 = [(e[1], e[2], e[4], e[5] and True or False, e[6]) for e in events]
ev2 = [(g, p, ln, i, r) for g, p, ln, i, r in pergenome]
print()
test(ev1, "collapsed events: IS in gap", 3)
test(ev1, "collapsed events: rRNA in gap", 4)
test(ev2, "per genome: IS in gap", 3)
test(ev2, "per genome: rRNA in gap", 4)
print()
print("gap-length bins (collapsed events): bin, events, with IS, baseline share of conserved adjacencies with IS")
for i, (lo, hi) in enumerate(BINS):
    sel = [e for e in ev1 if binof(e[2]) == i]
    base = pool_a[i]
    print(f"  {lo}-{hi if hi < 10**9 else 'up'} bp: {len(sel)} events, {sum(1 for e in sel if e[3])} with IS, baseline {100*sum(1 for x in base if x[0])/max(len(base),1):.1f}% of {len(base)}")
