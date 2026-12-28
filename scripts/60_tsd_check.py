import sys, csv, random, collections
proj = sys.argv[1]
DUP = "GCF_900205735.1"; K = 12
rows = [r for r in csv.DictReader(open(f"{proj}/is_pangenome.tsv"), delimiter="\t") if r["genome"] != DUP and r["main_set"] == "yes"]
bygen = collections.defaultdict(list)
for r in rows: bygen[r["genome"]].append(r)
pairs = []
for g, lst in sorted(bygen.items()):
    o2b = {}
    for line in open(f"{proj}/bedtools_out/{g}/contig_map.tsv"):
        f = line.rstrip("\n").split("\t"); o2b[f[1]] = f[0]
    seqs = {}; name = None
    for ln in open(f"{proj}/bakta_out/{g}/{g}.fna"):
        if ln.startswith(">"):
            name = ln[1:].split()[0]; seqs[name] = []
        else:
            seqs[name].append(ln.strip())
    seqs = {k: "".join(v).upper() for k, v in seqs.items()}
    for r in lst:
        c = o2b.get(r["contig"], r["contig"])
        if c not in seqs: continue
        s, e = int(r["start_1based"]) - 1, int(r["end"])
        if s < K or e + K > len(seqs[c]): continue
        pairs.append((r["family"], seqs[c][s - K:s], seqs[c][e:e + K]))
def tsd(l, rt):
    best = 0
    for k in range(1, K + 1):
        if l[-k:] == rt[:k]: best = k
    return best
rnd = random.Random(7)
byfam = collections.defaultdict(list)
for p in pairs: byfam[p[0]].append(p)
print(f"IS tested (main set, away from contig ends): {len(pairs)}")
print(f"{'family':14s} {'n':>5s} {'TSD>=4 obs':>11s} {'TSD>=4 null':>12s} {'most common TSD length (obs)':>30s}")
for fam, v in sorted(byfam.items(), key=lambda x: -len(x[1])):
    if len(v) < 30: continue
    obs = [tsd(l, r) for _, l, r in v]
    null = []
    for _ in range(20):
        sh = [x[2] for x in v]; rnd.shuffle(sh)
        null += [tsd(l, r) for (_, l, _), r in zip(v, sh)]
    o4 = sum(1 for x in obs if x >= 4) / len(obs); n4 = sum(1 for x in null if x >= 4) / len(null)
    mc = collections.Counter(x for x in obs if x >= 2).most_common(1)
    print(f"{fam:14s} {len(v):5d} {100*o4:10.1f}% {100*n4:11.1f}% {str(mc[0][0]) + ' bp (' + str(mc[0][1]) + ')' if mc else 'none':>30s}")
obs_all = [tsd(l, r) for _, l, r in pairs]
null_all = []
for _ in range(20):
    sh = [x[2] for x in pairs]; rnd.shuffle(sh)
    null_all += [tsd(l, r) for (_, l, _), r in zip(pairs, sh)]
print(f"all main-set IS: TSD of 4 bp or more in {100*sum(1 for x in obs_all if x>=4)/len(obs_all):.1f}% against {100*sum(1 for x in null_all if x>=4)/len(null_all):.1f}% for shuffled flanks")
