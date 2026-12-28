import sys, csv, collections, random
mode, proj = sys.argv[1], sys.argv[2]
DUP = "GCF_900205735.1"; K = 12
vc = f"{proj}/validation_checks"
if mode == "extract":
    rows = [r for r in csv.DictReader(open(f"{proj}/is_pangenome.tsv"), delimiter="\t") if r["genome"] != DUP]
    bygen = collections.defaultdict(list)
    for r in rows: bygen[r["genome"]].append(r)
    fo = open(f"{vc}/isescan_IS.fna", "w"); ft = open(f"{vc}/isescan_IS_flanks.tsv", "w")
    ft.write("genome\tis_id\tleft12\tright12\n"); n = 0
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
            fo.write(f">{g}|{r['is_id']}|{r['family']}\n{seqs[c][s:e]}\n"); n += 1
            if s >= K and e + K <= len(seqs[c]):
                ft.write(f"{g}\t{r['is_id']}\t{seqs[c][s-K:s]}\t{seqs[c][e:e+K]}\n")
    fo.close(); ft.close()
    print("IS sequences written:", n, "->", f"{vc}/isescan_IS.fna")
else:
    hits = sys.argv[3]
    isf = {}
    for r in csv.DictReader(open(sys.argv[4])):
        dr = r["DR"].strip()
        isf[r["Name"]] = (r["Family"].strip().upper(), int(dr) if dr.isdigit() else None)
    best = {}
    for ln in open(hits):
        f = ln.rstrip("\n").split("\t")
        q, s, pid, aln, qlen, slen, bit = f[0], f[1], float(f[2]), int(f[3]), int(f[4]), int(f[5]), float(f[6])
        if q not in best or bit > best[q][0]: best[q] = (bit, s, pid, aln, qlen, slen)
    allq = {}; name = None
    for ln in open(f"{vc}/isescan_IS.fna"):
        if ln.startswith(">"): name = ln[1:].strip(); allq[name] = 0
        else: allq[name] += len(ln.strip())
    fl = {}
    for r in csv.DictReader(open(f"{vc}/isescan_IS_flanks.tsv"), delimiter="\t"): fl[(r["genome"], r["is_id"])] = (r["left12"], r["right12"])
    out = open(f"{vc}/isfinder_per_IS.tsv", "w")
    out.write("genome\tis_id\tisescan_family\tisfinder_hit\tisfinder_family\tpident\tqcov\tmatch\tconcordant\tisfinder_DR\n")
    stats = collections.defaultdict(lambda: [0, 0, 0]); tot = [0, 0, 0]; disc = collections.Counter(); drrows = []
    for q, L in allq.items():
        g, i, fam = q.split("|")
        b = best.get(q)
        hit = "none"; hf = "NA"; pid = 0.0; qc = 0.0; mt = False; cc = False; dr = None
        if b:
            _, s, pid, aln, qlen, slen = b
            name_ = s.split("_")[0]; hf = isf.get(name_, (s.split("_")[1].upper() if "_" in s else "NA", None))[0]; dr = isf.get(name_, (None, None))[1]
            qc = aln / L; hit = name_
            mt = pid >= 80 and qc >= 0.5
            cc = mt and (hf == fam.upper().replace("/", "/"))
        out.write(f"{g}\t{i}\t{fam}\t{hit}\t{hf}\t{pid:.1f}\t{qc:.2f}\t{mt}\t{cc}\t{dr}\n")
        stats[fam][0] += 1; stats[fam][1] += mt; stats[fam][2] += cc
        tot[0] += 1; tot[1] += mt; tot[2] += cc
        if mt and not cc: disc[(fam, hf)] += 1
        if mt and dr and 2 <= dr <= K and (g, i) in fl: drrows.append((dr,) + fl[(g, i)])
    out.close()
    print(f"IS searched: {tot[0]}")
    print(f"with an ISfinder match (80% identity or more over at least half of the IS): {tot[1]} ({100*tot[1]/tot[0]:.1f}%)")
    print(f"of those, same family name as ISEScan: {tot[2]} ({100*tot[2]/max(tot[1],1):.1f}%)")
    print(f"{'ISEScan family':14s} {'n':>5s} {'matched':>9s} {'same family':>12s}")
    for fam, (n, m, c) in sorted(stats.items(), key=lambda x: -x[1][0]):
        if n >= 30: print(f"{fam:14s} {n:5d} {100*m/n:8.1f}% {100*c/max(m,1):11.1f}%")
    print("most common disagreements (ISEScan family, ISfinder family, count):")
    for (a, b), n in disc.most_common(8): print(f"  {a} / {b}: {n}")
    rnd = random.Random(5)
    def ok(dr, l, r): return l[-dr:] == r[:dr]
    obs = sum(ok(d, l, r) for d, l, r in drrows)
    null = 0
    for _ in range(20):
        rr = [x[2] for x in drrows]; rnd.shuffle(rr)
        null += sum(ok(d, l, r2) for (d, l, _), r2 in zip(drrows, rr))
    if drrows:
        print(f"IS whose ISfinder match lists a direct repeat of 2 to 12 bp: {len(drrows)}; the flanks show a repeat of exactly that length in {100*obs/len(drrows):.1f}% against {100*null/(20*len(drrows)):.1f}% for shuffled flanks")
    print("written:", f"{vc}/isfinder_per_IS.tsv")
