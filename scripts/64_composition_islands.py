import sys, os, csv, collections
import numpy as np
proj, outdir, q = sys.argv[1], sys.argv[2], float(sys.argv[3])
DUP = "GCF_900205735.1"; B = 2000; W = 5
os.makedirs(outdir, exist_ok=True)
outf = f"{outdir}/regions_of_genomic_plasticity.tsv"
if os.path.exists(outf): sys.exit("already exists, not overwriting: " + outf)
isrows = collections.defaultdict(list)
for r in csv.DictReader(open(f"{proj}/is_pangenome.tsv"), delimiter="\t"):
    if r["genome"] != DUP: isrows[r["genome"]].append(r)
rgp = collections.defaultdict(list)
rf = f"{proj}/ppanggolin_out_unique/regions_of_genomic_plasticity.tsv"
if os.path.exists(rf):
    for r in csv.DictReader(open(rf), delimiter="\t"):
        rgp[(r["genome"], r["contig"])].append((int(r["start"]) - 1, int(r["stop"])))
lut = np.full(256, 4, dtype=np.int64)
for i, c in enumerate(b"ACGT"): lut[c] = i
genomes = sorted(d for d in os.listdir(f"{proj}/bakta_out") if d.startswith("GCF_") and os.path.isdir(f"{proj}/bakta_out/{d}") and d != DUP)
rows = []; tot_len = tot_isl = 0; ov_isl_rgp = ov_rgp_isl = tot_rgp = 0; nisl = 0
for g in genomes:
    o2b = {}
    for line in open(f"{proj}/bedtools_out/{g}/contig_map.tsv"):
        f = line.rstrip("\n").split("\t"); o2b[f[1]] = f[0]
    seqs = {}; name = None
    for ln in open(f"{proj}/bakta_out/{g}/{g}.fna"):
        if ln.startswith(">"):
            name = ln[1:].split()[0]; seqs[name] = []
        else:
            seqs[name].append(ln.strip())
    mask = collections.defaultdict(list)
    for r in isrows.get(g, []):
        c = o2b.get(r["contig"], r["contig"]); mask[c].append((int(r["start_1based"]) - 1, int(r["end"])))
    win = []
    for c, parts in seqs.items():
        s = "".join(parts).upper().encode()
        L = len(s)
        if L < (W + 2) * B: continue
        a = lut[np.frombuffer(s, dtype=np.uint8)]
        bad = (a > 3)
        for x, y in mask.get(c, []): bad[max(x, 0):y] = True
        a2 = np.where(a > 3, 0, a)
        k = a2[:-3] * 64 + a2[1:-2] * 16 + a2[2:-1] * 4 + a2[3:]
        kbad = bad[:-3] | bad[1:-2] | bad[2:-1] | bad[3:]
        nb = L // B
        counts = np.zeros((nb, 256), dtype=np.float64); gcn = np.zeros(nb); vn = np.zeros(nb)
        for i in range(nb):
            seg = k[i * B:(i + 1) * B - 3]; sb = kbad[i * B:(i + 1) * B - 3]
            v = seg[~sb]
            counts[i] = np.bincount(v, minlength=256)
        cum = np.vstack([np.zeros(256), np.cumsum(counts, axis=0)])
        prof = cum[-1] / max(cum[-1].sum(), 1)
        for i in range(0, nb - W + 1):
            wc = cum[i + W] - cum[i]; n = wc.sum()
            if n < 5000: continue
            win.append((c, i * B, (i + W) * B, float(np.abs(wc / n - prof).sum())))
    if not win: continue
    sc = np.array([w[3] for w in win]); thr = np.quantile(sc, q)
    flag = collections.defaultdict(list)
    for c, s0, e0, sv in win:
        if sv >= thr: flag[c].append((s0, e0))
    gl = sum(len(v) for v in ["".join(p) for p in seqs.values()])
    ci = 0
    for c, iv in flag.items():
        iv.sort(); merged = []
        for a0, b0 in iv:
            if merged and a0 <= merged[-1][1]: merged[-1][1] = max(merged[-1][1], b0)
            else: merged.append([a0, b0])
        for a0, b0 in merged:
            rows.append((f"{g}_{c}_COMP_{ci}", g, c, a0 + 1, b0)); ci += 1; nisl += 1
            tot_isl += b0 - a0
            for ra, rb in rgp.get((g, c), []):
                ov_isl_rgp += max(0, min(b0, rb) - max(a0, ra))
        for ra, rb in rgp.get((g, c), []):
            tot_rgp += rb - ra
            for a0, b0 in merged:
                ov_rgp_isl += max(0, min(b0, rb) - max(a0, ra))
    tot_len += gl
with open(outf, "w") as fo:
    fo.write("region\tgenome\tcontig\tstart\tstop\n")
    for r in rows: fo.write("\t".join(str(x) for x in r) + "\n")
print(f"genomes: {len(genomes)}; composition islands: {nisl}; bases flagged: {100*tot_isl/tot_len:.1f}% of all genome sequence")
if tot_rgp:
    print(f"share of composition-island bases that lie inside an original RGP: {100*ov_isl_rgp/tot_isl:.1f}%")
    print(f"share of original RGP bases that lie inside a composition island: {100*ov_rgp_isl/tot_rgp:.1f}%")
print("written:", outf)
