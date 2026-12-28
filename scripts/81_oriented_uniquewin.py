import sys, os, csv, collections
import numpy as np
proj = sys.argv[1]
R = 200
K = 10
KK = 25
NW = int(os.environ.get("NULLW", "2000"))
MINGAP = 200
DUP = "GCF_900205735.1"
rng = np.random.default_rng(11)
lut = np.full(256, 4, dtype=np.uint8)
for i, ch in enumerate("ACGT"):
    lut[ord(ch)] = i
rows = [r for r in csv.DictReader(open(f"{proj}/is_pangenome.tsv"), delimiter="\t") if r["genome"] != DUP and r["main_set"] == "yes"]
bygen = collections.defaultdict(list)
for r in rows:
    bygen[r["genome"]].append(r)
obs = collections.defaultdict(lambda: np.zeros((20, 4), dtype=np.int64))
nul = collections.defaultdict(lambda: np.zeros((R, 20, 4), dtype=np.int64))
cnt = collections.defaultdict(collections.Counter)
seen = set()
wins = collections.defaultdict(collections.Counter)
offs = np.arange(-K, K)
rr = np.arange(R)[:, None]
jj = np.arange(20)[None, :]
ivcache = {}
for g, lst in sorted(bygen.items()):
    o2b = {}
    for line in open(f"{proj}/bedtools_out/{g}/contig_map.tsv"):
        f = line.rstrip("\n").split("\t")
        o2b[f[1]] = f[0]
    strands = collections.defaultdict(set)
    for line in open(f"{proj}/bedtools_out/{g}/is_x_isowngenes.tsv"):
        f = line.rstrip("\n").split("\t")
        if len(f) > 15 and "ransposase" in f[15] and f[14] in ("+", "-"):
            strands[f[3]].add(f[14])
    seqs = {}
    name = None
    for ln in open(f"{proj}/bakta_out/{g}/{g}.fna"):
        if ln.startswith(">"):
            name = ln[1:].split()[0]
            seqs[name] = []
        else:
            seqs[name].append(ln.strip())
    enc = {k: lut[np.frombuffer("".join(v).upper().encode(), dtype=np.uint8)] for k, v in seqs.items()}
    for r in sorted(lst, key=lambda x: x["is_id"]):
        c = o2b.get(r["contig"], r["contig"])
        if c not in enc:
            continue
        e_arr = enc[c]
        s, e = int(r["start_1based"]) - 1, int(r["end"])
        if s < KK or e + KK > len(e_arr):
            continue
        left, right = e_arr[s - KK:s], e_arr[e:e + KK]
        if left.max() > 3 or right.max() > 3:
            continue
        fam = r["family"]
        cnt[fam]["tested"] += 1
        if (g, c) not in ivcache:
            ivcache[(g, c)] = np.array([(int(q["start_1based"]) - 1, int(q["end"])) for q in lst if o2b.get(q["contig"], q["contig"]) == c], dtype=np.int64).reshape(-1, 2)
        iv0 = ivcache[(g, c)]
        other = ~((iv0[:, 0] == s) & (iv0[:, 1] == e))
        if (other & (iv0[:, 0] < e + KK) & (iv0[:, 1] > s - KK)).any():
            cnt[fam]["next_to_other_IS"] += 1
            continue
        st = strands.get(r["is_id"], set())
        if len(st) == 0:
            cnt[fam]["no_transposase_gene"] += 1
            continue
        if len(st) > 1:
            cnt[fam]["conflicting_strands"] += 1
            continue
        cnt[fam]["oriented"] += 1
        w0 = np.concatenate([left[-K:], right[:K]])
        if next(iter(st)) == "-":
            w0 = 3 - w0[::-1]
        key = (fam, w0.tobytes())
        if key in seen:
            continue
        seen.add(key)
        cnt[fam]["distinct_sites"] += 1
        win = np.concatenate([left[-K:], right[:K]])
        if next(iter(st)) == "-":
            win = 3 - win[::-1]
        wins[fam][win.tobytes()] += 1
        if (g, c) not in ivcache:
            ivcache[(g, c)] = np.array([(int(q["start_1based"]) - 1, int(q["end"])) for q in lst if o2b.get(q["contig"], q["contig"]) == c], dtype=np.int64).reshape(-1, 2)
        iv = ivcache[(g, c)]
        L = len(e_arr)
        p = np.empty(0, dtype=np.int64)
        for _try in range(10):
            side = rng.choice([-1, 1], size=R)
            dist = rng.integers(MINGAP, NW + 1, size=R)
            cand = np.where(side < 0, s - dist, e + dist)
            good = (cand >= KK) & (cand <= L - KK)
            good &= ~((cand[:, None] - K < iv[None, :, 1]) & (cand[:, None] + K > iv[None, :, 0])).any(axis=1)
            p = np.concatenate([p, cand[good]])
            if len(p) >= R:
                break
        if len(p) == 0:
            continue
        p = np.resize(p, R)
        w = e_arr[p[:, None] + offs[None, :]]
        ok = w.max(axis=1) <= 3
        flip = rng.random(R) < 0.5
        w = np.where(flip[:, None], 3 - w[:, ::-1], w)
        obs[fam][np.arange(20), win] += 1
        np.add.at(nul[fam], (np.broadcast_to(rr, w.shape)[ok], np.broadcast_to(jj, w.shape)[ok], w[ok]), 1)
tot_n = sum(v["tested"] for v in cnt.values())
tot_o = sum(v["oriented"] for v in cnt.values())
tot_none = sum(v["no_transposase_gene"] for v in cnt.values())
tot_conf = sum(v["conflicting_strands"] for v in cnt.values())
print("excluded because another IS lies within 25 bp:", sum(v["next_to_other_IS"] for v in cnt.values()), {f: v["next_to_other_IS"] for f, v in cnt.items() if v["next_to_other_IS"]})
print(f"IS tested: {tot_n}; oriented by a transposase gene: {tot_o}; no transposase gene: {tot_none}; conflicting strands: {tot_conf}")
def info(counts, q):
    tot = counts.sum(axis=-1, keepdims=True)
    pr = counts / np.maximum(tot, 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.where(pr > 0, pr * np.log2(pr / q), 0.0)
    return t.sum(axis=-1)
labels = [f"L{10 - i}" for i in range(10)] + [f"R{i + 1}" for i in range(10)]
out = open(f"{proj}/motif_oriented_uniquewin_profile.tsv", "w")
out.write("family\tn_sites\tposition\tpA\tpC\tpG\tpT\tbits_obs\tbits_null_mean\n")
print(f"\n{'family':12s} {'IS':>5s} {'orient':>7s} {'sites':>6s} {'bits 4+4':>9s} {'null':>6s} {'null95':>7s} {'p':>6s} {'bits 10+10':>11s} {'null':>6s} {'p':>6s}  consensus left | right        strongest positions")
for fam in sorted(cnt, key=lambda x: -cnt[x]["distinct_sites"]):
    n = cnt[fam]["distinct_sites"]
    if n < 30:
        continue
    po, pn = obs[fam], nul[fam]
    tot = pn.sum(axis=(0, 1)).astype(float)
    q = (tot + tot[::-1]) / (2 * tot.sum())
    io, inull = info(po, q), info(pn, q)
    for j in range(20):
        fr = po[j] / po[j].sum()
        out.write(f"{fam}\t{n}\t{labels[j]}\t{fr[0]:.4f}\t{fr[1]:.4f}\t{fr[2]:.4f}\t{fr[3]:.4f}\t{io[j]:.4f}\t{inull[:, j].mean():.4f}\n")
    o8, n8 = io[6:14].sum(), inull[:, 6:14].sum(axis=1)
    o20, n20 = io.sum(), inull.sum(axis=1)
    p8 = (1 + (n8 >= o8).sum()) / (1 + R)
    p20 = (1 + (n20 >= o20).sum()) / (1 + R)
    cons = ""
    for j in range(20):
        fr = po[j] / po[j].sum()
        b = int(np.argmax(fr))
        cons += "ACGT"[b] if fr[b] >= 0.5 else ("acgt"[b] if fr[b] >= 0.4 else "n")
        if j == 9:
            cons += "|"
    top = sorted(range(20), key=lambda j: -io[j])[:3]
    tp = " ".join(f"{labels[j]}:{'ACGT'[int(np.argmax(po[j]))]}{po[j].max() / po[j].sum():.2f}" for j in top if io[j] >= 0.2)
    print(f"{fam:12s} {cnt[fam]['tested']:5d} {cnt[fam]['oriented']:7d} {n:6d} {o8:9.3f} {n8.mean():6.3f} {np.percentile(n8, 95):7.3f} {p8:6.3f} {o20:11.3f} {n20.mean():6.3f} {p20:6.3f}  {cons:21s} {tp}")
out.close()
print("\ndistinct oriented 20-bp windows per family, and the commonest windows (left|right)")
for fam in sorted(cnt, key=lambda x: -cnt[x]["distinct_sites"]):
    if cnt[fam]["distinct_sites"] < 30:
        continue
    cm = wins[fam].most_common(3)
    ws = "  ".join("".join("ACGT"[b] for b in w[:10]) + "|" + "".join("ACGT"[b] for b in w[10:]) + f" x{k}" for w, k in cm)
    print(f"{fam:12s} {len(wins[fam]):5d} distinct of {sum(wins[fam].values()):5d}   {ws}")
print(f"\nwrote {proj}/motif_oriented_uniquewin_profile.tsv")
