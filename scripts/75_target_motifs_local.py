import sys, csv, collections
import numpy as np
proj = sys.argv[1]
R = 200
K = 10
KK = 25
DUP = "GCF_900205735.1"
rng = np.random.default_rng(11)
lut = np.full(256, 4, dtype=np.uint8)
for i, ch in enumerate("ACGT"):
    lut[ord(ch)] = i
rows = [r for r in csv.DictReader(open(f"{proj}/is_pangenome.tsv"), delimiter="\t") if r["genome"] != DUP and r["main_set"] == "yes"]
bygen = collections.defaultdict(list)
for r in rows:
    bygen[r["genome"]].append(r)
def zeros(n=None):
    return np.zeros((20, 4), dtype=np.int64) if n is None else np.zeros((n, 20, 4), dtype=np.int64)
obs = {"all": collections.defaultdict(zeros), "col": collections.defaultdict(zeros)}
nul = {"all": collections.defaultdict(lambda: zeros(R)), "col": collections.defaultdict(lambda: zeros(R))}
nsite = {"all": collections.Counter(), "col": collections.Counter()}
seen = set()
offs = np.arange(-K, K)
rr = np.arange(R)[:, None]
jj = np.arange(20)[None, :]
used = 0
import os
NW = int(os.environ.get("NULLW", "2000"))
MINGAP = 200
ivcache = {}
for g, lst in sorted(bygen.items()):
    o2b = {}
    for line in open(f"{proj}/bedtools_out/{g}/contig_map.tsv"):
        f = line.rstrip("\n").split("\t")
        o2b[f[1]] = f[0]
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
        win = np.concatenate([left[-K:], right[:K]])
        key = (fam, left.tobytes(), right.tobytes())
        keep = key not in seen
        seen.add(key)
        key_c = (g, c)
        if key_c not in ivcache:
            ivcache[key_c] = np.array([(int(q["start_1based"]) - 1, int(q["end"])) for q in lst if o2b.get(q["contig"], q["contig"]) == c], dtype=np.int64).reshape(-1, 2)
        iv = ivcache[key_c]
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
        sets = ["all"] + (["col"] if keep else [])
        for st in sets:
            nsite[st][fam] += 1
            obs[st][fam][np.arange(20), win] += 1
            np.add.at(nul[st][fam], (np.broadcast_to(rr, w.shape)[ok], np.broadcast_to(jj, w.shape)[ok], w[ok]), 1)
        used += 1
print(f"local null: random windows {MINGAP}-{NW} bp either side of each IS\nIS used (main set, at least {KK} bp from a contig end, no ambiguous bases): {used}")
def pool(n):
    right = n[..., 10:20, :]
    left = n[..., 9::-1, :][..., ::-1]
    return right + left
def info(pooled, q):
    tot = pooled.sum(axis=-1, keepdims=True)
    pr = pooled / np.maximum(tot, 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.where(pr > 0, pr * np.log2(pr / q), 0.0)
    return t.sum(axis=-1)
out = open(f"{proj}/motif_target_site_profile_local.tsv", "w")
out.write("set\tfamily\tn_sites\tdistance_bp\tpA\tpC\tpG\tpT\tbits_obs\tbits_null_mean\n")
res = []
for st in ("col", "all"):
    for fam in nsite[st]:
        if nsite[st][fam] < 30:
            continue
        po = pool(obs[st][fam])
        pn = pool(nul[st][fam])
        tot = nul[st][fam].sum(axis=(0, 1)).astype(float)
        q = (tot + tot[::-1]) / (2 * tot.sum())
        io = info(po, q)
        inull = info(pn, q)
        for d in range(10):
            fr = po[d] / po[d].sum()
            out.write(f"{st}\t{fam}\t{nsite[st][fam]}\t{d+1}\t{fr[0]:.4f}\t{fr[1]:.4f}\t{fr[2]:.4f}\t{fr[3]:.4f}\t{io[d]:.4f}\t{inull[:, d].mean():.4f}\n")
        o4, n4 = io[:4].sum(), inull[:, :4].sum(axis=1)
        o10, n10 = io.sum(), inull.sum(axis=1)
        p4 = (1 + (n4 >= o4).sum()) / (1 + R)
        p10 = (1 + (n10 >= o10).sum()) / (1 + R)
        cons = ""
        for d in range(8):
            fr = po[d] / po[d].sum()
            b = int(np.argmax(fr))
            cons += "ACGT"[b] if fr[b] >= 0.5 else ("acgt"[b] if fr[b] >= 0.4 else "n")
        res.append((st, fam, nsite[st][fam], o4, n4.mean(), np.percentile(n4, 95), p4, o10, n10.mean(), p10, cons))
out.close()
for st, title in (("col", "one IS per distinct 25-bp-flank site (inherited copies collapsed)"), ("all", "all IS")):
    print(f"\n{title}")
    print(f"{'family':12s} {'n':>5s} {'bits d1-4':>10s} {'null mean':>10s} {'null 95%':>9s} {'p':>7s} {'bits d1-10':>11s} {'null mean':>10s} {'p':>7s}  consensus d1-8")
    for x in sorted((x for x in res if x[0] == st), key=lambda x: -x[2]):
        print(f"{x[1]:12s} {x[2]:5d} {x[3]:10.3f} {x[4]:10.3f} {x[5]:9.3f} {x[6]:7.3f} {x[7]:11.3f} {x[8]:10.3f} {x[9]:7.3f}  {x[10]}")
print(f"\nwrote {proj}/motif_target_site_profile_local.tsv")
