import sys, glob, csv, collections, os
proj = sys.argv[1]
OLD = sys.argv[3] if len(sys.argv) > 3 else f"{proj}/ppanggolin_out_unique"
NEW = sys.argv[2] if len(sys.argv) > 2 else f"{proj}/ppanggolin_out_noIS_run2"
REM = sys.argv[4] if len(sys.argv) > 4 else f"{proj}/noIS_removed_genes.tsv"
OUT = sys.argv[5] if len(sys.argv) > 5 else f"{proj}/noIS_rgp_comparison_v2.tsv"

# contig lengths: ##sequence-region line if present, else the largest feature end seen on that contig
clen = {}; src = collections.Counter()
for ln in open(f"{proj}/ppanggolin_gff_unique.list"):
    if not ln.strip(): continue
    name, path = ln.rstrip("\n").split("\t")[:2]
    seqreg, mx = {}, collections.defaultdict(int)
    for l in open(path):
        if l.startswith("##sequence-region"):
            p = l.split(); seqreg[p[1]] = int(p[3])
        elif l.startswith("#") : continue
        elif l.startswith(">"): break
        else:
            f = l.split("\t")
            if len(f) > 5:
                try: mx[f[0]] = max(mx[f[0]], int(f[4]))
                except ValueError: pass
    for c in set(seqreg) | set(mx):
        if c in seqreg: clen[(name, c)] = seqreg[c]; src["##sequence-region"] += 1
        else: clen[(name, c)] = mx[c]; src["last feature end (approximate)"] += 1
print("contig lengths taken from:", dict(src))

def find_rgp(folder):
    c = sorted(glob.glob(f"{folder}/*plasticity*.tsv")); return c[0] if c else None

nwrap = collections.Counter()
def read_rgp(path, tag):
    d = collections.defaultdict(list)
    with open(path) as f:
        rd = csv.DictReader(f, delimiter="\t"); cols = rd.fieldnames
        low = {c.lower(): c for c in cols}
        gc = low.get("genome") or low.get("organism"); cc = low.get("contig")
        sc = low.get("start"); ec = low.get("stop") or low.get("end")
        if not all([gc, cc, sc, ec]):
            print("COLUMNS NOT RECOGNISED in", path); print("header:", cols); return None
        n = 0
        for r in rd:
            s, e = int(r[sc]), int(r[ec]); n += 1; k = (r[gc], r[cc])
            if s <= e: d[k].append((s, e))
            else:
                L = clen.get(k)
                if L is None: print("no contig length for", k, "- skipped"); continue
                nwrap[tag] += 1
                d[k].extend([(s, L), (1, e)])      # region crossing the contig start (circular contig)
    return d, n

def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]: out[-1] = (out[-1][0], max(out[-1][1], e))
        else: out.append((s, e))
    return out
def subtract(a, b):
    out = []
    for s, e in a:
        cur = s
        for bs, be in b:
            if be < cur or bs > e: continue
            if bs > cur: out.append((cur, bs - 1))
            cur = max(cur, be + 1)
            if cur > e: break
        if cur <= e: out.append((cur, e))
    return out
def inter_len(a, b):
    i = j = tot = 0
    while i < len(a) and j < len(b):
        lo = max(a[i][0], b[j][0]); hi = min(a[i][1], b[j][1])
        if hi >= lo: tot += hi - lo + 1
        if a[i][1] < b[j][1]: i += 1
        else: j += 1
    return tot
def length(a): return sum(e - s + 1 for s, e in a)

po, pn = find_rgp(OLD), find_rgp(NEW)
print("old RGP file:", po); print("new RGP file:", pn)
if not po or not pn: raise SystemExit("RGP file not found")
ro = read_rgp(po, "old"); rn = read_rgp(pn, "new")
if ro is None or rn is None: raise SystemExit
old, n_old = ro; new, n_new = rn
print("RGPs crossing a contig start (wrap-around):", dict(nwrap))

rem = collections.defaultdict(list)
for i, ln in enumerate(open(REM)):
    if i == 0: continue
    g, c, s, e, gid, prod = ln.rstrip("\n").split("\t"); rem[(g, c)].append((int(s), int(e)))
def inside(x, iv): return any(s <= x <= e for s, e in iv)

total_bp = sum(clen.values())
bp_old = bp_new = old_kept = oex = nex = 0; c = collections.Counter()
for k in set(old) | set(new) | set(rem):
    mo = merge(old.get(k, [])); mn = merge(new.get(k, [])); mr = merge(rem.get(k, []))
    bp_old += length(mo); bp_new += length(mn)
    a = subtract(mo, mr); b = subtract(mn, mr)
    oex += length(a); nex += length(b); old_kept += inter_len(a, b)
    for s, e in rem.get(k, []):
        mid = (s + e) // 2; io = inside(mid, mo); inn = inside(mid, mn)
        c["removed genes"] += 1; c["in old RGP"] += io; c["in new RGP"] += inn
        c["in old RGP and still in new RGP"] += (io and inn)
        c["in old RGP but NOT in new RGP"] += (io and not inn)
        c["not in old RGP but in new RGP"] += ((not io) and inn)

print(f"RGPs: old {n_old}, new {n_new}")
print(f"all contigs together: {total_bp:,} bp")
print(f"RGP bases: old {bp_old:,} bp ({100*bp_old/total_bp:.2f}% of all bases), new {bp_new:,} bp ({100*bp_new/total_bp:.2f}%), change {100*(bp_new-bp_old)/max(bp_old,1):+.2f}%")
print("Comparison on bases left after masking the removed IS genes:")
print(f"  old RGP bases {oex:,} bp; new RGP bases {nex:,} bp")
print(f"  share of old RGP bases still in an RGP in the new run: {100*old_kept/max(oex,1):.2f}%")
print(f"  share of new RGP bases that were already RGP in the old run: {100*old_kept/max(nex,1):.2f}%")
print("Removed IS-named genes (position = gene midpoint):")
R = c["removed genes"]
for k in ["removed genes","in old RGP","in new RGP","in old RGP and still in new RGP","in old RGP but NOT in new RGP","not in old RGP but in new RGP"]:
    v = c[k]; print(f"  {k}: {v}" + (f"  ({100*v/R:.1f}% of removed genes)" if k != "removed genes" and R else ""))
if c["in old RGP"]: print(f"  of the removed genes that sat in an old RGP, share still inside an RGP: {100*c['in old RGP and still in new RGP']/c['in old RGP']:.1f}%")
with open(OUT, "w") as fo:
    fo.write("metric\tvalue\n")
    for k, v in [("rgps_old", n_old), ("rgps_new", n_new), ("total_bp", total_bp), ("rgp_bp_old", bp_old), ("rgp_bp_new", bp_new),
                 ("old_bp_masked", oex), ("new_bp_masked", nex), ("old_bp_kept", old_kept)] + list(c.items()):
        fo.write(f"{k}\t{v}\n")
print("saved:", OUT)
