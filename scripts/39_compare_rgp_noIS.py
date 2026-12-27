import sys, glob, csv, collections, os
proj = sys.argv[1]
OLD = f"{proj}/ppanggolin_out_unique"; NEW = f"{proj}/ppanggolin_out_noIS_run2"
BIG = 10**10

def find_rgp(folder):
    c = sorted(glob.glob(f"{folder}/*plasticity*.tsv"))
    return c[0] if c else None

def read_rgp(path):
    d = collections.defaultdict(list)
    with open(path) as f:
        rd = csv.DictReader(f, delimiter="\t")
        cols = rd.fieldnames
        low = {c.lower(): c for c in cols}
        gc = low.get("genome") or low.get("organism")
        cc = low.get("contig"); sc = low.get("start"); ec = low.get("stop") or low.get("end")
        if not all([gc, cc, sc, ec]):
            print("COLUMNS NOT RECOGNISED in", path); print("header:", cols); return None
        n = 0
        for r in rd:
            s, e = int(r[sc]), int(r[ec]); n += 1
            if s <= e: d[(r[gc], r[cc])].append((s, e))
            else: d[(r[gc], r[cc])].extend([(s, BIG), (1, e)])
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
if not po or not pn:
    print("RGP file not found in one of the folders. Contents:")
    print(os.listdir(OLD)[:60]); print(os.path.isdir(NEW) and os.listdir(NEW)[:60])
    raise SystemExit
ro = read_rgp(po); rn = read_rgp(pn)
if ro is None or rn is None: raise SystemExit
old, n_old = ro; new, n_new = rn

rem = collections.defaultdict(list)
for i, ln in enumerate(open(f"{proj}/noIS_removed_genes.tsv")):
    if i == 0: continue
    g, c, s, e, gid, prod = ln.rstrip("\n").split("\t")
    rem[(g, c)].append((int(s), int(e)))

def inside(x, iv):
    for s, e in iv:
        if s <= x <= e: return True
    return False

keys = set(old) | set(new) | set(rem)
bp_old = bp_new = old_kept = old_total_ex = new_total_ex = 0
c = collections.Counter()
for k in keys:
    mo = merge(old.get(k, [])); mn = merge(new.get(k, [])); mr = merge(rem.get(k, []))
    bp_old += length(mo); bp_new += length(mn)
    a = subtract(mo, mr); b = subtract(mn, mr)
    old_total_ex += length(a); new_total_ex += length(b); old_kept += inter_len(a, b)
    for s, e in rem.get(k, []):
        mid = (s + e) // 2; io = inside(mid, mo); inn = inside(mid, mn)
        c["removed genes"] += 1
        c["in old RGP"] += io; c["in new RGP"] += inn
        c["in old RGP and still in new RGP"] += (io and inn)
        c["in old RGP but NOT in new RGP"] += (io and not inn)
        c["not in old RGP but in new RGP"] += ((not io) and inn)

print(f"RGPs: old {n_old}, new {n_new}")
print(f"RGP bases (all genomes): old {bp_old:,} bp, new {bp_new:,} bp, change {100*(bp_new-bp_old)/max(bp_old,1):+.2f}%")
print("Comparison on bases left after masking the removed IS genes:")
print(f"  old RGP bases {old_total_ex:,} bp; new RGP bases {new_total_ex:,} bp")
print(f"  share of old RGP bases still in an RGP in the new run: {100*old_kept/max(old_total_ex,1):.2f}%")
print(f"  share of new RGP bases that were already RGP in the old run: {100*old_kept/max(new_total_ex,1):.2f}%")
print("Removed IS-named genes (position = gene midpoint):")
for k in ["removed genes","in old RGP","in new RGP","in old RGP and still in new RGP","in old RGP but NOT in new RGP","not in old RGP but in new RGP"]:
    v = c[k]; print(f"  {k}: {v}" + (f"  ({100*v/c['removed genes']:.1f}% of removed genes)" if k != "removed genes" and c['removed genes'] else ""))
with open(f"{proj}/noIS_rgp_comparison.tsv", "w") as fo:
    fo.write("metric\tvalue\n")
    for k, v in [("rgps_old", n_old), ("rgps_new", n_new), ("rgp_bp_old", bp_old), ("rgp_bp_new", bp_new),
                 ("old_bp_masked", old_total_ex), ("new_bp_masked", new_total_ex), ("old_bp_kept", old_kept)] + list(c.items()):
        fo.write(f"{k}\t{v}\n")
print("saved: noIS_rgp_comparison.tsv")
