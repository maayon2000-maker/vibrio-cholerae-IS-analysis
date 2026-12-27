import csv, sys
from collections import Counter, defaultdict

proj = sys.argv[1]
want_fam = sys.argv[2] if len(sys.argv) > 2 else None   # optional: family id, else the family with most IS

def read(p):
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))

def norm(g):
    return g.strip().split("/")[-1].replace(".fna", "").replace(".fasta", "")

pg = {(r["genome"], r["is_id"]): r for r in read(f"{proj}/is_pangenome.tsv")}
it = read(f"{proj}/is_interrupt.tsv")
dup = {k[1] for k, r in pg.items() if r["duplicate_genome"] == "yes"}

ani = {}
with open(f"{proj}/vibrio_ANI_clusters.csv", newline="") as fh:
    for r in csv.DictReader(fh):
        ani[norm(r["genome"])] = r["cluster_ANI99.9"]

gene2fam = {}
with open(f"{proj}/diamond_ex/spanning_families.tsv") as fh:
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if len(p) >= 5:
            gene2fam[p[4]] = p[0]

hits = [r for r in it if r["status"] == "spanning_protein_hit" and r["is_id"] not in dup]
fam_of = {(r["genome"], r["is_id"]): gene2fam.get(r["best_protein"].split("|")[-1]) for r in hits}
if want_fam is None:
    want_fam = Counter(fam_of.values()).most_common(1)[0][0]
sel = {(r["genome"], r["is_id"]): r for r in hits if fam_of[(r["genome"], r["is_id"])] == want_fam}
print("family:", want_fam, "| IS:", len(sel), "| genomes:", len({k[0] for k in sel}))

# junction offset (amino acids) in the best-hit protein, from the best spanning DIAMOND alignment
MIN_SIDE, MIN_PID, MIN_AA = 30, 40.0, 30
best = {}
with open(f"{proj}/diamond_ex/junction_hits.tsv") as fh:
    for line in fh:
        q, s, pid, ln, qs, qe, ss, se, ev, bs = line.rstrip("\n").split("\t")
        acc, isid, fl = q.split("|")
        k = (acc, isid)
        if k not in sel or s != sel[k]["best_protein"]:
            continue
        f, pid, ln = int(fl[2:]), float(pid), int(ln)
        qs, qe, ss = int(qs), int(qe), int(ss)
        lo, hi = sorted((qs, qe))
        if pid < MIN_PID or ln < MIN_AA or not (lo <= f - MIN_SIDE + 1 and hi >= f + MIN_SIDE):
            continue
        off = ss + ((f - qs) / 3.0 if qs <= qe else (qs - f) / 3.0)
        if k not in best or float(bs) > best[k][0]:
            best[k] = (float(bs), s, off)
print("IS with an offset:", len(best), "of", len(sel))

by_grp = defaultdict(list)
for k in sel:
    by_grp[ani.get(norm(k[0]), "?")].append(k)

def sites(offs, tol=3.0):
    offs = sorted(offs)
    n, last = 0, None
    for o in offs:
        if last is None or o - last > tol:
            n += 1
        last = o
    return n

print("\n=== Per ANI 99.9% group ===")
print("Offsets are the amino-acid position of the IS junction inside the best-hit protein.")
print("Offsets within 3 aa of each other count as one site. Pooled = all IS of the group, whatever protein they hit")
print("(comparable only if the hit proteins are aligned alike); same protein = the group's most common hit protein only.")
tot_pooled = 0
for g, ks in sorted(by_grp.items(), key=lambda x: -len(x[1])):
    fams = Counter(pg[k]["family"] for k in ks)
    got = [k for k in ks if k in best]
    pooled = [best[k][2] for k in got]
    ns = sites(pooled) if pooled else 0
    tot_pooled += ns
    prots = Counter(best[k][1] for k in got)
    print("\ngroup", g, "| IS", len(ks), "| genomes", len({k[0] for k in ks}), "| IS families", dict(fams))
    print("  pooled: ", ns, "site(s) among", len(pooled), "IS; offsets (aa):", ", ".join(str(int(round(o))) for o in sorted(pooled))[:400])
    if prots:
        top, nt = prots.most_common(1)[0]
        offs = [best[k][2] for k in got if best[k][1] == top]
        print("  same protein (", top, "):", sites(offs), "site(s) among", len(offs), "IS; distinct hit proteins in group:", len(prots))
print("\nsum of pooled sites over all groups:", tot_pooled)
