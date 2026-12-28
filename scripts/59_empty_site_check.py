import sys, csv, collections, statistics
proj, fna, hits = sys.argv[1], sys.argv[2], sys.argv[3]
DUP = "GCF_900205735.1"
qlen = {}; name = None
for ln in open(fna):
    if ln.startswith(">"):
        name = ln[1:].strip(); qlen[name] = 0
    else:
        qlen[name] += len(ln.strip())
info = {}
for q in qlen:
    g, i, _ = q.split("|")
    if g == DUP: continue
    info[q] = (g, i, qlen[q])
clu = {r["genome"]: r["cluster_ANI99.9"] for r in csv.DictReader(open(f"{proj}/vibrio_ANI_clusters.csv"))}
meta = {(r["genome"], r["is_id"]): r for r in csv.DictReader(open(f"{proj}/is_pangenome.tsv"), delimiter="\t")}
interr = set()
for r in csv.DictReader(open(f"{proj}/interrupt_flags_v3.tsv"), delimiter="\t"):
    if not r.get("IS_call_containing_hit_gene"): interr.add((r["genome"], r["is_id"]))
any90 = collections.defaultdict(set); id98 = collections.defaultdict(set)
for ln in open(hits):
    f = ln.rstrip("\n").split("\t")
    q, s = f[0], f[1]
    if q not in info: continue
    pid = float(f[2]); qs, qe = int(f[4]), int(f[5])
    g, i, L = info[q]; sg = s.split("|")[0]
    if sg == g or sg == DUP: continue
    J = L // 2; need = min(200, J // 2)
    lo, hi = min(qs, qe), max(qs, qe)
    if lo <= J - need and hi >= J + need:
        if pid >= 90: any90[q].add(sg)
        if pid >= 98: id98[q].add(sg)
rows = []
for q, (g, i, L) in info.items():
    a = any90.get(q, set()); b = id98.get(q, set())
    same = sum(1 for x in a if clu.get(x) == clu.get(g))
    m = meta.get((g, i), {})
    rows.append((g, i, m.get("family", "NA"), m.get("main_set", "NA"), (g, i) in interr, L, len(a), len(b), same))
out = f"{proj}/validation_checks/empty_site_per_IS.tsv"
with open(out, "w") as fo:
    fo.write("genome\tis_id\tfamily\tmain_set\tinterrupting\tflank_total_nt\tn_genomes_empty_site_90\tn_genomes_empty_site_98\tn_same_ANI_group\n")
    for r in rows: fo.write("\t".join(str(x) for x in r) + "\n")
def rate(sel, idx):
    n = len(sel); k = sum(1 for r in sel if r[idx] > 0)
    return f"{k} of {n} ({100*k/max(n,1):.1f}%)"
print("IS tested (181 genomes):", len(rows))
print("with an empty site in at least one other genome, at 90% identity or more:", rate(rows, 6))
print("with an empty site at 98% identity or more:", rate(rows, 7))
print("with an empty site in a genome of the same 99.9% ANI group:", rate(rows, 8))
ms = [r for r in rows if r[3] == "yes"]
print("main set only:", rate(ms, 6), "| 98%:", rate(ms, 7))
ii = [r for r in rows if r[4]]
print("the 253 counted gene interruptions:", len(ii), "|", rate(ii, 6), "| 98%:", rate(ii, 7))
print("median number of other genomes with an empty site (IS that have one):", statistics.median([r[6] for r in rows if r[6] > 0]) if any(r[6] > 0 for r in rows) else "none")
print("by IS family (families with 30 or more IS):")
fam = collections.defaultdict(list)
for r in rows: fam[r[2]].append(r)
for k, v in sorted(fam.items(), key=lambda x: -len(x[1])):
    if len(v) >= 30: print(f"  {k:14s} {rate(v, 6)}")
print("written:", out)
