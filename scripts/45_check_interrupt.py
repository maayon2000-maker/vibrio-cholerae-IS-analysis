import csv, sys
from collections import Counter

proj = sys.argv[1]

def read(p):
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))

pg = read(f"{proj}/is_pangenome.tsv")
it = read(f"{proj}/is_interrupt.tsv")
dup = {r["is_id"] for r in pg if r["duplicate_genome"] == "yes"}
SKIP = "skipped_near_contig_end"
HIT = "spanning_protein_hit"

def summarise(rows, label):
    tested = [r for r in rows if r["status"] != SKIP]
    hits = [r for r in tested if r["status"] == HIT]
    pct = 100 * len(hits) / len(tested) if tested else float("nan")
    print(f"{label}: tested {len(tested)}, spanning hits {len(hits)}, rate {pct:.2f}%")

print("=== A. Interruption totals ===")
summarise(it, "with duplicate genome   ")
itn = [r for r in it if r["is_id"] not in dup]
summarise(itn, "without duplicate genome")

print("\n=== B. The spanning hits that sit in the duplicate genome ===")
for r in it:
    if r["is_id"] in dup and r["status"] == HIT:
        print(" ", r["is_id"], r["family"], r["class"], r["best_protein"], r["best_pident"])

print("\n=== C. Per IS family, without duplicate (families with >= 20 tested IS) ===")
print("family  tested  hits  rate%")
tested = [r for r in itn if r["status"] != SKIP]
ft = Counter(r["family"] for r in tested)
fh = Counter(r["family"] for r in tested if r["status"] == HIT)
rows = [(f, n, fh[f], 100 * fh[f] / n) for f, n in ft.items() if n >= 20]
for f, n, h, p in sorted(rows, key=lambda x: -x[3]):
    print(f"  {f:10s} {n:5d} {h:5d} {p:6.1f}")

print("\n=== D. The IS21_259 cluster (all rows, with and without duplicate) ===")
print("columns: isescan_type, suspect_call, large_gt5kb, main_set, sens_set, sens_extra_new_p, duplicate_genome -> count")
c = Counter((r["isescan_type"], r["suspect_call_on_host_gene"], r["large_element_gt5kb"],
             r["main_set"], r["sens_set"], r["sens_extra_new_p"], r["duplicate_genome"])
            for r in pg if r["cluster"] == "IS21_259")
for k, v in sorted(c.items(), key=lambda x: -x[1]):
    print(" ", k, "->", v)

print("\n=== E. Clusters of the type p calls that are NOT in the sensitivity set (not suspect, not large) ===")
for flag in ("no", "yes"):
    cc = Counter(r["cluster"] for r in pg
                 if r["duplicate_genome"] != "yes" and r["isescan_type"] == "p"
                 and r["suspect_call_on_host_gene"] == "no" and r["large_element_gt5kb"] == "no"
                 and r["sens_set"] == "no" and r["sens_extra_new_p"] == flag)
    print(f"sens_extra_new_p = {flag}: total {sum(cc.values())}; top clusters {cc.most_common(5)}")
