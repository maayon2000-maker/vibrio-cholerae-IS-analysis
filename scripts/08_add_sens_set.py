#!/usr/bin/env python3
"""Reads is_table.tsv, writes is_table_flags.tsv = same rows + 2 new columns.
sens_set        : yes if main_set==yes, OR (type p AND not suspect AND not large
                  AND cluster != IS21_259 AND family != new)
sens_extra_new_p: yes if type p, family new, not suspect, not large (report separately)
Never overwrites is_table.tsv."""
import csv, sys, collections
proj = sys.argv[1]
src, dst = f"{proj}/is_table.tsv", f"{proj}/is_table_flags.tsv"
YES = {"yes", "y", "true", "1"}
def yes(v): return str(v).strip().lower() in YES
with open(src) as fh:
    rd = csv.DictReader(fh, delimiter="\t")
    cols = rd.fieldnames
    need = ["family","cluster","isescan_type","suspect_call_on_host_gene",
            "large_element_gt5kb","main_set"]
    miss = [c for c in need if c not in cols]
    if miss: sys.exit(f"missing columns: {miss}")
    rows = list(rd)
for k in ["suspect_call_on_host_gene","large_element_gt5kb","main_set"]:
    print(k, "values:", dict(collections.Counter(r[k] for r in rows)))
n_s = n_x = 0
for r in rows:
    bad = yes(r["suspect_call_on_host_gene"]) or yes(r["large_element_gt5kb"])
    p = r["isescan_type"] == "p"
    r["sens_set"] = "yes" if (yes(r["main_set"]) or
        (p and not bad and r["cluster"] != "IS21_259" and r["family"] != "new")) else "no"
    r["sens_extra_new_p"] = "yes" if (p and not bad and r["family"] == "new") else "no"
    n_s += r["sens_set"] == "yes"; n_x += r["sens_extra_new_p"] == "yes"
with open(dst, "w", newline="") as out:
    w = csv.DictWriter(out, fieldnames=cols+["sens_set","sens_extra_new_p"], delimiter="\t")
    w.writeheader(); w.writerows(rows)
print("rows:", len(rows), "| main_set:", sum(yes(r["main_set"]) for r in rows),
      "| sens_set:", n_s, "| sens_extra_new_p:", n_x)
print("wrote", dst)
