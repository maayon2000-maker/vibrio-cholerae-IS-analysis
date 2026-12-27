#!/usr/bin/env python3
"""Step 3 of method 4: read the DIAMOND hits and call each IS. Writes <proj>/is_interrupt.tsv (new file).
Usage: python3 10_call_interrupted.py <proj>"""
import csv, sys, collections
proj = sys.argv[1]; d = f"{proj}/diamond_ex"
MIN_SIDE, MIN_PID, MIN_AA = 30, 40.0, 30
idx = list(csv.DictReader(open(f"{d}/junction_index.tsv"), delimiter="\t"))
tab = {(r["genome"], r["is_id"]): r for r in csv.DictReader(open(f"{proj}/is_table_flags.tsv"), delimiter="\t")}
best = {}; nspan = collections.Counter()
for line in open(f"{d}/junction_hits.tsv"):
    q, s, pid, ln, qs, qe, ss, se, ev, bs = line.rstrip("\n").split("\t")
    acc, isid, fl = q.split("|"); f = int(fl[2:]); pid = float(pid); ln = int(ln)
    qs, qe = sorted((int(qs), int(qe)))
    if pid < MIN_PID or ln < MIN_AA: continue
    if qs <= f - MIN_SIDE + 1 and qe >= f + MIN_SIDE:
        k = (acc, isid); nspan[k] += 1
        if k not in best or float(bs) > float(best[k][9]): best[k] = (q, s, pid, ln, qs, qe, ss, se, ev, bs)
with open(f"{proj}/is_interrupt.tsv", "w") as o:
    o.write("genome\tis_id\tfamily\tclass\tmain_set\tsens_set\tflank_nt\tstatus\tn_spanning_hits\tbest_protein\tbest_pident\tbest_aa_len\n")
    cnt = collections.Counter()
    for r in idx:
        k = (r["genome"], r["is_id"]); t = tab[k]
        if r["status"] != "ok": st = r["status"]
        else: st = "spanning_protein_hit" if k in best else "no_spanning_hit"
        b = best.get(k)
        o.write("\t".join([k[0], k[1], t["family"], t["class"], t["main_set"], t["sens_set"], r["flank_nt"], st,
                str(nspan.get(k, 0)), b[1] if b else "NA", f"{b[2]:.1f}" if b else "NA", str(b[3]) if b else "NA"]) + "\n")
        cnt[(t["class"], st)] += 1
print("calls by IS class and status:")
for (c, st), n in sorted(cnt.items()): print(f"  {c:28s} {st:26s} {n}")
print("wrote", f"{proj}/is_interrupt.tsv")
