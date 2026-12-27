#!/usr/bin/env python3
"""Attach PPanGGOLiN labels to every IS. Writes NEW file <proj>/is_pangenome_wrapfix.tsv (nothing is overwritten).
Usage: python3 11_label_pangenome.py <proj>"""
import csv, collections, os, sys
proj = sys.argv[1]; P = f"{proj}/ppanggolin_out_unique"
def tsv(path): return csv.DictReader(open(path), delimiter="\t")

fam_part = {}
for part in ("persistent", "shell", "cloud"):
    for line in open(f"{P}/partitions/{part}.txt"):
        if line.strip(): fam_part[line.strip()] = part
gene_fam = {}
for line in open(f"{P}/gene_families.tsv"):
    f = line.rstrip("\n").split("\t")
    gene_fam[f[1]] = f[0]
def part_of(tag):
    if tag in ("", "NA"): return "NA"
    fam = gene_fam.get(tag)
    return fam_part.get(fam, "not_in_pangenome") if fam else "not_in_pangenome"

spot_of = {r["rgp_id"]: r["spot_id"] for r in tsv(f"{P}/spots.tsv")}
rgps = collections.defaultdict(list)
rgp_bp = 0
for r in tsv(f"{P}/regions_of_genomic_plasticity.tsv"):
    rgps[(r["genome"], r["contig"])].append((int(r["start"]), int(r["stop"]), r["region"]))
    rgp_bp += int(r["length"])
dup = {r["genome"] for r in tsv(f"{proj}/genome_duplicates.tsv") if r["status"].startswith("dropped")}
flank = {(r["genome"], r["is_id"]): r for r in tsv(f"{proj}/flank_table.tsv")}

cmap = {}; genome_bp = {}; clen = {}
def load_map(g):
    if g in cmap: return
    cmap[g] = {}; tot = 0
    for line in open(f"{proj}/bedtools_out/{g}/contig_map.tsv"):
        b, o, l = line.rstrip("\n").split("\t")[:3]
        cmap[g][o] = b; tot += int(l); clen[(g, b)] = int(l)
    genome_bp[g] = tot

rows = list(tsv(f"{proj}/is_table_flags.tsv"))
cols = list(rows[0].keys()) if rows else []
new = ["duplicate_genome", "host_gene_partition", "left_partition", "right_partition",
       "flank_partition", "rgp_status", "rgp_id", "spot_id"]
cnt = collections.Counter()
with open(f"{proj}/is_pangenome_wrapfix.tsv", "w") as o:
    o.write("\t".join(cols + new) + "\n")
    for r in rows:
        g = r["genome"]; load_map(g)
        hp = part_of(r["host_gene"]) if r["host_gene"] not in ("", "NA") else "NA"
        fl = flank.get((g, r["is_id"]))
        lp = part_of(fl["left_gene"]) if fl else "NA"
        rp = part_of(fl["right_gene"]) if fl else "NA"
        fp = lp if lp == rp else f"{lp}|{rp}"
        bc = cmap[g].get(r["contig"]); s, e = int(r["start_1based"]), int(r["end"])
        st, rid = "no", "NA"
        for (a, b, name) in [p for (a0, b0, nm) in rgps.get((g, bc), []) for p in ([(a0, clen.get((g, bc), 0), nm), (1, b0, nm)] if b0 < a0 else [(a0, b0, nm)])]:
            if s >= a and e <= b: st, rid = "inside", name; break
            if s <= b and e >= a: st, rid = "partial_edge", name
        sp = spot_of.get(rid, "NA")
        d = "yes" if g in dup else "no"
        o.write("\t".join([r[c] for c in cols] + [d, hp, lp, rp, fp, st, rid, sp]) + "\n")
        if d == "no":
            cnt[("host_gene_partition", hp)] += 1; cnt[("rgp_status", st)] += 1
            cnt[("flank_partition", fp)] += 1
print("IS counted below = rows of the 181 unique genomes\n")
for k in ("host_gene_partition", "rgp_status", "flank_partition"):
    print(k)
    for (kk, v), n in sorted(cnt.items(), key=lambda x: -x[1]):
        if kk == k: print(f"  {v:34s} {n}")
pc = collections.Counter(part_of(t) for t in gene_fam)
tot = sum(pc.values())
print("\nbaseline: share of all genes by partition (181 genomes)")
for k, n in pc.most_common(): print(f"  {k:20s} {n}  ({100*n/tot:.1f}%)")
ubp = sum(v for k, v in genome_bp.items() if k not in dup)
print(f"baseline: RGP bp = {rgp_bp} of {ubp} bp in the genomes with an IS ({100*rgp_bp/ubp:.1f}%)")
print("wrote", f"{proj}/is_pangenome_wrapfix.tsv")
