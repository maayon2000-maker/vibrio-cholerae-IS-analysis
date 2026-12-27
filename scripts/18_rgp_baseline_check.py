import csv, sys, collections
proj = sys.argv[1]
rows = list(csv.DictReader(open(f"{proj}/ppanggolin_out_unique/regions_of_genomic_plasticity.tsv"), delimiter="\t"))
meta = [l.split("\t")[0] for l in open(f"{proj}/figure_data/genome_meta.tsv")][1:]
gset = set(meta); rows = [r for r in rows if r["genome"] in gset]
s_len = sum(int(r["length"]) for r in rows)
s_ss = sum(int(r["stop"]) - int(r["start"]) + 1 for r in rows)
iv = collections.defaultdict(list)
for r in rows: iv[(r["genome"], r["contig"])].append((int(r["start"]), int(r["stop"])))
union = 0
for k, v in iv.items():
    cur = None
    for a, b in sorted(v):
        if cur and a <= cur[1]: cur[1] = max(cur[1], b)
        else:
            if cur: union += cur[1] - cur[0] + 1
            cur = [a, b]
    if cur: union += cur[1] - cur[0] + 1
gbp = 0
for g in meta:
    for line in open(f"{proj}/bedtools_out/{g}/contig_map.tsv"): gbp += int(line.rstrip("\n").split("\t")[2])
whole = sum(1 for r in rows if r.get("wholeContig", "").lower() in ("true", "1", "yes"))
print("regions:", len(rows), "| whole-contig regions:", whole)
for name, v in (("sum of 'length' column", s_len), ("sum of stop-start+1 (used by the junction tests)", s_ss), ("union of overlapping regions (each base once)", union)):
    print(f"{name}: {v} bp = {100*v/gbp:.2f}% of {gbp} bp")
with open(f"{proj}/figure_data/fig3_rgp_baseline_v2.tsv", "w") as o:
    o.write("genomes\tn_regions\tgenome_bp\tbp_sum_length_column\tbp_sum_stop_minus_start\tbp_union\tshare_union\n")
    o.write(f"{len(meta)}\t{len(rows)}\t{gbp}\t{s_len}\t{s_ss}\t{union}\t{union/gbp:.4f}\n")
