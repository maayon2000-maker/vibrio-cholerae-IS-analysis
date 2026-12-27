import csv, sys
from collections import Counter

proj = sys.argv[1]

def read(path):
    with open(path, newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        return list(rd)

pg = read(f"{proj}/is_pangenome.tsv")
it = read(f"{proj}/is_interrupt.tsv")

print("=== A. is_pangenome.tsv ===")
print("rows:", len(pg), "| genomes:", len({r["genome"] for r in pg}))
print("duplicate_genome values:", dict(Counter(r["duplicate_genome"] for r in pg)))
dup_genomes = sorted({r["genome"] for r in pg if r["duplicate_genome"] == "yes"})
print("genome(s) flagged duplicate:", dup_genomes)
for g in dup_genomes:
    print("  IS rows in", g, ":", sum(1 for r in pg if r["genome"] == g))

nd = [r for r in pg if r["duplicate_genome"] != "yes"]
print("\n=== B. Without the duplicate genome ===")
print("rows:", len(nd), "| genomes:", len({r["genome"] for r in nd}))
for col in ["contig_rank", "isescan_type", "main_set", "sens_set",
            "large_element_gt5kb", "suspect_call_on_host_gene", "class"]:
    print(col, dict(sorted(Counter(r[col] for r in nd).items())))

print("\n=== C. Main set by contig_rank (without duplicate) ===")
print(dict(sorted(Counter(r["contig_rank"] for r in nd if r["main_set"] == "yes").items())))

print("\n=== D. How main_set and sens_set relate to the flags (without duplicate) ===")
print("columns: isescan_type, suspect_call, large_gt5kb, main_set, sens_set, sens_extra_new_p -> count")
combo = Counter((r["isescan_type"], r["suspect_call_on_host_gene"], r["large_element_gt5kb"],
                 r["main_set"], r["sens_set"], r["sens_extra_new_p"]) for r in nd)
for k, v in sorted(combo.items(), key=lambda x: -x[1]):
    print(" ", k, "->", v)

print("\n=== E. is_interrupt.tsv ===")
pg_ids = {r["is_id"] for r in pg}
it_ids = [r["is_id"] for r in it]
print("rows:", len(it), "| ids not found in is_pangenome:", sum(1 for i in it_ids if i not in pg_ids))
dup_ids = {r["is_id"] for r in pg if r["duplicate_genome"] == "yes"}
print("rows belonging to the duplicate genome:", sum(1 for i in it_ids if i in dup_ids))
print("status, all rows:", dict(sorted(Counter(r["status"] for r in it).items())))
itn = [r for r in it if r["is_id"] not in dup_ids]
print("status, without duplicate:", dict(sorted(Counter(r["status"] for r in itn).items())))
print("status, duplicate genome only:",
      dict(sorted(Counter(r["status"] for r in it if r["is_id"] in dup_ids).items())))

print("\n=== F. class by status (without duplicate) ===")
ct = Counter((r["class"], r["status"]) for r in itn)
for k, v in sorted(ct.items()):
    print(" ", k, "->", v)
