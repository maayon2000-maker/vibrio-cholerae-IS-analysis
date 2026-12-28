import csv
tal = list(csv.DictReader(open("island_marker_tally.tsv"), delimiter="\t"))
header = list(tal[0].keys())
reg = {}
for r in csv.DictReader(open("ppanggolin_out_unique/regions_of_genomic_plasticity.tsv"), delimiter="\t"):
    reg[r["region"]] = r
main = [x for x in csv.DictReader(open("is_pangenome.tsv"), delimiter="\t") if x["main_set"] == "yes"]
by_contig = {}
for x in main:
    by_contig.setdefault((x["genome"], x["contig"]), []).append(x)
assign = []
for x in main:
    if x["rgp_status"] in ("inside", "partial_edge"):
        assign.append((x["genome"], x["is_id"], x["family"], x["rgp_id"], x["rgp_status"]))
already = set((a[0], a[1]) for a in assign)
old_total = sum(int(r["n_IS"]) for r in tal)
added = 0
conflicts = 0
nfixed = 0
sizes_sum = 0
for r in tal:
    s = int(r["start"]); e = int(r["stop"])
    if s <= e:
        continue
    rr = reg[r["region"]]
    parts = rr["coordinates"].split(",")
    size = 0
    for p in parts:
        a, b = p.split("..")
        size += int(b) - int(a) + 1
    assert len(parts) == 2 and size == int(rr["length"]), r["region"]
    assert r["n_IS"] == "0", r["region"]
    hits = []
    for x in by_contig.get((r["genome"], r["contig"]), []):
        a = int(x["start_1based"]); b = int(x["end"])
        if b >= s or a <= e:
            if (x["genome"], x["is_id"]) in already:
                conflicts += 1
                continue
            hits.append((x, "inside" if (a >= s or b <= e) else "partial_edge"))
    r["size_bp"] = str(size)
    sizes_sum += size
    nfixed += 1
    if hits:
        r["n_IS"] = str(len(hits))
        r["IS_families"] = ",".join(sorted(set(h[0]["family"] for h in hits)))
        r["IS_status"] = ",".join(h[1] for h in hits)
    for x, st in hits:
        assign.append((x["genome"], x["is_id"], x["family"], r["region"], st))
    added += len(hits)
new_total = sum(int(r["n_IS"]) for r in tal)
per = {}
for a in assign:
    per[a[3]] = per.get(a[3], 0) + 1
bad = sum(1 for r in tal if per.get(r["region"], 0) != int(r["n_IS"]))
assert bad == 0, bad
assert new_total == old_total + added
assert all(int(r["size_bp"]) > 0 for r in tal)
with open("island_marker_tally_v2.tsv", "w", newline="") as o:
    w = csv.DictWriter(o, fieldnames=header, delimiter="\t")
    w.writeheader()
    w.writerows(tal)
with open("island_IS_assignment_v2.tsv", "w", newline="") as o:
    w = csv.writer(o, delimiter="\t")
    w.writerow(["genome", "is_id", "family", "region", "status"])
    w.writerows(assign)
print("wrapped islands fixed:", nfixed, "sum of corrected sizes:", sizes_sum)
print("IS added to wrapped islands:", added, "| skipped because already assigned elsewhere:", conflicts)
print("IS in islands: old", old_total, "-> new", new_total)
print("islands with at least 1 IS: old", sum(1 for r in csv.DictReader(open("island_marker_tally.tsv"), delimiter="\t") if int(r["n_IS"]) > 0), "-> new", sum(1 for r in tal if int(r["n_IS"]) > 0))
print("written: island_marker_tally_v2.tsv, island_IS_assignment_v2.tsv")
