import csv, sys, collections
proj = sys.argv[1]
rows = [r for r in csv.DictReader(open(f"{proj}/is_pangenome_wrapfix.tsv"), delimiter="\t")
        if r["duplicate_genome"] == "no" and r["contig_rank"] not in ("chr1", "chr2")]
isn = collections.Counter((r["genome"], r["contig"]) for r in rows)
CATS = {
 "replic/partition": ["replication", "partition", "replicase"],
 "conjugation": ["conjugal", "conjugative", "relaxase", "mobilization", "type iv secretion", "pilus"],
 "resistance": ["resistance", "lactamase", "aminoglycoside", "tetracycline", "chloramphenicol", "sulfonamide", "trimethoprim", "dihydrofolate", "efflux"],
 "mobile": ["transposase", "integrase", "recombinase"],
}
print("genome | contig | length_bp | IS | CDS | " + " | ".join(CATS) + " | ori sites")
for (g, c), n in sorted(isn.items()):
    bname, length = None, "?"
    for line in open(f"{proj}/bedtools_out/{g}/contig_map.tsv"):
        p = line.rstrip("\n").split("\t")
        if p[1] == c: bname, length = p[0], p[2]
    if bname is None or not bname.startswith("contig_"):
        print("CHECK", g, c, "first column of contig_map is", bname); continue
    cds, cnt, res, ori = 0, collections.Counter(), set(), collections.Counter()
    for line in open(f"{proj}/bakta_out/{g}/{g}.tsv"):
        if line.startswith("#"): continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 8 or p[0] != bname: continue
        if p[1].startswith("ori"): ori[p[1]] += 1
        if p[1] != "cds": continue
        cds += 1
        prod = p[7].lower()
        for k, words in CATS.items():
            if any(w in prod for w in words):
                cnt[k] += 1
                if k == "resistance": res.add(p[7])
    print(g, "|", c, "|", length, "|", n, "|", cds, "|", " | ".join(str(cnt[k]) for k in CATS), "|", dict(ori))
    if res: print("    resistance-like products:", sorted(res)[:6])
