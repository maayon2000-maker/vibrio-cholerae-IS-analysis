import csv, sys, collections
proj = sys.argv[1]
rows = [r for r in csv.DictReader(open(f"{proj}/is_pangenome_wrapfix.tsv"), delimiter="\t")
        if r["duplicate_genome"] == "no" and r["contig_rank"] not in ("chr1", "chr2")]
by = collections.defaultdict(list)
for r in rows: by[(r["genome"], r["contig"])].append(r)
RES = ["resistance", "lactamase", "aminoglycoside", "tetracycline", "chloramphenicol", "sulfonamide", "trimethoprim", "dihydrofolate", "efflux"]
out = open(f"{proj}/other_contigs_summary.tsv", "w")
out.write("genome\tcontig\tlength_bp\tn_IS\tn_IS_main_set\tIS_families\tn_CDS\tori_sites\tresistance_like_products\n")
for (g, c), v in sorted(by.items()):
    bname, length = None, "?"
    for line in open(f"{proj}/bedtools_out/{g}/contig_map.tsv"):
        p = line.rstrip("\n").split("\t")
        if p[1] == c: bname, length = p[0], p[2]
    if bname is None: print("CHECK", g, c); continue
    cds, ori, res = 0, collections.Counter(), set()
    for line in open(f"{proj}/bakta_out/{g}/{g}.tsv"):
        if line.startswith("#"): continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 8 or p[0] != bname: continue
        if p[1].startswith("ori"): ori[p[1]] += 1
        if p[1] == "cds":
            cds += 1
            if any(w in p[7].lower() for w in RES): res.add(p[7])
    fams = collections.Counter(r["family"] for r in v)
    out.write("\t".join([g, c, length, str(len(v)), str(sum(r["main_set"] == "yes" for r in v)),
        ";".join(f"{k}:{n}" for k, n in fams.most_common()), str(cds), ",".join(sorted(ori)) or "none", "; ".join(sorted(res)) or "none"]) + "\n")
out.close(); print("wrote", f"{proj}/other_contigs_summary.tsv")
