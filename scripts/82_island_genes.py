import sys, csv, collections
proj, g = sys.argv[1], sys.argv[2]
b2o = {}
for line in open(f"{proj}/bedtools_out/{g}/contig_map.tsv"):
    f = line.rstrip("\n").split("\t")
    b2o[f[0]] = f[1]
iss = collections.defaultdict(list)
for r in csv.DictReader(open(f"{proj}/is_pangenome.tsv"), delimiter="\t"):
    if r["genome"] == g and r["rgp_id"] not in ("NA", ""):
        iss[r["rgp_id"]].append((r["family"], r["start_1based"], r["end"], r["rgp_status"]))
genes = collections.defaultdict(list)
for line in open(f"{proj}/bedtools_out/{g}/genes_all.bed"):
    f = line.rstrip("\n").split("\t")
    genes[f[0]].append((int(f[1]) + 1, int(f[2]), f[3], f[6], f[7]))
for r in csv.DictReader(open(f"{proj}/ppanggolin_out_unique/regions_of_genomic_plasticity.tsv"), delimiter="\t"):
    if r["genome"] != g or r["region"] not in iss:
        continue
    oc = b2o.get(r["contig"], r["contig"])
    s, e = int(r["start"]), int(r["stop"])
    inside = [x for x in genes[oc] if x[0] >= s and x[1] <= e]
    hyp = [x for x in inside if x[3].lower().startswith("hypothetical")]
    named = [x for x in inside if x not in hyp]
    print(f"\n{r['region']}  {oc}:{s}-{e} ({e - s + 1} bp)  genes {len(inside)}, hypothetical {len(hyp)}")
    print("  IS:", "; ".join(f"{a} {b}-{c} ({d})" for a, b, c, d in iss[r["region"]]))
    print("  products:", "; ".join(x[3][:45] for x in named))
