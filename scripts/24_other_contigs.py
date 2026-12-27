import csv, sys, collections, statistics
proj = sys.argv[1]
rows = [r for r in csv.DictReader(open(f"{proj}/is_pangenome_wrapfix.tsv"), delimiter="\t") if r["duplicate_genome"] == "no"]
print("IS per contig_rank:", dict(collections.Counter(r["contig_rank"] for r in rows)))
oth = [r for r in rows if r["contig_rank"] not in ("chr1", "chr2")]
print("IS on other contigs:", len(oth), "| genomes:", len({r["genome"] for r in oth}), "| distinct contigs:", len({(r["genome"], r["contig"]) for r in oth}))
if oth:
    L = {}
    for g in {r["genome"] for r in oth}:
        for line in open(f"{proj}/bedtools_out/{g}/contig_map.tsv"):
            b, o, l = line.rstrip("\n").split("\t")[:3]; L[(g, o)] = int(l)
    per = collections.Counter((r["genome"], r["contig"]) for r in oth)
    lens = sorted(L.get(k, -1) for k in per)
    print("contig lengths (bp): min", lens[0], "| median", int(statistics.median(lens)), "| max", lens[-1])
    print("IS per other contig: max", max(per.values()), "| contigs with 1 IS:", sum(1 for v in per.values() if v == 1))
    print("RGP status of these IS:", dict(collections.Counter(r["rgp_status"] for r in oth)))
    print("IS families on other contigs:", collections.Counter(r["family"] for r in oth).most_common(6))
    print("main_set yes =", sum(r["main_set"] == "yes" for r in oth))
    g0 = sorted({r["genome"] for r in oth})[0]
    print("example genome", g0, "contigs (original name, bp):", [l.rstrip("\n").split("\t")[1:3] for l in open(f"{proj}/bedtools_out/{g0}/contig_map.tsv")])
