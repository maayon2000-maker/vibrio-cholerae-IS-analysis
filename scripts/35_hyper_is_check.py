import sys, os, csv, collections, statistics
proj = sys.argv[1]; top = int(sys.argv[2]) if len(sys.argv) > 2 else 8
rows = list(csv.DictReader(open(f"{proj}/is_pangenome.tsv"), delimiter="\t"))
rows = [r for r in rows if r.get("duplicate_genome", "no") != "yes"]
ani = {r["genome"]: (r["cluster_ANI99.9"], r["cluster_ANI99.99"]) for r in csv.DictReader(open(f"{proj}/vibrio_ANI_clusters.csv"))}
by = collections.defaultdict(list)
for r in rows: by[r["genome"]].append(r)
def size(g):
    f = f"{proj}/bedtools_out/{g}/contig_map.tsv"
    if not os.path.exists(f): return None, None
    L = [int(l.split("\t")[2]) for l in open(f) if l.strip()]
    return sum(L), len(L)
size_of = {g: size(g) for g in by}
dens = {g: len(v) / (size_of[g][0] / 1e6) for g, v in by.items() if size_of[g][0]}
grp = collections.Counter(ani[g][0] for g in by if g in ani)
print("genomes with IS:", len(by), "| median IS per genome:", statistics.median(len(v) for v in by.values()),
      "| median IS per Mb:", round(statistics.median(dens.values()), 2))
print()
print("genome | IS | main | Mb | contigs | IS/Mb | in ANI99.9 group of N genomes | top families | IS pairs <5 kb apart")
for g, v in sorted(by.items(), key=lambda kv: -len(kv[1]))[:top]:
    mb, nc = size_of[g]
    close = 0
    byc = collections.defaultdict(list)
    for r in v: byc[r["contig"]].append((int(r["start_1based"]), int(r["end"])))
    for c, iv in byc.items():
        iv.sort()
        close += sum(1 for a, b in zip(iv, iv[1:]) if b[0] - a[1] < 5000)
    fam = ", ".join(f"{k} {n}" for k, n in collections.Counter(r["family"] for r in v).most_common(3))
    main = sum(r["main_set"] == "yes" for r in v)
    print(f"{g} | {len(v)} | {main} | {round(mb/1e6,2) if mb else '?'} | {nc} | {round(dens.get(g,0),1)} | {grp.get(ani.get(g,('?',))[0],'?')} | {fam} | {close}")
print()
print("IS counts of genomes in the same ANI 99.9% group (relatives) for the top genomes:")
for g, v in sorted(by.items(), key=lambda kv: -len(kv[1]))[:min(top, 3)]:
    if g not in ani: continue
    mates = sorted(((len(by[h]) if h in by else 0, h) for h in ani if ani[h][0] == ani[g][0] and h != g), reverse=True)
    print(f"{g} ({len(v)} IS): {len(mates)} relatives; their IS counts:", [n for n, h in mates][:15])
