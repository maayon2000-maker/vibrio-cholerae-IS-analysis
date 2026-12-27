import sys, os, glob, collections
proj = sys.argv[1]
sf = f"{proj}/diamond_ex/spanning_families.tsv"; D = f"{proj}/figure_data_v3"
outp = f"{D}/fig5_interrupted_gene_families_named.tsv"
if os.path.exists(outp): print("SKIPPED:", outp, "already exists"); sys.exit(0)
fam_tags, part = collections.defaultdict(list), {}
for line in open(sf):
    x = line.rstrip("\n").split("\t")          # family, partition, overlap class, IS family, protein locus tag
    fam_tags[x[0]].append(x[4]); part[x[0]] = x[1]
need = {t for v in fam_tags.values() for t in v}; prod = {}
for f in glob.glob(f"{proj}/bakta_out/*/*.tsv"):
    b = os.path.basename(f)
    if "hypothetical" in b or "inference" in b: continue
    for line in open(f):
        if line.startswith("#"): continue
        p = line.rstrip("\n").split("\t")
        if len(p) >= 8 and p[5] in need: prod[p[5]] = p[7]
print("locus tags needed:", len(need), "| resolved to a product:", len(prod))
out = open(outp, "w"); out.write("gene_family\tpartition\tn_IS\tproduct\n")
for fam, tags in sorted(fam_tags.items(), key=lambda kv: -len(kv[1])):
    c = collections.Counter(prod[t] for t in tags if t in prod)
    out.write(f"{fam}\t{part[fam]}\t{len(tags)}\t{c.most_common(1)[0][0] if c else '(product not found)'}\n")
out.close(); print("wrote", outp)
