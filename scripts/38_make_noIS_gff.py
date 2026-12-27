import sys, os, re, statistics, collections
proj = sys.argv[1]
lst = f"{proj}/ppanggolin_gff_unique.list"
outdir = f"{proj}/ppanggolin_noIS_gff"
os.makedirs(outdir, exist_ok=True)
pat = re.compile(r"transposase|insertion sequence|insertion element|\bIS\d+[A-Za-z]*\b", re.I)
newlist = []; removed_rows = []; per_genome = {}; prods = collections.Counter(); total_cds = 0
for line in open(lst):
    line = line.rstrip("\n")
    if not line.strip():
        continue
    name, path = (line.split("\t", 1) if "\t" in line else line.split(" ", 1))
    outp = f"{outdir}/{name}.gff3"
    n_rm = 0; n_cds = 0
    with open(path) as fi, open(outp, "w") as fo:
        for ln in fi:
            f = ln.rstrip("\n").split("\t")
            if len(f) >= 9 and f[2] == "CDS":
                n_cds += 1
                m = re.search(r"product=([^;]*)", f[8])
                prod = m.group(1) if m else ""
                if pat.search(prod):
                    n_rm += 1
                    gid = re.search(r"ID=([^;]*)", f[8])
                    removed_rows.append((name, f[0], f[3], f[4], gid.group(1) if gid else "", prod))
                    prods[prod] += 1
                    continue
            fo.write(ln)
    total_cds += n_cds; per_genome[name] = n_rm
    newlist.append(f"{name}\t{os.path.abspath(outp)}")
open(f"{proj}/ppanggolin_noIS.list", "w").write("\n".join(newlist) + "\n")
with open(f"{proj}/noIS_removed_genes.tsv", "w") as fo:
    fo.write("genome\tcontig\tstart\tend\tgene_id\tproduct\n")
    for r in removed_rows:
        fo.write("\t".join(r) + "\n")
v = list(per_genome.values())
print(f"genomes: {len(per_genome)}")
print(f"CDS (genes) in originals: {total_cds}")
print(f"CDS removed (transposase / IS-named): {len(removed_rows)}  ({100*len(removed_rows)/max(total_cds,1):.2f}% of all genes)")
print(f"removed per genome: min {min(v)}, median {statistics.median(v)}, max {max(v)}")
print("most common removed product names:")
for p, c in prods.most_common(20):
    print(f"  {c:6d}  {p}")
print("new list: ppanggolin_noIS.list ; new GFF3s: ppanggolin_noIS_gff/ ; removed genes table: noIS_removed_genes.tsv")
