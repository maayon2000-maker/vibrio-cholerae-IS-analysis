import sys, os, glob, statistics
root, run, outdir = sys.argv[1], sys.argv[2], sys.argv[3]
comp = os.path.join(root, "comp_island_out", "regions_of_genomic_plasticity.tsv")
keep = set()
with open(comp) as fh:
    next(fh)
    for line in fh:
        keep.add(line.split("\t")[1])
os.makedirs(outdir, exist_ok=True)
rows = []
per_genome = []
for g in sorted(keep):
    found = []
    for f in sorted(glob.glob(os.path.join(run, g, "rec*_GIs.gff"))):
        with open(f) as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                p = line.rstrip("\n").split("\t")
                found.append((p[0], int(p[3]), int(p[4])))
    per_genome.append(len(found))
    found.sort(key=lambda x: (x[0], x[1]))
    count = {}
    for c, s, e in found:
        i = count.get(c, 0)
        count[c] = i + 1
        rows.append((g + "_" + c + "_ISP_" + str(i), g, c, s, e))
with open(os.path.join(outdir, "regions_of_genomic_plasticity.tsv"), "w") as out:
    out.write("region\tgenome\tcontig\tstart\tstop\n")
    for r in rows:
        out.write("\t".join(str(x) for x in r) + "\n")
total = 0
for g in keep:
    m = os.path.join(root, "bedtools_out", g, "contig_map.tsv")
    with open(m) as fh:
        for line in fh:
            if line.strip():
                total += int(line.split("\t")[2])
bp = sum(r[4] - r[3] + 1 for r in rows)
print("genomes kept:", len(keep))
print("genomes with no island:", sum(1 for n in per_genome if n == 0))
print("islands:", len(rows))
print("median islands per genome:", statistics.median(per_genome))
print("island bp:", bp, "of", total, "=", round(100.0 * bp / total, 1), "percent of sequence")
