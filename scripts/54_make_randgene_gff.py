import sys, os, re, random, collections
proj = sys.argv[1]; seed = sys.argv[2]
lst = f"{proj}/ppanggolin_gff_unique.list"
rgpf = f"{proj}/ppanggolin_out_unique/regions_of_genomic_plasticity.tsv"
isrem = f"{proj}/noIS_removed_genes.tsv"
outdir = f"{proj}/ppanggolin_randgene{seed}_gff"
newlist = f"{proj}/ppanggolin_randgene{seed}.list"
outtab = f"{proj}/randgene{seed}_removed_genes.tsv"
for p in (outdir, newlist, outtab):
    if os.path.exists(p):
        sys.exit("already exists, not overwriting: " + p)
pat = re.compile(r"transposase|insertion sequence|insertion element|\bIS\d+[A-Za-z]*\b", re.I)
rgp = collections.defaultdict(list)
with open(rgpf) as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    ix = {h: i for i, h in enumerate(hdr)}
    for ln in fh:
        f = ln.rstrip("\n").split("\t")
        if len(f) < len(hdr): continue
        rgp[(f[ix["genome"]], f[ix["contig"]])].append((int(f[ix["start"]]) - 1, int(f[ix["stop"]])))
def inside(g, c, s):
    m = s - 1
    for a, b in rgp.get((g, c), []):
        if (a <= b and a <= m <= b) or (a > b and (m >= a or m <= b)): return True
    return False
need = collections.defaultdict(lambda: [0, 0])
tot_in = tot_all = 0
with open(isrem) as fh:
    next(fh)
    for ln in fh:
        f = ln.rstrip("\n").split("\t")
        if len(f) < 6: continue
        g, c, s = f[0], f[1], int(f[2])
        k = 0 if inside(g, c, s) else 1
        need[g][k] += 1; tot_all += 1; tot_in += (k == 0)
print(f"IS genes removed in the real control: {tot_all}; inside an original RGP: {tot_in} ({100*tot_in/tot_all:.1f}%)")
print("expected from the manuscript: 5088 removed, 3063 inside an RGP (60.2%)")
if abs(tot_in / tot_all - 3063 / 5088) > 0.03:
    sys.exit("the inside-RGP share does not match the manuscript, contig names probably differ: stop and check")
os.makedirs(outdir)
rows = []; newl = []; done_in = done_out = 0
for line in open(lst):
    line = line.rstrip("\n")
    if not line.strip(): continue
    name, path = (line.split("\t", 1) if "\t" in line else line.split(" ", 1))
    cds = []
    lines = open(path).read().split("\n")
    for i, ln in enumerate(lines):
        f = ln.split("\t")
        if len(f) >= 9 and f[2] == "CDS":
            m = re.search(r"product=([^;]*)", f[8]); prod = m.group(1) if m else ""
            if pat.search(prod): continue
            gid = re.search(r"ID=([^;]*)", f[8])
            cds.append((i, f[0], int(f[3]), int(f[4]), gid.group(1) if gid else "", prod))
    pin = [x for x in cds if inside(name, x[1], x[2])]; pout = [x for x in cds if not inside(name, x[1], x[2])]
    n_in, n_out = need[name]
    if n_in > len(pin) or n_out > len(pout): sys.exit(f"not enough non-IS genes to sample in {name}")
    rnd = random.Random(f"{seed}-{name}")
    pick = rnd.sample(pin, n_in) + rnd.sample(pout, n_out)
    drop = {x[0] for x in pick}
    outp = f"{outdir}/{name}.gff3"
    with open(outp, "w") as fo:
        fo.write("\n".join(l for i, l in enumerate(lines) if i not in drop))
    newl.append(f"{name}\t{os.path.abspath(outp)}")
    for x in pick: rows.append((name, x[1], str(x[2]), str(x[3]), x[4], x[5]))
    done_in += n_in; done_out += n_out
open(newlist, "w").write("\n".join(newl) + "\n")
with open(outtab, "w") as fo:
    fo.write("genome\tcontig\tstart\tend\tgene_id\tproduct\n")
    for r in rows: fo.write("\t".join(r) + "\n")
print(f"genomes: {len(newl)}; random non-IS genes removed: {len(rows)} (inside RGP {done_in}, outside {done_out})")
print("new list:", newlist, "| new GFF3s:", outdir, "| removed genes table:", outtab)
