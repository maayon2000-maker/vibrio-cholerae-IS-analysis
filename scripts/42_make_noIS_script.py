import sys
src, dst = sys.argv[1], sys.argv[2]
s = open(src).read()
def rep(old, new):
    global s
    assert s.count(old) == 1, ("expected exactly one match for: " + old[:70], s.count(old))
    s = s.replace(old, new)
rep('import csv, collections, random, sys, bisect\n', 'import csv, collections, random, sys, bisect, os\n')
rep('P = f"{proj}/ppanggolin_out_unique"; random.seed(12345)\n',
    'P = os.environ.get("NEWP", f"{proj}/ppanggolin_out_noIS_run2"); P_OLD = f"{proj}/ppanggolin_out_unique"; random.seed(12345)\n'
    'SUF = os.environ.get("SUFFIX", "noIS")\nassert SUF, "SUFFIX must not be empty (it protects the original result files)"\n'
    'print("PPanGGOLiN folder used for partition labels and RGPs:", P)\n')
rep('def part_of(t): return fam_part.get(gene_fam.get(t), "other")\n',
    'gene_fam_old = {}   # ORIGINAL families, used only to define insertion events so that events are identical to the original analysis\n'
    'for line in open(f"{P_OLD}/gene_families.tsv"):\n    f = line.rstrip("\\n").split("\\t"); gene_fam_old[f[1]] = f[0]\n'
    'def part_of(t): return fam_part.get(gene_fam.get(t), "other")\n')
rep('lf, rf = gene_fam.get(lg), gene_fam.get(rg)', 'lf, rf = gene_fam_old.get(lg), gene_fam_old.get(rg)')
rep('RAW = {}; NG = [0, 0]\n',
    'REMF = os.environ.get("REMOVED", f"{proj}/noIS_removed_genes.tsv")\nREMOVED = collections.defaultdict(set)\n'
    'for i, ln in enumerate(open(REMF)):\n    if i == 0 or not ln.strip(): continue\n    p = ln.rstrip("\\n").split("\\t"); REMOVED[p[0]].add(p[4])\n'
    'NREM = sum(len(v) for v in REMOVED.values()); print("removed-gene ids loaded:", NREM, "from", REMF)\n'
    'RAW = {}; NG = [0, 0]; NDROP = [0]\n')
rep('f = line.rstrip("\\n").split("\\t"); c = b2o.get(f[0], f[0]); NG[0] += 1\n',
    'f = line.rstrip("\\n").split("\\t")\n        if f[3] in REMOVED.get(g, ()): NDROP[0] += 1; continue   # gene was not in the PPanGGOLiN input: treat as absent\n        c = b2o.get(f[0], f[0]); NG[0] += 1\n')
rep('print(f"host genes read: {NG[0]} | matched to a known contig: {NG[1]}")\n',
    'print(f"host genes read: {NG[0]} | matched to a known contig: {NG[1]} | removed genes dropped: {NDROP[0]} of {NREM} ids")\n'
    'if NREM and NDROP[0] < 0.9 * NREM: sys.exit("fewer than 90% of the removed gene ids were found in genes_host.bed - ids do not match, stop and check")\n')
rep('TAG = TAG + "_excl_single_contig"\n', 'TAG = TAG + "_excl_single_contig_" + SUF\n')
open(dst, "w").write(s); print("wrote", dst)
