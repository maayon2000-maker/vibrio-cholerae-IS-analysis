import sys
proj = sys.argv[1]
t = open(f"{proj}/bedtools_scripts/28_chronly_modes.py").read()
anchor = 'OUTF = f"{proj}/junction_chronly_{TAG}_results.tsv"'
if t.count(anchor) != 1: print("SKIPPED: anchor not found"); sys.exit(0)
add = ('import os\n'
       'SKIP = set(os.environ.get("SKIP_GENOMES", "GCF_000969235.1,GCF_000969265.1,GCF_003574155.1,GCF_055389885.1").split(","))\n'
       'iss = [r for r in iss if r["genome"] not in SKIP]\n'
       'print("genomes left out (single-contig assemblies):", len(SKIP))\n'
       'TAG = TAG + "_excl_single_contig"\n')
open(f"{proj}/bedtools_scripts/36_chronly_excl_single_contig.py", "w").write(t.replace(anchor, add + anchor))
print("wrote bedtools_scripts/36_chronly_excl_single_contig.py")
