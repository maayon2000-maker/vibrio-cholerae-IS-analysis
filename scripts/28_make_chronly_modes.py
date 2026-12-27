import sys
proj = sys.argv[1]
src = open(f"{proj}/bedtools_scripts/26_chronly_and_chr1_vs_chr2.py").read()
key = 'OUTF = f"{proj}/junction_chronly_{CLUCOL}_results.tsv"'
k2 = 'OUT2 = f"{proj}/junction_chr1_vs_chr2_{CLUCOL}_results.tsv"'
if key not in src or k2 not in src:
    print("SKIPPED: 26_chronly_and_chr1_vs_chr2.py does not have the expected shape"); sys.exit(0)
add = '''MODE = sys.argv[4] if len(sys.argv) > 4 else "lineage"   # lineage | nospan | all
TAG = CLUCOL if MODE == "lineage" else MODE
if MODE != "lineage":
    def representatives(sel): return {(r["genome"], r["is_id"]) for r in sel}   # every IS is its own event
if MODE == "all":
    iss = [r for r in tsv(f"{proj}/is_pangenome.tsv") if r["duplicate_genome"] == "no"]   # also keep interrupting IS
'''
new = src.replace(key, add + key.replace("{CLUCOL}", "{TAG}")).replace(k2, k2.replace("{CLUCOL}", "{TAG}"))
open(f"{proj}/bedtools_scripts/28_chronly_modes.py", "w").write(new)
print("built 28_chronly_modes.py")
