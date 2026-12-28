import sys, csv, random, collections, os
proj = sys.argv[1]; seed = sys.argv[2]; col = sys.argv[3]
single = ["GCF_000969235.1", "GCF_000969265.1", "GCF_003574155.1", "GCF_055389885.1"]
dup = "GCF_900205735.1"
groups = collections.defaultdict(list)
for r in csv.DictReader(open(f"{proj}/vibrio_ANI_clusters.csv")):
    g = r["genome"]
    if g in single or g == dup: continue
    groups[r[col]].append(g)
rnd = random.Random(f"{seed}-{col}")
keep = {rnd.choice(sorted(v)) for k, v in sorted(groups.items())}
allg = sorted(g for v in groups.values() for g in v)
skip = sorted([g for g in allg if g not in keep] + single)
out = f"{proj}/oneper_{col}_{seed}_skip.txt"
if os.path.exists(out): sys.exit("already exists, not overwriting: " + out)
open(out, "w").write(",".join(skip) + "\n")
print(f"groups at {col}: {len(groups)}; genomes kept (one per group): {len(keep)}; genomes skipped: {len(skip)} (includes the 4 single-contig assemblies)")
print("written:", out)
