import sys, csv, os
from collections import Counter, defaultdict
proj = sys.argv[1]
dup = sys.argv[2] if len(sys.argv) > 2 else "GCF_900205735.1"
MINTEST = 20

# flags written by script 51 (columns: genome, is_id, IS_family, hit_gene, gene_family, sign, product, ...)
flag = {}
with open(os.path.join(proj, "interrupt_flags_v3.tsv")) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        flag[r["is_id"]] = (r["sign"][0], r["gene_family"], r["hit_gene_product"], r["genome"])

st = Counter()
tested = Counter(); hits_all = Counter(); hits_1 = Counter(); hits_12 = Counter()
with open(os.path.join(proj, "is_interrupt.tsv")) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["genome"] == dup:
            continue
        st[r["status"]] += 1
        if r["status"] in ("spanning_protein_hit", "no_spanning_hit"):
            f = r["family"]
            tested[f] += 1
            if r["status"] == "spanning_protein_hit":
                s = flag.get(r["is_id"], ("?",))[0]
                hits_all[f] += 1
                if s != "1":
                    hits_1[f] += 1
                if s not in ("1", "2"):
                    hits_12[f] += 1

print("status values among the %d IS outside the duplicate genome:" % sum(st.values()))
for k, v in st.most_common():
    print("  %-30s %5d" % (k, v))
T, A, B, C = sum(tested.values()), sum(hits_all.values()), sum(hits_1.values()), sum(hits_12.values())
print("\ntested IS (no_spanning_hit + spanning_protein_hit): %d   [expected 4,334 if the status words are as assumed]" % T)
print("all spanning protein hits:                         %d  (%.2f%%)" % (A, 100.0 * A / T))
print("without sign 1 (hit gene inside an IS call):       %d  (%.2f%%)" % (B, 100.0 * B / T))
print("without signs 1 and 2 (for reference only):        %d  (%.2f%%)" % (C, 100.0 * C / T))

print("\nPer IS family with at least %d tested IS: tested | hits all (%%) | hits without sign 1 (%%)" % MINTEST)
for f, n in sorted(tested.items(), key=lambda kv: -kv[1]):
    if n < MINTEST:
        continue
    print("  %-14s %5d | %4d (%5.1f%%) | %4d (%5.1f%%)" % (f, n, hits_all[f], 100.0 * hits_all[f] / n, hits_1[f], 100.0 * hits_1[f] / n))

fam_all, fam_1 = defaultdict(list), defaultdict(list)
for iid, (s, fam, prod, gen) in flag.items():
    if gen == dup:
        continue
    fam_all[fam].append((iid, gen, prod))
    if s != "1":
        fam_1[fam].append((iid, gen, prod))
print("\ndistinct gene families hit: all %d; without sign 1 %d" % (len(fam_all), len(fam_1)))
print("families hit by 3 or more IS: all %d; without sign 1 %d" % (sum(1 for v in fam_all.values() if len(v) >= 3), sum(1 for v in fam_1.values() if len(v) >= 3)))
print("\nTop families without sign 1 (label | n IS | n genomes | hit gene product):")
for fam, v in sorted(fam_1.items(), key=lambda kv: -len(kv[1]))[:15]:
    print("  %s | %d | %d | %s" % (fam, len(v), len(set(x[1] for x in v)), Counter(x[2] for x in v).most_common(1)[0][0]))
