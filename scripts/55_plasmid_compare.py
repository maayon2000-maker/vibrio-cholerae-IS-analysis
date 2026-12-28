import sys, os, csv, hashlib
from collections import Counter
proj, dup = sys.argv[1], sys.argv[2]
J = lambda *a: os.path.join(proj, *a)
FIVE = [("GCF_034008165.1", "NZ_CP134059.1"), ("GCF_042604665.1", "NZ_CP158976.1"), ("GCF_047524955.2", "NZ_CP194676.1"),
        ("GCF_056770475.1", "NZ_JBWDFN010000003.1"), ("GCF_937000105.1", "NZ_OW443149.1")]
def load(gen):
    d, name = {}, None
    for line in open(J("genomes", gen + ".fna")):
        if line.startswith(">"):
            name = line[1:].split()[0]; d[name] = []
        else:
            d[name].append(line.strip().upper())
    return {k: "".join(v) for k, v in d.items()}
comp = str.maketrans("ACGT", "TGCA")
rc = lambda s: s.translate(comp)[::-1]
def align(ref, q):
    L = len(ref)
    for strand, s in (("same strand", q), ("reverse complement", rc(q))):
        dd = s + s[:30]
        for i in range(10):
            o = i * (L // 10); k = ref[o:o + 31]
            if "N" in k: continue
            p = dd.find(k)
            if p >= 0 and dd.find(k, p + 1) < 0:
                sh = (p - o) % L
                return strand, sh, s[sh:] + s[:sh]
    return None, None, None
print("PART 1: the five 139,375 bp contigs compared base by base")
seqs = {}
for g, c in FIVE:
    seqs[g] = load(g)[c]
    print(g, c, len(seqs[g]), "bp, md5", hashlib.md5(seqs[g].encode()).hexdigest()[:8])
ref_g = FIVE[0][0]; ref = seqs[ref_g]; norm = {ref_g: ref}
for g, c in FIVE[1:]:
    strand, sh, s = align(ref, seqs[g])
    if s is None or len(s) != len(ref):
        print(g, "no unique anchor found; not compared"); continue
    norm[g] = s
    mm = [i for i in range(len(ref)) if ref[i] != s[i]]
    print(g, "vs", ref_g, ":", strand, "| rotated by", sh, "| mismatches:", len(mm), "| first positions (1-based):", [m + 1 for m in mm[:10]])
gl = list(norm)
print("pairwise mismatches after rotation (equal length, substitutions only; an insertion or deletion would show as many mismatches):")
for i in range(len(gl)):
    for j in range(i + 1, len(gl)):
        a, b = norm[gl[i]], norm[gl[j]]
        print(" ", gl[i], gl[j], sum(1 for x, y in zip(a, b) if x != y))
print("md5 after rotation:", {g: hashlib.md5(norm[g].encode()).hexdigest()[:8] for g in gl})
print("\nPART 2: the contigs that carry IS and are not chromosome 1 or 2")
rows = [r for r in csv.DictReader(open(J("is_pangenome.tsv")), delimiter="\t") if r["genome"] != dup]
print("class values:", dict(Counter(r["class"] for r in rows)))
oth = sorted(set((r["genome"], r["contig"]) for r in rows if r["class"] not in ("chr1", "chr2")))
print("distinct contigs:", len(oth))
os.makedirs(J("plasmid_check"), exist_ok=True)
with open(J("plasmid_check", "other_contigs_all.fna"), "w") as out:
    for g, c in oth:
        s = load(g)[c]
        out.write(">%s|%s\n" % (g, c))
        for i in range(0, len(s), 80): out.write(s[i:i + 80] + "\n")
        print(g, c, len(s), "bp", "| in the five" if (g, c) in FIVE else "")
