import sys, csv, glob, os, re
from collections import Counter, defaultdict
proj = sys.argv[1]
dup = sys.argv[2] if len(sys.argv) > 2 else "GCF_900205735.1"          # genome left out of every count
famfile = sys.argv[3] if len(sys.argv) > 3 else "ppanggolin_out/gene_families.tsv"
TNP = re.compile(r"transposase|insertion (sequence|element)|\bIS\d|IS\w* family", re.I)

# hit gene -> family label (spanning_families.tsv: label, partition, class, IS family, hit gene; no header).
# The label is the locus tag of the family's representative gene.
gene2lab, labpart = {}, {}
with open(os.path.join(proj, "diamond_ex", "spanning_families.tsv")) as fh:
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if len(p) >= 5:
            gene2lab[p[4]] = p[0]
            labpart[p[0]] = p[1]
labels = set(gene2lab.values())

# gene_families.tsv: internal family id, internal gene id, locus tag, fragment flag
locus2fam, fam2genes = {}, defaultdict(list)
with open(os.path.join(proj, famfile)) as fh:
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if len(p) >= 3 and p[2]:
            locus2fam[p[2]] = p[0]
            fam2genes[p[0]].append(p[2])

lab2fam = {l: locus2fam.get(l) for l in labels}
nolab = [l for l in labels if lab2fam[l] is None]
mismatch = [g for g, l in gene2lab.items() if locus2fam.get(g) != lab2fam.get(l)]
members = {l: fam2genes[lab2fam[l]] for l in labels if lab2fam[l]}
need = set(g for v in members.values() for g in v)

# Bakta calls the contigs contig_1, contig_2 ... in the order of the genome file; ISEScan uses the accession names.
def genome_records(gen):
    ids, lens = [], []
    with open(os.path.join(proj, "genomes", gen + ".fna")) as fh:
        for line in fh:
            if line.startswith(">"):
                ids.append(line[1:].split()[0]); lens.append(0)
            else:
                lens[-1] += len(line.strip())
    return ids, lens

pos, badmap, nmap = {}, [], 0
for gff in glob.glob(os.path.join(proj, "bakta_out", "*", "*.gff3")):
    gen = os.path.basename(gff)[:-5]
    seqlen, genes = {}, []
    with open(gff) as fh:
        for line in fh:
            if line.startswith("##sequence-region"):
                q = line.split()
                seqlen[q[1]] = int(q[3])
                continue
            if line.startswith("##FASTA"):
                break
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "CDS":
                continue
            at = dict(x.split("=", 1) for x in p[8].split(";") if "=" in x)
            tag = at.get("locus_tag") or at.get("ID")
            if tag in need:
                genes.append((tag, p[0], int(p[3]), int(p[4]), at.get("product", "")))
    if not genes:
        continue
    try:
        ids, lens = genome_records(gen)
    except IOError:
        badmap.append(gen); continue
    name = {}
    ok = True
    for i, (cid, ln) in enumerate(zip(ids, lens), 1):
        name["contig_%d" % i] = cid
        if seqlen.get("contig_%d" % i) != ln:
            ok = False
    if not ok or len(ids) != len(seqlen):
        badmap.append(gen); continue
    nmap += 1
    for tag, c, s, e, prod in genes:
        pos[tag] = (gen, name[c], s, e, prod)

# ISEScan calls by genome and contig
isc = defaultdict(list)
with open(os.path.join(proj, "is_pangenome.tsv")) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        isc[(r["genome"], r["contig"])].append((int(r["start_1based"]), int(r["end"]), r["family"], r["is_id"]))

def in_is(g):
    """(True/False, IS family, IS id) : True if at least half of gene g lies inside an ISEScan IS call of its own genome"""
    if g not in pos:
        return (None, "", "")
    gen, ctg, s, e, _ = pos[g]
    best = (0, "", "")
    for a, b, fam, iid in isc.get((gen, ctg), []):
        n = max(0, min(e, b) - max(s, a) + 1)
        if n > best[0]:
            best = (n, fam, iid)
    return (best[0] >= 0.5 * (e - s + 1), best[1], best[2])

gene_in_is = {g: in_is(g) for g in need}
def usable(g):
    return g in pos and pos[g][0] != dup
fam_in_is = {l: sum(1 for g in members[l] if usable(g) and gene_in_is[g][0]) for l in members}
fam_tnp = {l: sum(1 for g in members[l] if usable(g) and TNP.search(pos[g][4])) for l in members}
fam_n = {l: sum(1 for g in members[l] if usable(g)) for l in members}

# the interrupting IS
rows = []
with open(os.path.join(proj, "is_interrupt.tsv")) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["status"] == "spanning_protein_hit" and r["genome"] != dup:
            g = r["best_protein"].split("|")[-1]
            r["gene"] = g
            r["fam"] = gene2lab.get(g, "NA")
            rows.append(r)

def cat(r):
    g, f = r["gene"], r["fam"]
    if gene_in_is.get(g, (None,))[0]:
        return "1 hit gene inside an ISEScan IS call"
    if fam_in_is.get(f, 0) > 0:
        return "2 family has a member inside an ISEScan IS call"
    if fam_tnp.get(f, 0) > 0 or (g in pos and TNP.search(pos[g][4])):
        return "3 family has a member annotated transposase/IS"
    return "4 none of these signs"

for r in rows:
    r["cat"] = cat(r)
hitgenes = set(r["gene"] for r in rows)
print("IS with a spanning protein hit (duplicate genome %s left out): %d" % (dup, len(rows)))
print("families: %d; labels not found: %d; hit genes whose family differs from their label's family: %d; hit genes without a GFF3 line or contig map: %d" % (len(labels), len(nolab), len(mismatch), sum(1 for g in hitgenes if g not in pos)))
print("genomes whose contig_N names were mapped to accessions (lengths checked): %d; genomes where the map failed: %d %s" % (nmap, len(badmap), badmap[:5]))
print("\nIS hits by sign of an IS-related hit protein:")
c = Counter(r["cat"] for r in rows)
for k in sorted(c):
    print("  %-52s %4d  (%.1f%%)" % (k, c[k], 100.0 * c[k] / len(rows)))
s1 = [r for r in rows if r["cat"].startswith("1")]
same = sum(1 for r in s1 if gene_in_is[r["gene"]][1] == r["family"])
print("\nOf the %d hits under sign 1, the IS call containing the hit gene has the SAME IS family as the interrupting IS in %d, a different family in %d." % (len(s1), same, len(s1) - same))

print("\nFamilies hit by 3 or more IS (label | n IS | n genomes | members | members inside IS call | members annotated transposase | partition | top member products):")
byfam = defaultdict(list)
for r in rows:
    byfam[r["fam"]].append(r)
for f, v in sorted(byfam.items(), key=lambda kv: -len(kv[1])):
    if len(v) < 3:
        break
    prods = Counter(pos[g][4] for g in members.get(f, []) if usable(g)).most_common(3)
    print("%s | %d | %d | %d | %d | %d | %s | %s" % (f, len(v), len(set(r["genome"] for r in v)), fam_n.get(f, 0), fam_in_is.get(f, 0), fam_tnp.get(f, 0), labpart.get(f, "NA"), "; ".join("%s x%d" % kv for kv in prods)))

out = os.path.join(proj, "interrupt_flags_v3.tsv")
with open(out, "w") as fh:
    fh.write("\t".join(["genome", "is_id", "IS_family", "hit_gene", "gene_family", "sign", "hit_gene_product", "IS_call_containing_hit_gene", "its_IS_family"]) + "\n")
    for r in rows:
        gi = gene_in_is.get(r["gene"], (None, "", ""))
        fh.write("\t".join([r["genome"], r["is_id"], r["family"], r["gene"], r["fam"], r["cat"], pos.get(r["gene"], ("", "", 0, 0, "NA"))[4], gi[2] if gi[0] else "", gi[1] if gi[0] else ""]) + "\n")
print("\nwrote", out)
