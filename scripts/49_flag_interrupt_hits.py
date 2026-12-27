import sys, csv, glob, os, re
from collections import Counter, defaultdict
proj = sys.argv[1]
dup = sys.argv[2] if len(sys.argv) > 2 else "GCF_900205735.1"          # genome left out of every count
famfile = sys.argv[3] if len(sys.argv) > 3 else "ppanggolin_out/gene_families.tsv"
TNP = re.compile(r"transposase|insertion (sequence|element)|\bIS\d|IS\w* family", re.I)

# hit gene -> gene family (spanning_families.tsv: family, partition, class, IS family, hit gene; no header)
gene2fam, fampart = {}, {}
with open(os.path.join(proj, "diamond_ex", "spanning_families.tsv")) as fh:
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if len(p) >= 5:
            gene2fam[p[4]] = p[0]
            fampart[p[0]] = p[1]
hitfams = set(gene2fam.values())

# members of those families (gene_families.tsv: family, gene, ...)
members = defaultdict(list)
with open(os.path.join(proj, famfile)) as fh:
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if len(p) >= 2 and p[0] in hitfams:
            members[p[0]].append(p[1])
need = set(g for v in members.values() for g in v)
missing = [f for f in hitfams if f not in members]

# position and product of every member gene (Bakta GFF3 CDS lines)
pos = {}
for gff in glob.glob(os.path.join(proj, "bakta_out", "*", "*.gff3")):
    gen = os.path.basename(gff)[:-5]
    with open(gff) as fh:
        for line in fh:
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
                pos[tag] = (gen, p[0], int(p[3]), int(p[4]), at.get("product", ""))

# ISEScan calls by genome and contig
isc = defaultdict(list)
with open(os.path.join(proj, "is_pangenome.tsv")) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        isc[(r["genome"], r["contig"])].append((int(r["start_1based"]), int(r["end"])))

def in_is(g):
    """True if at least half of gene g lies inside an ISEScan IS call of its own genome"""
    if g not in pos:
        return None
    gen, ctg, s, e, _ = pos[g]
    n = 0
    for a, b in isc.get((gen, ctg), []):
        n += max(0, min(e, b) - max(s, a) + 1)
    return n >= 0.5 * (e - s + 1)

gene_in_is = {g: in_is(g) for g in need}
fam_in_is = {f: sum(1 for g in members[f] if gene_in_is.get(g)) for f in members}
fam_tnp = {f: sum(1 for g in members[f] if g in pos and TNP.search(pos[g][4])) for f in members}

# the interrupting IS
rows = []
with open(os.path.join(proj, "is_interrupt.tsv")) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["status"] == "spanning_protein_hit" and r["genome"] != dup:
            g = r["best_protein"].split("|")[-1]
            r["gene"] = g
            r["fam"] = gene2fam.get(g, "NA")
            rows.append(r)

def cat(r):
    g, f = r["gene"], r["fam"]
    if gene_in_is.get(g):
        return "1 hit gene inside an ISEScan IS call"
    if fam_in_is.get(f, 0) > 0:
        return "2 family has a member inside an ISEScan IS call"
    if fam_tnp.get(f, 0) > 0:
        return "3 family has a member annotated transposase/IS"
    if g in pos and TNP.search(pos[g][4]):
        return "3 family has a member annotated transposase/IS"
    return "4 none of these signs"

for r in rows:
    r["cat"] = cat(r)
print("IS with a spanning protein hit (duplicate genome %s left out): %d" % (dup, len(rows)))
print("hit families: %d; not found in %s: %d; hit genes not found in a GFF3: %d" % (len(hitfams), famfile, len(missing), sum(1 for g in set(r['gene'] for r in rows) if g not in pos)))
print("\nIS hits by sign of an IS-related hit protein:")
c = Counter(r["cat"] for r in rows)
for k in sorted(c):
    print("  %-52s %4d  (%.1f%%)" % (k, c[k], 100.0 * c[k] / len(rows)))

print("\nFamilies hit by 3 or more IS (n IS | n genomes | members | members inside IS call | members annotated transposase | partition | top products):")
byfam = defaultdict(list)
for r in rows:
    byfam[r["fam"]].append(r)
for f, v in sorted(byfam.items(), key=lambda kv: -len(kv[1])):
    if len(v) < 3:
        break
    prods = Counter(pos[g][4] for g in members.get(f, []) if g in pos).most_common(3)
    print("%s | %d | %d | %d | %d | %d | %s | %s" % (f, len(v), len(set(r["genome"] for r in v)), len(members.get(f, [])), fam_in_is.get(f, 0), fam_tnp.get(f, 0), fampart.get(f, "NA"), "; ".join("%s x%d" % kv for kv in prods)))

out = os.path.join(proj, "interrupt_flags.tsv")
with open(out, "w") as fh:
    fh.write("\t".join(["genome", "is_id", "IS_family", "hit_gene", "gene_family", "sign", "hit_gene_product"]) + "\n")
    for r in rows:
        fh.write("\t".join([r["genome"], r["is_id"], r["family"], r["gene"], r["fam"], r["cat"], pos.get(r["gene"], ("", "", 0, 0, "NA"))[4]]) + "\n")
print("\nwrote", out)
