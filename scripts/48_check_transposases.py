import sys, csv, glob, os
proj = sys.argv[1]
fams = sys.argv[2:] or ["FHBCLA_02546", "GHIEKK_01595"]

# 1. hit genes of the chosen gene families (spanning_families.tsv has no header:
#    family, partition, class, IS family, hit gene)
hit_of_fam = {f: [] for f in fams}
with open(os.path.join(proj, "diamond_ex", "spanning_families.tsv")) as fh:
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if len(p) >= 5 and p[0] in hit_of_fam:
            hit_of_fam[p[0]].append(p[4])
genes = set(g for v in hit_of_fam.values() for g in v)

# 2. the IS whose best hit is one of those genes
rows = []
with open(os.path.join(proj, "is_interrupt.tsv")) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["best_protein"] in genes:
            rows.append(r)

# 3. where those genes sit (Bakta GFF3, CDS lines only; stop at the embedded FASTA)
loc = {}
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
            if tag in genes and tag not in loc:
                loc[tag] = (gen, p[0], int(p[3]), int(p[4]), p[6], at.get("product", ""))

# 4. ISEScan calls (is_pangenome.tsv) by genome
isc = {}
with open(os.path.join(proj, "is_pangenome.tsv")) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        isc.setdefault(r["genome"], []).append(r)

print("Families checked:", ", ".join(fams))
for f in fams:
    print("\n=== gene family", f, "| hit genes:", sorted(set(hit_of_fam[f])), "| rows in spanning_families:", len(hit_of_fam[f]))
for g in sorted(genes):
    if g not in loc:
        print("\nHit gene", g, ": NOT FOUND in any Bakta GFF3")
        continue
    gen, ctg, s, e, st, prod = loc[g]
    print("\nHit gene", g, "| genome", gen, "| contig", ctg, "| %d-%d (%s, %d bp) | product: %s" % (s, e, st, e - s + 1, prod))
    over = [r for r in isc.get(gen, []) if r["contig"] == ctg and int(r["start_1based"]) <= e and int(r["end"]) >= s]
    if not over:
        print("   No ISEScan IS call overlaps this gene.")
    for r in over:
        a, b = int(r["start_1based"]), int(r["end"])
        rel = "gene lies INSIDE this IS call" if a <= s and b >= e else "partial overlap with this IS call"
        print("   %s: %s %s family=%s type=%s %d-%d (%d bp)" % (rel, r["genome"], r["is_id"], r["family"], r["isescan_type"], a, b, b - a + 1))

print("\nIS that interrupt these genes:")
print("\t".join(["genome", "is_id", "IS_family", "class", "status", "best_protein", "pident", "aa_len"]))
for r in sorted(rows, key=lambda x: (x["best_protein"], x["genome"])):
    print("\t".join([r["genome"], r["is_id"], r["family"], r["class"], r["status"], r["best_protein"], r["best_pident"], r["best_aa_len"]]))
print("n IS rows:", len(rows))
