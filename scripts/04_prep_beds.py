#!/usr/bin/env python3
# Step 4a: build BED files for ONE genome from ISEScan (.csv) and Bakta (.gff3).
# Usage: python3 04_prep_beds.py <accession> <project_folder>
import sys, os, re, csv
from urllib.parse import unquote

acc, proj = sys.argv[1], sys.argv[2]
out = os.path.join(proj, "bedtools_out", acc)
os.makedirs(out, exist_ok=True)

GENE_TYPES = {"CDS", "tRNA", "tmRNA", "rRNA", "ncRNA", "ncRNA-region"}
IS_OWN = re.compile(r"transpos|insertion sequence|\bIS\d", re.I)

# Contig names and lengths from the ORIGINAL genome FASTA (ISEScan used these names)
orig, name, n = [], None, 0
with open(os.path.join(proj, "genomes", acc + ".fna")) as fh:
    for line in fh:
        if line.startswith(">"):
            if name is not None:
                orig.append((name, n))
            name, n = line[1:].split()[0], 0
        else:
            n += len(line.strip())
if name is not None:
    orig.append((name, n))

# Contig names and lengths as Bakta renamed them (contig_1, contig_2, ...)
gff = os.path.join(proj, "bakta_out", acc, acc + ".gff3")
bak = []
with open(gff) as fh:
    for line in fh:
        if line.startswith("##sequence-region"):
            p = line.split()
            bak.append((p[1], int(p[3])))
        elif line.startswith("##FASTA"):
            break

# Only trust the name map if count and every length agree
if len(orig) != len(bak) or any(o[1] != b[1] for o, b in zip(orig, bak)):
    sys.stderr.write(f"{acc}: contig count or length differs between genome FASTA and Bakta GFF3\n")
    sys.exit(2)
cmap = {b[0]: o[0] for o, b in zip(orig, bak)}
orig_names = {o[0] for o in orig}
with open(os.path.join(out, "contig_map.tsv"), "w") as fh:
    for o, b in zip(orig, bak):
        fh.write(f"{b[0]}\t{o[0]}\t{o[1]}\n")

# IS elements first (also needed to spot genes that lie inside an IS)
# BED = contig, start(0-based), end, IS_id, ., ., family, cluster, type
csvp = os.path.join(proj, "isescan_out", acc, "genomes", acc + ".fna.csv")
if not os.path.exists(csvp):
    sys.stderr.write(f"{acc}: ISEScan file not found: {csvp}\n")
    sys.exit(4)
is_rows, bad = [], 0
with open(csvp, newline="") as fh:
    for r in csv.DictReader(fh):
        if r["seqID"] not in orig_names:
            bad += 1
            continue
        b, e = sorted((int(r["isBegin"]), int(r["isEnd"])))
        is_rows.append((r["seqID"], b - 1, e, r["family"], r["cluster"], r["type"]))
if bad:
    sys.stderr.write(f"{acc}: {bad} ISEScan rows have a contig name not in the genome FASTA\n")
    sys.exit(3)
with open(os.path.join(out, "is.bed"), "w") as w:
    for i, (c, s, e, fam, clu, t) in enumerate(is_rows, 1):
        w.write("\t".join([c, str(s), str(e), f"{acc}_IS{i:03d}", ".", ".", fam, clu, t]) + "\n")
is_by_contig = {}
for c, s, e, *_ in is_rows:
    is_by_contig.setdefault(c, []).append((s, e))

# Genes: BED = contig, start(0-based), end, locus_tag, ., strand, product, feature_type, pseudo(0/1)
# A gene is "IS-encoded" (not a host gene) if its product name looks like a transposase
# OR if the whole gene lies inside an ISEScan IS interval.
with open(os.path.join(out, "genes_all.bed"), "w") as fa, \
     open(os.path.join(out, "genes_host.bed"), "w") as fhost, \
     open(os.path.join(out, "genes_isown.bed"), "w") as fown, \
     open(gff) as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        c = line.rstrip("\n").split("\t")
        if len(c) < 9 or c[2] not in GENE_TYPES or c[0] not in cmap:
            continue
        attrs = {}
        for kv in c[8].split(";"):
            if "=" in kv:
                k, v = kv.split("=", 1)
                attrs[k] = unquote(v)
        locus = attrs.get("locus_tag") or attrs.get("ID", "NA")
        product = (attrs.get("product") or attrs.get("Name") or "NA").replace("\t", " ")
        pseudo = 1 if "pseudo" in attrs else 0
        contig, gs, ge = cmap[c[0]], int(c[3]) - 1, int(c[4])
        inside_is = any(s <= gs and ge <= e for s, e in is_by_contig.get(contig, []))
        row = "\t".join([contig, str(gs), str(ge), locus, ".", c[6],
                         product, c[2], str(pseudo)]) + "\n"
        fa.write(row)
        (fown if (IS_OWN.search(product) or inside_is) else fhost).write(row)
