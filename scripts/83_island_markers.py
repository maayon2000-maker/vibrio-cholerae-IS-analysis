import sys, csv, re, collections
proj = sys.argv[1]
vc_genome = sys.argv[2] if len(sys.argv) > 2 else None
SKIP = {"GCF_000969235.1", "GCF_000969265.1", "GCF_003574155.1", "GCF_055389885.1"}
TRUE = {"1", "true", "t", "yes", "y"}
MARK = [
    ("TCP / VPI-1 type", re.compile(r"toxin-coregulated|ToxT|accessory colonization factor", re.I)),
    ("CTX phage", re.compile(r"cholera enterotoxin|zona occludens|CTXphi", re.I)),
    ("sialic acid genes", re.compile(r"sialic|neuraminate|sialidase", re.I)),
    ("LPS / O-antigen / capsule", re.compile(r"\bRfb[A-Z]|O-antigen|lipopolysaccharide|capsul", re.I)),
    ("integron integrase", re.compile(r"integron integrase", re.I)),
]
TA = re.compile(r"antitoxin|toxin|RelE|RelB|HigA|HigB|ParD|YafQ|mRNA interferase", re.I)
TA_LABEL = "toxin-antitoxin rich (5 or more genes)"
VC = re.compile(r"VC[_-](A?)(\d{3,4})")
rows = list(csv.DictReader(open(f"{proj}/is_pangenome.tsv"), delimiter="\t"))
print("main_set values:", dict(collections.Counter(r["main_set"] for r in rows)))
print("rgp_status values:", dict(collections.Counter(r["rgp_status"] for r in rows)))
rows = [r for r in rows if r["main_set"].strip().lower() in TRUE and r["genome"] not in SKIP]
print("main-set IS kept (177-genome set):", len(rows))
iss = collections.defaultdict(list)
n_in = 0
for r in rows:
    if r["rgp_id"] not in ("NA", ""):
        iss[r["rgp_id"]].append((r["family"], r["rgp_status"]))
        n_in += 1
print("main-set IS in an island (inside or edge):", n_in)
regs = collections.defaultdict(list)
for r in csv.DictReader(open(f"{proj}/ppanggolin_out_unique/regions_of_genomic_plasticity.tsv"), delimiter="\t"):
    if r["genome"] not in SKIP:
        regs[r["genome"]].append(r)
out = []
vcprint = []
missing = 0
for g, rl in regs.items():
    try:
        b2o = {}
        for line in open(f"{proj}/bedtools_out/{g}/contig_map.tsv"):
            f = line.rstrip("\n").split("\t")
            b2o[f[0]] = f[1]
        genes = collections.defaultdict(list)
        for line in open(f"{proj}/bedtools_out/{g}/genes_all.bed"):
            f = line.rstrip("\n").split("\t")
            genes[f[0]].append((int(f[1]) + 1, int(f[2]), f[6]))
    except FileNotFoundError:
        missing += 1
        continue
    for r in rl:
        oc = b2o.get(r["contig"], r["contig"])
        s, e = int(r["start"]), int(r["stop"])
        prods = [x[2] for x in genes[oc] if x[0] >= s and x[1] <= e]
        marks = []
        nta = 0
        for p in prods:
            hit = False
            for name, rx in MARK[:2]:
                if rx.search(p):
                    hit = True
            if not hit and TA.search(p):
                nta += 1
        for name, rx in MARK:
            if any(rx.search(p) for p in prods):
                marks.append(name)
        if nta >= 5:
            marks.append(TA_LABEL)
        il = iss.get(r["region"], [])
        out.append((g, r["region"], oc, s, e, e - s + 1, len(prods), marks, il))
        if g == vc_genome and il:
            tags = sorted(set((m.group(1), int(m.group(2))) for p in prods for m in VC.finditer(p)))
            vcprint.append((r["region"], oc, s, e, tags))
print("genomes with island data:", len(regs) - missing, "| genomes skipped for missing files:", missing)
w = open(f"{proj}/island_marker_tally.tsv", "w")
w.write("genome\tregion\tcontig\tstart\tstop\tsize_bp\tn_genes\tmarkers\tn_IS\tIS_families\tIS_status\n")
for g, rg, oc, s, e, sz, ng, marks, il in out:
    fams = ",".join(sorted(f for f, _ in il))
    sts = ",".join(sorted(t for _, t in il))
    w.write(f"{g}\t{rg}\t{oc}\t{s}\t{e}\t{sz}\t{ng}\t{';'.join(marks) or 'none'}\t{len(il)}\t{fams or '-'}\t{sts or '-'}\n")
w.close()
print("total islands:", len(out), "| islands carrying at least 1 IS:", sum(1 for x in out if x[8]))
labels = [m[0] for m in MARK] + [TA_LABEL, "none of these markers"]
print()
print("%-40s %8s %12s %8s %8s  %s" % ("island type", "islands", "with 1+ IS", "genomes", "IS", "IS families (count)"))
for lab in labels:
    sel = [x for x in out if (lab in x[7] if lab != "none of these markers" else not x[7])]
    withis = [x for x in sel if x[8]]
    gen = len(set(x[0] for x in withis))
    nis = sum(len(x[8]) for x in withis)
    fam = collections.Counter(f for x in withis for f, _ in x[8])
    print("%-40s %8d %12d %8d %8d  %s" % (lab, len(sel), len(withis), gen, nis, ", ".join(f"{a} {b}" for a, b in fam.most_common(4))))
marked_is = sum(len(x[8]) for x in out if x[7] and x[8])
print()
print("IS in islands with at least one marker:", marked_is, "of", sum(len(x[8]) for x in out), "IS found in island tables (an IS in an island with two markers counts once here)")
if vc_genome:
    print()
    print("VC numbers found in gene product names, genome", vc_genome, "(names transferred by annotation; can refer to paralogs)")
    for rg, oc, s, e, tags in vcprint:
        txt = ", ".join(("A" if a else "") + str(n) for a, n in tags)
        print(f"  {rg}  {oc}:{s}-{e}  VC numbers: {txt or 'none'}")
