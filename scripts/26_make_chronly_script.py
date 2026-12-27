import sys
proj = sys.argv[1]
src = open(f"{proj}/bedtools_scripts/22_lineage_wrapfix.py").read()
key = 'OUTF = f"'
if key not in src or "MEAS = " not in src:
    print("SKIPPED: 22_lineage_wrapfix.py does not have the expected shape"); sys.exit(0)
head = src.split(key)[0]
tail = r'''
OUTF = f"{proj}/junction_chronly_{CLUCOL}_results.tsv"
OUT2 = f"{proj}/junction_chr1_vs_chr2_{CLUCOL}_results.tsv"
out = open(OUTF, "w"); out2 = open(OUT2, "w")
out.write("set\tstratum\tmeasure\tn_events\tn_between_genes_observed\tobserved_proportion\texpected_mean\texpected_2.5%\texpected_97.5%\tp_two_sided\n")
out2.write("set\tmeasure\tn_between_chr1\tn_between_chr2\tobs_chr1\texp_chr1\tobs_chr2\texp_chr2\texcess_chr1\texcess_chr2\tdiff_of_excess\tnull_2.5%\tnull_97.5%\tp_two_sided\n")
STRATA = {"chromosomes": ("chr1", "chr2"), "chr1": ("chr1",), "chr2": ("chr2",)}
for setname in ("main_set", "sens_set"):
    sel = [r for r in iss if r[setname] == "yes" and (r["genome"], r["contig"]) in RAW and r["contig_rank"] in ("chr1", "chr2")]
    REP = representatives(sel)
    print(f"{setname}: {len(sel)} IS on chromosome 1 or 2 -> {len(REP)} unique insertion events ({CLUCOL})")
    byc = collections.defaultdict(list)
    for r in sel: byc[(r["genome"], r["contig"])].append((int(r["start_1based"]) - 1, int(r["end"]), r["contig_rank"], (r["genome"], r["is_id"]) in REP))
    cuts = {k: Cut(k, [(a, b) for a, b, _, _ in v]) for k, v in byc.items()}
    obs, targets = {}, {}
    for s, ranks in STRATA.items():
        items, tg = [], []
        for k, v in byc.items():
            for a, b, rank, isrep in v:
                if isrep and rank in ranks:
                    items.append(cuts[k].classify(cuts[k].f(a))); tg.append(k)
        targets[s] = tg; obs[s] = props(items) if items else None
    sims = {s: {m: [] for m in MEAS} for s in STRATA}; paired = {m: [] for m in MEAS}
    for _ in range(NPERM):
        res = {s: props([cuts[k].classify(random.randint(0, cuts[k].L)) for k in targets[s]]) if targets[s] else None for s in STRATA}
        for s in STRATA:
            if res[s]:
                for m in MEAS: sims[s][m].append(res[s][0][m])
        if res["chr1"] and res["chr2"]:
            for m in MEAS: paired[m].append((res["chr1"][0][m], res["chr2"][0][m]))
    for s in STRATA:
        if not obs[s]: continue
        op, nb = obs[s]
        for m in MEAS:
            v = sorted(sims[s][m]); mean = sum(v) / len(v)
            lo, hi = v[int(0.025 * (len(v) - 1))], v[int(0.975 * (len(v) - 1))]
            ge = sum(x >= op[m] for x in v); le = sum(x <= op[m] for x in v)
            p = min(1.0, 2 * (min(ge, le) + 1) / (len(v) + 1))
            out.write(f"{setname}\t{s}\t{m}\t{len(targets[s])}\t{nb}\t{op[m]:.4f}\t{mean:.4f}\t{lo:.4f}\t{hi:.4f}\t{p:.4f}\n")
            print(f"{setname:9s} {s:11s} {m:42s} n_between={nb:5d} obs={op[m]:.3f} exp={mean:.3f} [{lo:.3f},{hi:.3f}] p={p:.4f}")
    if obs["chr1"] and obs["chr2"]:
        (o1, n1), (o2, n2) = obs["chr1"], obs["chr2"]
        for m in MEAS:
            e1 = sum(a for a, b in paired[m]) / len(paired[m]); e2 = sum(b for a, b in paired[m]) / len(paired[m])
            dobs = (o1[m] - e1) - (o2[m] - e2)
            null = sorted((a - e1) - (b - e2) for a, b in paired[m])
            lo, hi = null[int(0.025 * (len(null) - 1))], null[int(0.975 * (len(null) - 1))]
            p = (1 + sum(abs(x) >= abs(dobs) for x in null)) / (len(null) + 1)
            out2.write(f"{setname}\t{m}\t{n1}\t{n2}\t{o1[m]:.4f}\t{e1:.4f}\t{o2[m]:.4f}\t{e2:.4f}\t{o1[m]-e1:.4f}\t{o2[m]-e2:.4f}\t{dobs:.4f}\t{lo:.4f}\t{hi:.4f}\t{p:.4f}\n")
            print(f"CHR1 vs CHR2 {setname:9s} {m:42s} excess chr1={o1[m]-e1:+.3f} chr2={o2[m]-e2:+.3f} diff={dobs:+.3f} null[{lo:+.3f},{hi:+.3f}] p={p:.4f}")
out.close(); out2.close(); print("wrote", OUTF, "and", OUT2)
'''
open(f"{proj}/bedtools_scripts/26_chronly_and_chr1_vs_chr2.py", "w").write(head + tail)
print("built 26_chronly_and_chr1_vs_chr2.py")
