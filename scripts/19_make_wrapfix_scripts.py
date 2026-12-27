import sys
d = f"{sys.argv[1]}/bedtools_scripts"
def make(src, dst, reps):
    s = open(f"{d}/{src}").read()
    for old, new, cnt in reps:
        n = s.count(old)
        if (cnt == 0 and n < 1) or (cnt > 0 and n != cnt):
            print(f"SKIPPED {dst}: in {src} the text [{old[:60]}] occurs {n} times (expected {'1 or more' if cnt == 0 else cnt}) - nothing written"); return
        s = s.replace(old, new)
    open(f"{d}/{dst}", "w").write(s); print("wrote", dst)
FIX = '''def fixwrap(iv, L):   # region crossing the contig origin: start-1 > stop -> two pieces
    out = []
    for a, b in iv:
        if a > b: out += [(a, L), (0, b)]
        else: out.append((a, b))
    return out
RAW = {}; NG = [0, 0]'''
common = [("RAW = {}; NG = [0, 0]", FIX, 1),
          ("rgp_by.get((g, o2b[c]), [])", "fixwrap(rgp_by.get((g, o2b[c]), []), length[c])", 1)]
make("14_between_genes.py", "20_between_genes_wrapfix.py", common + [("junction_between_genes_results.tsv", "junction_wrapfix_all_results.tsv", 0)])
make("15_between_genes_nospan.py", "21_nospan_wrapfix.py", common + [("junction_between_genes_nospan_results.tsv", "junction_wrapfix_nospan_results.tsv", 0)])
make("16_lineage_events.py", "22_lineage_wrapfix.py", common + [('f"{proj}/junction_lineage_{CLUCOL}_results.tsv"', 'f"{proj}/junction_wrapfix_lineage_{CLUCOL}_results.tsv"', 1)])
make("11_label_pangenome.py", "11w_label_pangenome_wrapfix.py", [
    ("cmap = {}; genome_bp = {}", "cmap = {}; genome_bp = {}; clen = {}", 1),
    ("cmap[g][o] = b; tot += int(l)", "cmap[g][o] = b; tot += int(l); clen[(g, b)] = int(l)", 1),
    ("rgp_bp += int(r[\"stop\"]) - int(r[\"start\"]) + 1", "rgp_bp += int(r[\"length\"])", 1),
    ("for (a, b, name) in rgps.get((g, bc), []):",
     "for (a, b, name) in [p for (a0, b0, nm) in rgps.get((g, bc), []) for p in ([(a0, clen.get((g, bc), 0), nm), (1, b0, nm)] if b0 < a0 else [(a0, b0, nm)])]:", 1),
    ("is_pangenome.tsv", "is_pangenome_wrapfix.tsv", 0)])
make("17_export_figure_data.py", "23_export_figure_data_wrapfix.py", [
    ('out = f"{proj}/figure_data"', 'out = f"{proj}/figure_data_v2"', 1),
    ('f"{proj}/is_pangenome.tsv"', 'f"{proj}/is_pangenome_wrapfix.tsv"', 1),
    ('"junction_between_genes_results.tsv"', '"junction_wrapfix_all_results.tsv"', 1),
    ('"junction_between_genes_nospan_results.tsv"', '"junction_wrapfix_nospan_results.tsv"', 1),
    ('"junction_lineage_cluster_ANI99.9_results.tsv"', '"junction_wrapfix_lineage_cluster_ANI99.9_results.tsv"', 1),
    ('"junction_lineage_cluster_ANI99.99_results.tsv"', '"junction_wrapfix_lineage_cluster_ANI99.99_results.tsv"', 1),
    ("Source results are unchanged.", "Wrap-around RGPs handled (split at the contig origin). RGP bp = sum of PPanGGOLiN length column.", 1)])
