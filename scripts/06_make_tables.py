#!/usr/bin/env python3
# Step 6: one row per IS (is_table.tsv) and one row per genome (genome_table.tsv).
# Usage: python3 06_make_tables.py <project_folder>
# Nothing is removed: suspicious IS calls are FLAGGED, and main_set marks the ones to use for the main analysis.
import sys, os
from collections import Counter

proj = sys.argv[1]
base = os.path.join(proj, "bedtools_out")
LARGE_BP = 5000        # IS longer than this are flagged as large elements
SUSPECT_FRAC = 0.8     # IS and a host gene overlap by >= 80% of BOTH lengths -> suspect call

def rows(path):
    if not os.path.exists(path):
        return []
    with open(path) as fh:
        return [l.rstrip("\n").split("\t") for l in fh if l.strip()]

genomes = sorted(d for d in os.listdir(base) if os.path.exists(os.path.join(base, d, ".bt_done")))
is_hdr = ["genome", "is_id", "contig", "start_1based", "end", "length_bp", "family", "cluster",
          "isescan_type", "contig_rank", "class", "host_gene", "host_gene_product",
          "host_gene_type", "host_gene_pseudo", "host_gene_length_bp", "overlap_bp",
          "has_own_transposase_gene", "nearest_host_gene", "nearest_host_gene_product", "distance_bp",
          "overlap_frac_of_IS", "overlap_frac_of_gene", "suspect_call_on_host_gene",
          "large_element_gt5kb", "in_merged_locus", "main_set"]
is_out = open(os.path.join(proj, "is_table.tsv"), "w")
is_out.write("\t".join(is_hdr) + "\n")

per_genome, all_fams = [], set()
for g in genomes:
    d = os.path.join(base, g)
    cmap = rows(os.path.join(d, "contig_map.tsv"))
    lens = {c[1]: int(c[2]) for c in cmap}
    order = sorted(lens, key=lambda k: -lens[k])
    rank = {c: ("chr1" if i == 0 else "chr2" if i == 1 else "other") for i, c in enumerate(order)}
    genome_len = sum(lens.values())

    is_rows = rows(os.path.join(d, "is.bed"))
    host = {}
    for r in rows(os.path.join(d, "is_x_hostgenes.tsv")):
        host.setdefault(r[3], []).append(r)
    own = {r[3] for r in rows(os.path.join(d, "is_x_isowngenes.tsv"))}
    near = {r[3]: r for r in rows(os.path.join(d, "is_closest_hostgene.tsv"))}
    n_merged = len(rows(os.path.join(d, "is_merged.tsv")))

    # IS calls that overlap or touch another IS call on the same contig
    by_contig, merged_ids = {}, set()
    for r in is_rows:
        by_contig.setdefault(r[0], []).append((int(r[1]), int(r[2]), r[3]))
    for lst in by_contig.values():
        lst.sort()
        prev = None
        for s, e, i in lst:
            if prev and s <= prev[1]:
                merged_ids.add(i); merged_ids.add(prev[2])
                prev = (prev[0], max(prev[1], e), prev[2])
            else:
                prev = (s, e, i)

    cls, fam, typ, rk, mcls = Counter(), Counter(), Counter(), Counter(), Counter()
    interrupted, n_suspect, n_large, n_main = set(), 0, 0, 0
    for r in is_rows:
        isid, contig = r[3], r[0]
        length = int(r[2]) - int(r[1])
        hits = host.get(isid, [])
        inside = [h for h in hits if int(h[18]) == length]
        if inside:
            c, h = "inside_host_gene", min(inside, key=lambda x: int(x[11]) - int(x[10]))
            interrupted.add(h[12])
        elif hits:
            c, h = "partial_overlap_host_gene", max(hits, key=lambda x: int(x[18]))
        else:
            c, h = "intergenic", None
        suspect = any(int(x[18]) / length >= SUSPECT_FRAC and
                      int(x[18]) / (int(x[11]) - int(x[10])) >= SUSPECT_FRAC for x in hits)
        large = length > LARGE_BP
        main = (r[8] == "c") and not suspect and not large
        nr = near.get(isid)
        if nr and nr[9] != ".":
            nl, np_, dist = nr[12], nr[15], nr[18]
        else:
            nl, np_, dist = "NA", "NA", "NA"
        glen = int(h[11]) - int(h[10]) if h else None
        is_out.write("\t".join([
            g, isid, contig, str(int(r[1]) + 1), r[2], str(length), r[6], r[7], r[8], rank[contig], c,
            h[12] if h else "NA", h[15] if h else "NA", h[16] if h else "NA",
            h[17] if h else "NA", str(glen) if h else "NA", h[18] if h else "0",
            "yes" if isid in own else "no", nl, np_, dist,
            f"{int(h[18]) / length:.3f}" if h else "NA", f"{int(h[18]) / glen:.3f}" if h else "NA",
            "yes" if suspect else "no", "yes" if large else "no",
            "yes" if isid in merged_ids else "no", "yes" if main else "no"]) + "\n")
        cls[c] += 1; fam[r[6]] += 1; typ[r[8]] += 1; rk[rank[contig]] += 1
        n_suspect += suspect; n_large += large
        if main:
            n_main += 1; mcls[c] += 1
    all_fams.update(fam)
    per_genome.append((g, len(cmap), genome_len, len(is_rows), n_merged, cls, fam, typ, rk,
                       len(interrupted), sum(1 for r in is_rows if r[3] in own),
                       n_main, mcls, n_suspect, n_large, len(merged_ids)))
is_out.close()

fams = sorted(all_fams)
hdr = ["genome", "n_contigs", "genome_length_bp", "n_IS", "IS_per_Mb", "n_IS_loci_after_merge",
       "n_type_c", "n_type_p", "n_IS_chr1", "n_IS_chr2", "n_IS_other_contigs",
       "n_IS_inside_host_gene", "n_IS_partial_overlap_host_gene", "n_IS_intergenic",
       "n_host_genes_interrupted", "n_IS_with_own_transposase_gene",
       "n_IS_main", "IS_per_Mb_main", "n_main_inside_host_gene", "n_main_partial_overlap_host_gene",
       "n_main_intergenic", "n_suspect_calls", "n_large_elements", "n_IS_in_merged_loci"] + \
      ["fam_" + f for f in fams]
with open(os.path.join(proj, "genome_table.tsv"), "w") as w:
    w.write("\t".join(hdr) + "\n")
    for g, nc, gl, n, nm, cls, fam, typ, rk, ni, nown, nmain, mcls, nsus, nlarge, nmg in per_genome:
        w.write("\t".join([g, str(nc), str(gl), str(n), f"{n / gl * 1e6:.3f}", str(nm),
                           str(typ["c"]), str(typ["p"]), str(rk["chr1"]), str(rk["chr2"]), str(rk["other"]),
                           str(cls["inside_host_gene"]), str(cls["partial_overlap_host_gene"]),
                           str(cls["intergenic"]), str(ni), str(nown),
                           str(nmain), f"{nmain / gl * 1e6:.3f}", str(mcls["inside_host_gene"]),
                           str(mcls["partial_overlap_host_gene"]), str(mcls["intergenic"]),
                           str(nsus), str(nlarge), str(nmg)] +
                          [str(fam[f]) for f in fams]) + "\n")
print(f"genomes in table: {len(per_genome)}")
