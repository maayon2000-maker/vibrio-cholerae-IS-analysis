import csv, sys
proj = sys.argv[1]; tag = sys.argv[2]
SUF = sys.argv[3] if len(sys.argv) > 3 else "noIS"
a = f"{proj}/junction_chronly_{tag}_excl_single_contig_results.tsv"
b = f"{proj}/junction_chronly_{tag}_excl_single_contig_{SUF}_results.tsv"
def rd(p): return {(r["set"], r["stratum"], r["measure"]): r for r in csv.DictReader(open(p), delimiter="\t")}
A, B = rd(a), rd(b)
print(f"=== {tag}: original vs {SUF} (RGPs and partitions from the rerun; events and IS list unchanged) ===")
for st in ("main_set", "sens_set"):
    print(f"\n{st}, chromosomes 1+2 together   [n_btw, observed, expected, ratio]: original | {SUF}")
    print(f"{'measure':44s} {'n_btw':>6s} {'obs':>6s} {'exp':>6s} {'ratio':>6s} | {'n_btw':>6s} {'obs':>6s} {'exp':>6s} {'ratio':>6s}")
    for m in ["in_RGP_given_between", "between_genes_both_persistent", "between_genes_persistent_plus_accessory",
              "between_genes_both_accessory", "between_genes_other_or_contig_edge"]:
        k = (st, "chromosomes", m)
        if k not in A or k not in B: continue
        x, y = A[k], B[k]
        f = lambda r: (int(r["n_between_genes_observed"]), float(r["observed_proportion"]), float(r["expected_mean"]),
                       float(r["observed_proportion"]) / float(r["expected_mean"]) if float(r["expected_mean"]) > 0 else float("nan"))
        fx, fy = f(x), f(y)
        print(f"{m:44s} {fx[0]:6d} {fx[1]:6.3f} {fx[2]:6.3f} {fx[3]:6.2f} | {fy[0]:6d} {fy[1]:6.3f} {fy[2]:6.3f} {fy[3]:6.2f}")
a2 = f"{proj}/junction_chr1_vs_chr2_{tag}_excl_single_contig_results.tsv"; b2 = f"{proj}/junction_chr1_vs_chr2_{tag}_excl_single_contig_{SUF}_results.tsv"
def rd2(p): return {(r["set"], r["measure"]): r for r in csv.DictReader(open(p), delimiter="\t")}
A2, B2 = rd2(a2), rd2(b2)
print("\nchr1 vs chr2, in_RGP_given_between (excess = observed minus random mean; diff = excess chr1 minus excess chr2)")
for st in ("main_set", "sens_set"):
    k = (st, "in_RGP_given_between")
    if k in A2 and k in B2:
        for lab, r in (("original", A2[k]), (SUF, B2[k])):
            print(f"  {st:9s} {lab:9s} excess chr1={float(r['excess_chr1']):+.3f} chr2={float(r['excess_chr2']):+.3f} diff={float(r['diff_of_excess']):+.3f} p={float(r['p_two_sided']):.4f}")
