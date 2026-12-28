import sys, csv, statistics
proj = sys.argv[1]
print(f"{'analysis':44s} {'events':>7s} {'RGP obs':>8s} {'RGP rand':>9s} {'RGP ratio':>10s} {'pers-pers ratio':>16s}")
rows = []
for arg in sys.argv[2:]:
    label, fn = arg.split("=", 1)
    d = {}
    for r in csv.DictReader(open(f"{proj}/{fn}"), delimiter="\t"):
        if r["set"] == "main_set" and r["stratum"] == "chromosomes":
            d[r["measure"]] = r
    a = d["in_RGP_given_between"]; b = d["between_genes_both_persistent"]
    ro = float(a["observed_proportion"]) / float(a["expected_mean"]); rp = float(b["observed_proportion"]) / float(b["expected_mean"])
    rows.append((label, ro))
    print(f"{label:44s} {a['n_between_genes_observed']:>7s} {float(a['observed_proportion'])*100:7.1f}% {float(a['expected_mean'])*100:8.1f}% {ro:10.2f} {rp:16.2f}")
by = {}
for label, ro in rows:
    key = label.rsplit(" ", 1)[0] if label.split(" ")[-1].isdigit() else None
    if key: by.setdefault(key, []).append(ro)
for key, v in by.items():
    if len(v) > 1:
        print(f"\n{key}: {len(v)} replicates, RGP ratio mean {statistics.mean(v):.2f}, min {min(v):.2f}, max {max(v):.2f}")
