#!/usr/bin/env python3
"""Junction null CONDITIONAL on the junction lying between two genes. Writes NEW file <proj>/junction_between_genes_nospan_results.tsv
Usage: python3 16_lineage_events.py <proj> <cluster_column e.g. cluster_ANI99.9> [n_permutations=1000]
LINEAGE-AWARE: IS of the same family, in the same ANI group, with the same pair of neighbouring gene families
(order ignored) count as ONE insertion event. All IS are still cut out; only representatives are counted."""
import csv, collections, random, sys, bisect, os
proj = sys.argv[1]; CLUCOL = sys.argv[2]; NPERM = int(sys.argv[3]) if len(sys.argv) > 3 else 1000
P = os.environ.get("NEWP", f"{proj}/ppanggolin_out_noIS_run2"); P_OLD = f"{proj}/ppanggolin_out_unique"; random.seed(12345)
SUF = os.environ.get("SUFFIX", "noIS")
assert SUF, "SUFFIX must not be empty (it protects the original result files)"
print("PPanGGOLiN folder used for partition labels and RGPs:", P)
tsv = lambda p: csv.DictReader(open(p), delimiter="\t")
fam_part = {}
for part in ("persistent", "shell", "cloud"):
    for line in open(f"{P}/partitions/{part}.txt"):
        if line.strip(): fam_part[line.strip()] = part
gene_fam = {}
for line in open(f"{P}/gene_families.tsv"):
    f = line.rstrip("\n").split("\t"); gene_fam[f[1]] = f[0]
gene_fam_old = {}   # ORIGINAL families, used only to define insertion events so that events are identical to the original analysis
for line in open(f"{P_OLD}/gene_families.tsv"):
    f = line.rstrip("\n").split("\t"); gene_fam_old[f[1]] = f[0]
def part_of(t): return fam_part.get(gene_fam.get(t), "other")
rgp_by = collections.defaultdict(list)
for r in tsv(f"{P}/regions_of_genomic_plasticity.tsv"):
    rgp_by[(r["genome"], r["contig"])].append((int(r["start"]) - 1, int(r["stop"])))
EXCL = {(r["genome"], r["is_id"]) for r in tsv(f"{proj}/is_interrupt.tsv") if r["status"] == "spanning_protein_hit"}
iss = [r for r in tsv(f"{proj}/is_pangenome.tsv") if r["duplicate_genome"] == "no" and (r["genome"], r["is_id"]) not in EXCL]
print("IS removed because a protein spans their junction:", len(EXCL))
clu = {r["genome"]: r[CLUCOL] for r in csv.DictReader(open(f"{proj}/vibrio_ANI_clusters.csv"))}
flank = {(r["genome"], r["is_id"]): (r["left_gene"], r["right_gene"]) for r in tsv(f"{proj}/flank_table.tsv")}
def event_key(r):
    g, i = r["genome"], r["is_id"]; lg, rg = flank.get((g, i), ("", ""))
    lf, rf = gene_fam_old.get(lg), gene_fam_old.get(rg)
    if g not in clu or lf is None or rf is None: return ("unique", g, i)
    return (tree_group(g, r["family"], tuple(sorted((lf, rf)))), r["family"]) + tuple(sorted((lf, rf)))
import os as _os

def _parse_newick(s):
    s = s.strip()
    if s.endswith(";"):
        s = s[:-1]
    children, name, blen = {}, {}, {}
    cnt = 0
    stack = []
    i = 0
    n = len(s)
    while i < n:
        c = s[i]
        if c == "(":
            node = cnt
            cnt += 1
            children[node] = []
            if stack:
                children[stack[-1]].append(node)
            stack.append(node)
            i += 1
        elif c == ",":
            i += 1
        elif c == ")":
            node = stack.pop()
            i += 1
            j = i
            while j < n and s[j] not in ",():":
                j += 1
            i = j
            if i < n and s[i] == ":":
                j = i + 1
                while j < n and s[j] not in ",()":
                    j += 1
                blen[node] = float(s[i + 1:j])
                i = j
        else:
            j = i
            while j < n and s[j] not in ",():":
                j += 1
            nm = s[i:j]
            i = j
            node = cnt
            cnt += 1
            children[node] = []
            name[node] = nm
            children[stack[-1]].append(node)
            if i < n and s[i] == ":":
                j = i + 1
                while j < n and s[j] not in ",()":
                    j += 1
                blen[node] = float(s[i + 1:j])
                i = j
    return children, name, blen


def _rooted_tree(path, root_mode):
    children, name, blen = _parse_newick(open(path).read())
    adj = {k: [] for k in children}
    for p, kids in children.items():
        for k in kids:
            L = blen.get(k, 0.0)
            adj[p].append([k, L])
            adj[k].append([p, L])
    tips = {nm: k for k, nm in name.items()}

    def far(src):
        dist = {src: 0.0}
        prev = {src: None}
        st = [src]
        while st:
            x = st.pop()
            for y, L in adj[x]:
                if y not in dist:
                    dist[y] = dist[x] + L
                    prev[y] = x
                    st.append(y)
        best = max(tips.values(), key=lambda t: dist[t])
        return best, dist, prev

    if root_mode == "midpoint":
        a = next(iter(tips.values()))
        u, _, _ = far(a)
        v, dist, prev = far(u)
        D = dist[v]
        path = [v]
        while prev[path[-1]] is not None:
            path.append(prev[path[-1]])
        path.reverse()
        half = D / 2.0
        x, y, off = path[0], path[1], 0.0
        for k in range(len(path) - 1):
            x, y = path[k], path[k + 1]
            L = dist[y] - dist[x]
            if dist[x] + L >= half:
                off = half - dist[x]
                break
    else:
        t = tips[root_mode]
        x, y = t, adj[t][0][0]
        L = adj[t][0][1]
        off = L / 2.0
    L = None
    for e in adj[x]:
        if e[0] == y:
            L = e[1]
    r = max(adj) + 1
    adj[x] = [e for e in adj[x] if e[0] != y]
    adj[y] = [e for e in adj[y] if e[0] != x]
    adj[r] = [[x, off], [y, L - off]]
    adj[x].append([r, off])
    adj[y].append([r, L - off])
    parent = {r: None}
    kids = {k: [] for k in adj}
    order = []
    st = [r]
    while st:
        z = st.pop()
        order.append(z)
        for w, _L in adj[z]:
            if w != parent[z]:
                parent[w] = z
                kids[z].append(w)
                st.append(w)
    return r, parent, kids, order, tips


def site_groups(path, presence, known, root_mode="midpoint"):
    root, parent, kids, order, tips = _rooted_tree(path, root_mode)
    post = order[::-1]
    out = {}
    total = 0
    lost = 0
    rootgain = 0
    for site, carry in presence.items():
        mask = {}
        for t_name, t in tips.items():
            if t_name in carry:
                mask[t] = 2
            elif t_name in known:
                mask[t] = 1
            else:
                mask[t] = 3
        for z in post:
            if kids[z]:
                inter = 3
                union = 0
                for k in kids[z]:
                    inter &= mask[k]
                    union |= mask[k]
                mask[z] = inter if inter else union
        state = {}
        for z in order:
            m = mask[z]
            if parent[z] is None:
                state[z] = 1 if (m & 1) else 2
            else:
                ps = state[parent[z]]
                state[z] = ps if (m & ps) else (1 if (m & 1) else 2)
        gains = 0
        if state[root] == 2:
            gains += 1
            rootgain += 1
        for z in order:
            if parent[z] is not None and state[z] == 2 and state[parent[z]] == 1:
                gains += 1
            if parent[z] is not None and state[z] == 1 and state[parent[z]] == 2:
                lost += 1
        total += gains
        for t_name in carry:
            if t_name not in tips:
                continue
            z = tips[t_name]
            while parent[z] is not None and state[parent[z]] == 2:
                z = parent[z]
            out[(site, t_name)] = ("T", z)
    return out, total, lost, rootgain

import collections as _cl
_TREEFILE = _os.environ.get("TREEFILE", "")
_ROOTMODE = _os.environ.get("ROOTMODE", "midpoint")
_TG = {}
def tree_group(g, fam, site):
    if not _TG:
        pres = _cl.defaultdict(set)
        for q in iss:
            qg, qi = q["genome"], q["is_id"]
            lg2, rg2 = flank.get((qg, qi), ("", ""))
            f1, f2 = gene_fam_old.get(lg2), gene_fam_old.get(rg2)
            if qg not in clu or f1 is None or f2 is None:
                continue
            pres[(q["family"],) + tuple(sorted((f1, f2)))].add(qg)
        known = set(clu) - set(SKIP)
        grp, tot, lost, rg = site_groups(_TREEFILE, pres, known, _ROOTMODE)
        _TG["map"] = grp
        print("tree events:", len(pres), "sites;", tot, "minimum independent gains;", lost, "losses; root:", _ROOTMODE)
    return _TG["map"].get(((fam,) + site, g), ("clu", clu[g]))
def representatives(sel):
    first = {}
    for r in sorted(sel, key=lambda r: (r["genome"], r["is_id"])): first.setdefault(event_key(r), (r["genome"], r["is_id"]))
    return set(first.values())
genomes = sorted({r["genome"] for r in iss})
def fixwrap(iv, L):   # region crossing the contig origin: start-1 > stop -> two pieces
    out = []
    for a, b in iv:
        if a > b: out += [(a, L), (0, b)]
        else: out.append((a, b))
    return out
REMF = os.environ.get("REMOVED", f"{proj}/noIS_removed_genes.tsv")
REMOVED = collections.defaultdict(set)
for i, ln in enumerate(open(REMF)):
    if i == 0 or not ln.strip(): continue
    p = ln.rstrip("\n").split("\t"); REMOVED[p[0]].add(p[4])
NREM = sum(len(v) for v in REMOVED.values()); print("removed-gene ids loaded:", NREM, "from", REMF)
RAW = {}; NG = [0, 0]; NDROP = [0]
for g in genomes:
    o2b, length = {}, {}
    for line in open(f"{proj}/bedtools_out/{g}/contig_map.tsv"):
        b, o, l = line.rstrip("\n").split("\t")[:3]; o2b[o] = b; length[o] = int(l)
    b2o = {v: k for k, v in o2b.items()}; genes = collections.defaultdict(list)
    for line in open(f"{proj}/bedtools_out/{g}/genes_host.bed"):
        f = line.rstrip("\n").split("\t")
        if f[3] in REMOVED.get(g, ()): NDROP[0] += 1; continue   # gene was not in the PPanGGOLiN input: treat as absent
        c = b2o.get(f[0], f[0]); NG[0] += 1
        if c not in length: continue
        NG[1] += 1; genes[c].append((int(f[1]), int(f[2]), part_of(f[3])))
    for c in length: RAW[(g, c)] = (length[c], genes.get(c, []), fixwrap(rgp_by.get((g, o2b[c]), []), length[c]))
print(f"host genes read: {NG[0]} | matched to a known contig: {NG[1]} | removed genes dropped: {NDROP[0]} of {NREM} ids")
if NREM and NDROP[0] == 0: print("NOTE: none of the removed genes are in genes_host.bed (expected: script 04 already leaves IS-named genes out of that table), so nothing was dropped here")
elif NREM and NDROP[0] < NREM: print("NOTE: only", NDROP[0], "of", NREM, "removed ids are in genes_host.bed; the rest were already left out by script 04")
if NG[0] == 0 or NG[1] < 0.99 * NG[0]: sys.exit("gene contig names do not match contig_map.tsv - stop and check")

def merge(iv):
    out = []
    for a, b in sorted(iv):
        if out and a <= out[-1][1]: out[-1][1] = max(out[-1][1], b)
        else: out.append([a, b])
    return out
class Cut:
    def __init__(self, key, is_iv):
        L, genes, rgps = RAW[key]; self.m = merge(is_iv)
        self.starts = [a for a, b in self.m]; self.cum = [0]
        for a, b in self.m: self.cum.append(self.cum[-1] + b - a)
        self.L = L - self.cum[-1]
        gl = []
        for gs, ge, p in genes:
            a, b = self.f(gs), self.f(ge)
            if b > a: gl.append((a, b, p))
        gl.sort(); self.genes = gl; self.gs = [x[0] for x in gl]
        self.maxlen = max([x[1] - x[0] for x in gl], default=0)
        self.rgp = sorted((self.f(a), self.f(b)) for a, b in rgps); self.rs = [x[0] for x in self.rgp]
    def f(self, x):
        i = bisect.bisect_left(self.starts, x)
        removed = self.cum[i]
        if i > 0 and self.m[i - 1][1] > x: removed -= self.m[i - 1][1] - x
        return x - removed
    def classify(self, j):
        span = None; left = right = None; lend = -1; rstart = 1 << 60
        i = bisect.bisect_left(self.gs, j + 1) - 1
        while i >= 0 and self.gs[i] >= j - self.maxlen:
            a, b, p = self.genes[i]
            if a < j < b: span = p
            if b <= j and b > lend: lend, left = b, p
            i -= 1
        k = bisect.bisect_left(self.gs, j)
        while k < len(self.gs) and self.gs[k] < rstart:
            a, b, p = self.genes[k]
            if a >= j: rstart, right = a, p; break
            k += 1
        if span: cat = "inside_gene_" + span
        else:
            t = (left, right)
            if None in t or "other" in t: cat = "between_genes_other_or_contig_edge"
            elif t == ("persistent", "persistent"): cat = "between_genes_both_persistent"
            elif "persistent" in t: cat = "between_genes_persistent_plus_accessory"
            else: cat = "between_genes_both_accessory"
        r = bisect.bisect_right(self.rs, j) - 1
        return cat, (r >= 0 and self.rgp[r][0] <= j <= self.rgp[r][1])
CATS = ["inside_gene_persistent", "inside_gene_shell", "inside_gene_cloud", "inside_gene_other",
        "between_genes_both_persistent", "between_genes_persistent_plus_accessory",
        "between_genes_both_accessory", "between_genes_other_or_contig_edge", "in_RGP"]
def tally(items):
    t = dict.fromkeys(CATS, 0)
    for cat, ins in items: t[cat] += 1; t["in_RGP"] += ins
    return t
BET = ["between_genes_both_persistent", "between_genes_persistent_plus_accessory",
       "between_genes_both_accessory", "between_genes_other_or_contig_edge"]
def props(items):
    b = [(c, r) for c, r in items if c.startswith("between_genes")]
    n = len(b)
    if n == 0: return None
    d = {c: sum(1 for x, _ in b if x == c) / n for c in BET}
    d["in_RGP_given_between"] = sum(1 for _, r in b if r) / n
    d["share_of_all_junctions_between_genes"] = n / len(items)
    return d, n
MEAS = BET + ["in_RGP_given_between", "share_of_all_junctions_between_genes"]

MODE = sys.argv[4] if len(sys.argv) > 4 else "lineage"   # lineage | nospan | all
TAG = CLUCOL if MODE == "lineage" else MODE
if MODE != "lineage":
    def representatives(sel): return {(r["genome"], r["is_id"]) for r in sel}   # every IS is its own event
if MODE == "all":
    iss = [r for r in tsv(f"{proj}/is_pangenome.tsv") if r["duplicate_genome"] == "no"]   # also keep interrupting IS
import os
SKIP = set(os.environ.get("SKIP_GENOMES", "GCF_000969235.1,GCF_000969265.1,GCF_003574155.1,GCF_055389885.1").split(","))
iss = [r for r in iss if r["genome"] not in SKIP]
EXFAM = set(os.environ.get("EXCLUDE_FAMILIES", "").split(",")) - {""}
if EXFAM:
    n0 = len(iss); iss = [r for r in iss if r["family"] not in EXFAM]
    print("families left out:", sorted(EXFAM), "| IS removed from the analysis:", n0 - len(iss))
print("genomes left out (single-contig assemblies):", len(SKIP))
TAG = TAG + "_excl_single_contig_" + SUF
OUTF = f"{proj}/junction_chronly_{TAG}_results.tsv"
OUT2 = f"{proj}/junction_chr1_vs_chr2_{TAG}_results.tsv"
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
