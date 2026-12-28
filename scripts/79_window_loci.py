import sys, os, csv, collections
import numpy as np
proj, fam_q, win_q = sys.argv[1], sys.argv[2], sys.argv[3]
K = 10
DUP = "GCF_900205735.1"
lut = np.full(256, 4, dtype=np.uint8)
for i, ch in enumerate("ACGT"):
    lut[ord(ch)] = i
clu = {r["genome"]: r["cluster_ANI99.9"] for r in csv.DictReader(open(f"{proj}/vibrio_ANI_clusters.csv"))}
flank = {(r["genome"], r["is_id"]): (r["left_product"], r["right_product"]) for r in csv.DictReader(open(f"{proj}/flank_table.tsv"), delimiter="\t")}
rows = [r for r in csv.DictReader(open(f"{proj}/is_pangenome.tsv"), delimiter="\t") if r["genome"] != DUP and r["main_set"] == "yes" and r["family"] == fam_q]
bygen = collections.defaultdict(list)
for r in rows:
    bygen[r["genome"]].append(r)
hits = []
nori = 0
for g, lst in sorted(bygen.items()):
    o2b = {}
    for line in open(f"{proj}/bedtools_out/{g}/contig_map.tsv"):
        f = line.rstrip("\n").split("\t")
        o2b[f[1]] = f[0]
    strands = collections.defaultdict(set)
    for line in open(f"{proj}/bedtools_out/{g}/is_x_isowngenes.tsv"):
        f = line.rstrip("\n").split("\t")
        if len(f) > 15 and "ransposase" in f[15] and f[14] in ("+", "-"):
            strands[f[3]].add(f[14])
    seqs = {}
    name = None
    for ln in open(f"{proj}/bakta_out/{g}/{g}.fna"):
        if ln.startswith(">"):
            name = ln[1:].split()[0]
            seqs[name] = []
        else:
            seqs[name].append(ln.strip())
    enc = {k: lut[np.frombuffer("".join(v).upper().encode(), dtype=np.uint8)] for k, v in seqs.items()}
    for r in lst:
        c = o2b.get(r["contig"], r["contig"])
        if c not in enc:
            continue
        a = enc[c]
        s, e = int(r["start_1based"]) - 1, int(r["end"])
        if s < K or e + K > len(a):
            continue
        win = np.concatenate([a[s - K:s], a[e:e + K]])
        st = strands.get(r["is_id"], set())
        if win.max() > 3 or len(st) != 1:
            continue
        nori += 1
        if next(iter(st)) == "-":
            win = 3 - win[::-1]
        txt = "".join("ACGT"[b] for b in win[:K]) + "|" + "".join("ACGT"[b] for b in win[K:])
        if txt == win_q:
            hits.append((g, clu.get(g, "NA"), r.get("contig_rank", "chr1"), r["start_1based"], r["end"], next(iter(st)), flank.get((g, r["is_id"]), ("NA", "NA"))))
print(f"{fam_q}: oriented IS examined {nori}; carrying window {win_q}: {len(hits)}")
for h in hits:
    print(f"{h[0]}\tANI99.9 group {h[1]}\t{h[2]}\t{h[3]}-{h[4]}\t{h[5]}\t{h[6][0][:40]} | {h[6][1][:40]}")
print(f"distinct genomes: {len(set(h[0] for h in hits))}; distinct ANI 99.9 groups: {len(set(h[1] for h in hits))}; chromosomes: {dict(collections.Counter(h[2] for h in hits))}")
print("commonest flanking gene-product pairs:")
for k, v in collections.Counter(h[6] for h in hits).most_common(4):
    print(f"  x{v}  {k[0][:60]} | {k[1][:60]}")
