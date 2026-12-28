src = open("76_oriented_motifs.py").read()
reps = [
("seen = set()\n", "seen = set()\nwins = collections.defaultdict(collections.Counter)\n"),
("""        cnt[fam]["tested"] += 1
""", """        cnt[fam]["tested"] += 1
        if (g, c) not in ivcache:
            ivcache[(g, c)] = np.array([(int(q["start_1based"]) - 1, int(q["end"])) for q in lst if o2b.get(q["contig"], q["contig"]) == c], dtype=np.int64).reshape(-1, 2)
        iv0 = ivcache[(g, c)]
        other = ~((iv0[:, 0] == s) & (iv0[:, 1] == e))
        if (other & (iv0[:, 0] < e + KK) & (iv0[:, 1] > s - KK)).any():
            cnt[fam]["next_to_other_IS"] += 1
            continue
"""),
("""            win = 3 - win[::-1]
""", """            win = 3 - win[::-1]
        wins[fam][win.tobytes()] += 1
"""),
("""print(f"IS tested: {tot_n};""", """print("excluded because another IS lies within 25 bp:", sum(v["next_to_other_IS"] for v in cnt.values()), {f: v["next_to_other_IS"] for f, v in cnt.items() if v["next_to_other_IS"]})
print(f"IS tested: {tot_n};"""),
("""print(f"\\nwrote {proj}/motif_oriented_profile.tsv")""", """print("\\ndistinct oriented 20-bp windows per family, and the commonest windows (left|right)")
for fam in sorted(cnt, key=lambda x: -cnt[x]["distinct_sites"]):
    if cnt[fam]["distinct_sites"] < 30:
        continue
    cm = wins[fam].most_common(3)
    ws = "  ".join("".join("ACGT"[b] for b in w[:10]) + "|" + "".join("ACGT"[b] for b in w[10:]) + f" x{k}" for w, k in cm)
    print(f"{fam:12s} {len(wins[fam]):5d} distinct of {sum(wins[fam].values()):5d}   {ws}")
print(f"\\nwrote {proj}/motif_oriented_noadj_profile.tsv")"""),
("motif_oriented_profile.tsv\", \"w\")", "motif_oriented_noadj_profile.tsv\", \"w\")"),
]
for old, new in reps:
    assert src.count(old) == 1, old[:50]
    src = src.replace(old, new)
open("78_oriented_noadj.py", "w").write(src)
print("wrote 78_oriented_noadj.py")
