src = open("73_target_motifs.py").read()
old_p = """        p = rng.integers(KK, len(e_arr) - KK, size=R)
"""
new_p = """        key_c = (g, c)
        if key_c not in ivcache:
            ivcache[key_c] = np.array([(int(q["start_1based"]) - 1, int(q["end"])) for q in lst if o2b.get(q["contig"], q["contig"]) == c], dtype=np.int64).reshape(-1, 2)
        iv = ivcache[key_c]
        L = len(e_arr)
        p = np.empty(0, dtype=np.int64)
        for _try in range(10):
            side = rng.choice([-1, 1], size=R)
            dist = rng.integers(MINGAP, NW + 1, size=R)
            cand = np.where(side < 0, s - dist, e + dist)
            good = (cand >= KK) & (cand <= L - KK)
            good &= ~((cand[:, None] - K < iv[None, :, 1]) & (cand[:, None] + K > iv[None, :, 0])).any(axis=1)
            p = np.concatenate([p, cand[good]])
            if len(p) >= R:
                break
        if len(p) == 0:
            continue
        p = np.resize(p, R)
"""
old_h = "used = 0\n"
new_h = "used = 0\nimport os\nNW = int(os.environ.get(\"NULLW\", \"2000\"))\nMINGAP = 200\nivcache = {}\n"
assert src.count(old_p) == 1 and src.count(old_h) == 1
src = src.replace(old_p, new_p).replace(old_h, new_h)
assert src.count("motif_target_site_profile.tsv") == 2
src = src.replace("motif_target_site_profile.tsv", "motif_target_site_profile_local.tsv")
src = src.replace('print(f"IS used (main set', 'print(f"local null: random windows {MINGAP}-{NW} bp either side of each IS\\nIS used (main set')
open("75_target_motifs_local.py", "w").write(src)
print("wrote 75_target_motifs_local.py")
