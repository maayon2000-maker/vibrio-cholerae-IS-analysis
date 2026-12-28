src = open("78_oriented_noadj.py").read()
old = "        key = (fam, left.tobytes(), right.tobytes())\n"
new = """        w0 = np.concatenate([left[-K:], right[:K]])
        if next(iter(st)) == "-":
            w0 = 3 - w0[::-1]
        key = (fam, w0.tobytes())
"""
assert src.count(old) == 1
src = src.replace(old, new)
assert src.count("motif_oriented_noadj_profile.tsv") == 2
src = src.replace("motif_oriented_noadj_profile.tsv", "motif_oriented_uniquewin_profile.tsv")
open("81_oriented_uniquewin.py", "w").write(src)
print("wrote 81_oriented_uniquewin.py")
