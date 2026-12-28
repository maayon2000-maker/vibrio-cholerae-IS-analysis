import sys
src, dst = sys.argv[1], sys.argv[2]
s = open(src).read()
old = "    REP = representatives(sel)\n"
assert s.count(old) == 1, s.count(old)
new = old + """    SUBSET = os.environ.get("SUBSET", "")
    if SUBSET:
        keyof = {}
        for r in sel:
            gi = (r["genome"], r["is_id"])
            if gi in REP:
                k = event_key(r)
                if k[0] != "unique": keyof[gi] = k[1:]
        cnt = collections.Counter(keyof.values())
        if SUBSET == "restricted": REP = {gi for gi, t in keyof.items() if cnt[t] == 1}
        elif SUBSET == "shared": REP = {gi for gi, t in keyof.items() if cnt[t] >= 2}
        else: sys.exit("SUBSET must be restricted or shared")
        print("subset", SUBSET, "events:", len(REP), "of", len(keyof), "events with known neighbours")
"""
s = s.replace(old, new)
open(dst, "w").write(s)
print("wrote", dst)
