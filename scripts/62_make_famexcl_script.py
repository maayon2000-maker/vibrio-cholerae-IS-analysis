import sys
src, dst = sys.argv[1], sys.argv[2]
s = open(src).read()
old = 'iss = [r for r in iss if r["genome"] not in SKIP]\n'
assert s.count(old) == 1, s.count(old)
new = old + """EXFAM = set(os.environ.get("EXCLUDE_FAMILIES", "").split(",")) - {""}
if EXFAM:
    n0 = len(iss); iss = [r for r in iss if r["family"] not in EXFAM]
    print("families left out:", sorted(EXFAM), "| IS removed from the analysis:", n0 - len(iss))
"""
s = s.replace(old, new)
open(dst, "w").write(s)
print("wrote", dst)
