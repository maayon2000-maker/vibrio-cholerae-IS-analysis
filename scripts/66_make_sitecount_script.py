src = open("63_chronly_famexcl.py").read()
old = 'return (clu[g], r["family"]) + tuple(sorted((lf, rf)))'
new = 'return ("site", r["family"]) + tuple(sorted((lf, rf)))'
assert src.count(old) == 1, src.count(old)
open("67_chronly_site.py", "w").write(src.replace(old, new))
print("wrote 67_chronly_site.py")
