import sys
src = open("63_chronly_famexcl.py").read()
helper = open("70_tree_groups.py").read()
old1 = 'return (clu[g], r["family"]) + tuple(sorted((lf, rf)))'
new1 = 'return (tree_group(g, r["family"], tuple(sorted((lf, rf)))), r["family"]) + tuple(sorted((lf, rf)))'
old2 = "def representatives(sel):\n    first = {}"
glue = '''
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
'''
new2 = helper + glue + old2
assert src.count(old1) == 1, ("old1", src.count(old1))
assert src.count(old2) == 1, ("old2", src.count(old2))
open("72_chronly_tree.py", "w").write(src.replace(old1, new1).replace(old2, new2))
print("wrote 72_chronly_tree.py")
