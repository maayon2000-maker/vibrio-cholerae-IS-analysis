import sys
proj = sys.argv[1]
t = open(f"{proj}/R_scripts/make_figures_v4.R").read()
reps = [
 ("figures_v4", "figures_v5"),
 ('caption = sprintf("A few genomes have many IS (up to %d on chromosome 1); their bars are too thin to see.",',
  'caption = sprintf("A few genomes have many IS (up to %d on chromosome 1);\\ntheir bars are too thin to see.",'),
]
for old, new in reps:
    if t.count(old) == 0: print("SKIPPED (text not found):", old[:60]); continue
    t = t.replace(old, new)
open(f"{proj}/R_scripts/make_figures_v5.R", "w").write(t); print("wrote R_scripts/make_figures_v5.R")
