#!/usr/bin/env python3
"""Step 1 of the in-silico excision test (method 4).
Writes NEW files only, in <proj>/diamond_ex/ : junctions.fna, junction_index.tsv, all_proteins.faa
Usage: python3 09_make_junctions.py <proj>"""
import csv, glob, os, re, sys
proj = sys.argv[1]
out = f"{proj}/diamond_ex"; os.makedirs(out, exist_ok=True)
FLANK, MIN_FLANK = 1000, 150
IS_OWN = re.compile(r"transpos|insertion sequence|\bIS\d", re.I)

def read_fasta(path):
    d, name, buf = {}, None, []
    for line in open(path):
        if line.startswith(">"):
            if name: d[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
        else: buf.append(line.strip())
    if name: d[name] = "".join(buf)
    return d

rows = list(csv.DictReader(open(f"{proj}/is_table_flags.tsv"), delimiter="\t"))
by_genome = {}
for r in rows: by_genome.setdefault(r["genome"], []).append(r)

nj = nskip = 0
with open(f"{out}/junctions.fna", "w") as fj, open(f"{out}/junction_index.tsv", "w") as fi:
    fi.write("genome\tis_id\tflank_nt\tstatus\n")
    for acc, lst in sorted(by_genome.items()):
        fa = glob.glob(f"{proj}/genomes/{acc}*.fna")
        if not fa: sys.exit(f"no FASTA for {acc} in {proj}/genomes")
        seqs = read_fasta(fa[0])
        for r in lst:
            c, s, e = r["contig"], int(r["start_1based"]), int(r["end"])
            if c not in seqs:
                sys.exit(f"contig {c} of {acc} not in FASTA {fa[0]} (names must match the FASTA)")
            L = len(seqs[c])
            f = min(FLANK, s - 1, L - e)
            if f < MIN_FLANK:
                fi.write(f"{acc}\t{r['is_id']}\t{f}\tskipped_near_contig_end\n"); nskip += 1; continue
            left = seqs[c][s - 1 - f: s - 1]
            right = seqs[c][e: e + f]
            fj.write(f">{acc}|{r['is_id']}|f={f}\n{left}{right}\n")
            fi.write(f"{acc}\t{r['is_id']}\t{f}\tok\n"); nj += 1
print("junction sequences written:", nj, "| skipped (IS too close to contig end):", nskip)

kept = dropped = 0
with open(f"{out}/all_proteins.faa", "w") as fp:
    for faa in sorted(glob.glob(f"{proj}/bakta_out/*/*.faa")):
        if faa.endswith(".hypotheticals.faa"): continue
        acc = os.path.basename(os.path.dirname(faa))
        name, hdr, buf = None, "", []
        def flush():
            global kept, dropped
            if name is None: return
            if IS_OWN.search(hdr): dropped += 1
            else: fp.write(f">{acc}|{name}\n{''.join(buf)}\n"); kept += 1
        for line in open(faa):
            if line.startswith(">"):
                flush(); hdr = line[1:].strip(); name = hdr.split()[0]; buf = []
            elif line.strip() == "": continue
            else: buf.append(line.strip())
        flush()
print("proteins kept:", kept, "| IS-type proteins left out:", dropped)
