#!/bin/bash
g="$1"
src="/mnt/e/Self Project/vibrio cholerae IS/bakta_out/$g/$g.gbff"
w="/home/ayon/islandpath_run/$g"
mkdir -p "$w"
cd "$w" || exit 1
if [ -f done.flag ]; then exit 0; fi
awk '/^LOCUS/{n++} {print > ("rec" n ".gbff")}' "$src"
for f in rec*.gbff; do
  b="${f%.gbff}"
  islandpath "$f" "${b}_GIs.gff" > "${b}.log" 2>&1
done
touch done.flag
