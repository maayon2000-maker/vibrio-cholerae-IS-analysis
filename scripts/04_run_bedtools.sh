#!/usr/bin/env bash
# Steps 4 to 5: bedtools intersect, closest and merge for each genome.
# Usage: bash 04_run_bedtools.sh [jobs] [one_accession]
#   jobs = genomes processed at the same time (default 8; bedtools uses 1 thread each)
#   one_accession = optional, to test a single genome
PROJ="${PROJ:-/mnt/e/Self Project/vibrio cholerae IS}"
SCRIPTS="$PROJ/bedtools_scripts"
JOBS="${1:-8}"
export PROJ SCRIPTS LC_ALL=C
cd "$PROJ" || exit 1
pwd
command -v bedtools >/dev/null || { echo "bedtools not found. Run: conda activate vcis"; exit 1; }
mkdir -p bedtools_out

run_one() {
  acc="$1"; d="$PROJ/bedtools_out/$acc"
  [ -f "$d/.bt_done" ] && [ -z "$FORCE" ] && return 0
  python3 -I "$SCRIPTS/04_prep_beds.py" "$acc" "$PROJ" || { echo "$acc" >> "$PROJ/bedtools_failed.txt"; return 1; }
  for f in is genes_all genes_host genes_isown; do
    sort -k1,1 -k2,2n "$d/$f.bed" > "$d/$f.sorted.bed"
  done
  if [ ! -s "$d/is.sorted.bed" ]; then
    : > "$d/is_x_hostgenes.tsv"; : > "$d/is_x_isowngenes.tsv"
    : > "$d/is_closest_hostgene.tsv"; : > "$d/is_merged.tsv"
  else
    bedtools intersect -a "$d/is.sorted.bed" -b "$d/genes_host.sorted.bed" -wo > "$d/is_x_hostgenes.tsv" &&
    bedtools intersect -a "$d/is.sorted.bed" -b "$d/genes_isown.sorted.bed" -wo > "$d/is_x_isowngenes.tsv" &&
    bedtools closest -a "$d/is.sorted.bed" -b "$d/genes_host.sorted.bed" -d -t first > "$d/is_closest_hostgene.tsv" &&
    bedtools merge -i "$d/is.sorted.bed" -c 4,7 -o count,distinct > "$d/is_merged.tsv" ||
    { echo "$acc" >> "$PROJ/bedtools_failed.txt"; return 1; }
  fi
  touch "$d/.bt_done"
  echo "done $acc"
}
export -f run_one

if [ -n "$2" ]; then echo "$2"; else ls bakta_out/*/.done | cut -d/ -f2; fi |
  xargs -P "$JOBS" -I{} bash -c 'run_one {}'

echo "genomes finished: $(ls bedtools_out/*/.bt_done 2>/dev/null | wc -l)"
echo "failed list (empty is good):"; cat bedtools_failed.txt 2>/dev/null
