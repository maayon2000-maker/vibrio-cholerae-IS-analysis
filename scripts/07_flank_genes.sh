#!/usr/bin/env bash
# Step 7: for every IS, the nearest host gene on the LEFT and on the RIGHT (signed distance in bp,
# negative = left). Output: flank_table.tsv in the project folder.
# Usage: bash 07_flank_genes.sh [jobs]
PROJ="${PROJ:-/mnt/e/Self Project/vibrio cholerae IS}"
JOBS="${1:-8}"
export PROJ LC_ALL=C
cd "$PROJ" || exit 1
pwd
command -v bedtools >/dev/null || { echo "bedtools not found. Run: conda activate vcis"; exit 1; }

one() {
  acc="$1"; d="$PROJ/bedtools_out/$acc"
  [ -s "$d/is.sorted.bed" ] || { : > "$d/is_flank.tsv"; return 0; }
  bedtools closest -a "$d/is.sorted.bed" -b "$d/genes_host.sorted.bed" -D ref -id -t first > "$d/is_flank_left.tsv" &&
  bedtools closest -a "$d/is.sorted.bed" -b "$d/genes_host.sorted.bed" -D ref -iu -t first > "$d/is_flank_right.tsv" &&
  paste "$d/is_flank_left.tsv" "$d/is_flank_right.tsv" |
    awk -F'\t' -v g="$acc" 'BEGIN{OFS="\t"}{print g,$4,$13,$16,$19,$15,$32,$35,$38,$34}' > "$d/is_flank.tsv" ||
  echo "$acc" >> "$PROJ/flank_failed.txt"
}
export -f one

ls bedtools_out/*/.bt_done | cut -d/ -f2 | xargs -P "$JOBS" -I{} bash -c 'one {}'

{ printf "genome\tis_id\tleft_gene\tleft_product\tleft_dist\tleft_strand\tright_gene\tright_product\tright_dist\tright_strand\n"
  cat bedtools_out/*/is_flank.tsv; } > flank_table.tsv
echo "rows in flank_table.tsv (header included): $(wc -l < flank_table.tsv)"
echo "failed list (empty is good):"; cat flank_failed.txt 2>/dev/null
