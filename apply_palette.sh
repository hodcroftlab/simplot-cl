#!/usr/bin/env bash
# Recolour data/colors.tsv with the Nextstrain palette from data/color_schemes.tsv
# whose line number matches the number of genotypes. Order follows colors.tsv.

# to run the file, use:
# chmod +x apply_palette.sh   # make it executable (only needed once)
# ./apply_palette.sh          # run it

set -euo pipefail

data_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/data"
colors="$data_dir/colors.tsv"
schemes="$data_dir/color_schemes.tsv"

n=$(grep -c $'\t' "$colors" || true)                  # genotypes = lines with a tab
if [ "$n" -eq 0 ]; then echo "No genotypes found in $colors" >&2; exit 1; fi

palette=$(sed -n "${n}p" "$schemes" | tr '\t' '\n')
if [ "$(printf '%s\n' "$palette" | grep -c .)" -ne "$n" ]; then
    echo "No $n-colour palette in $schemes" >&2; exit 1
fi

tmp=$(mktemp)
printf '%s\n' "$palette" |
    awk -F'\t' -v OFS='\t' 'NR==FNR{c[++k]=$1; next} NF>=2{$2=c[++i]} {print}' - "$colors" > "$tmp"
mv "$tmp" "$colors"
echo "Applied $n-colour palette to $colors"