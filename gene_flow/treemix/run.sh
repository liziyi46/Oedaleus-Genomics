#!/usr/bin/env bash
set -euo pipefail

panel=${1:?Usage: run.sh eurasia|cnmn PLINK_PREFIX metadata.csv}
prefix=${2:?Missing PLINK prefix}
metadata=${3:?Missing sample metadata}
scripts=$(dirname "$0")
case "$panel" in
    eurasia) base=200000; options=(-noss) ;;
    cnmn)    base=300000; options=() ;;
    *) echo "Choose eurasia or cnmn" >&2; exit 1 ;;
esac
for tool in plink treemix python3 Rscript; do
    command -v "$tool" >/dev/null || { echo "Missing $tool" >&2; exit 1; }
done
[[ -d "$panel" && ! -e "$panel/input.vcf" ]] || { echo "Use a fresh $panel directory" >&2; exit 1; }

plink --bfile "$prefix" --allow-extra-chr --recode vcf-iid --out "$panel/input"
python3 "$scripts/counts.py" "$panel" "$prefix.fam" "$metadata"

for m in {0..7}; do
    for rep in {1..10}; do
        treemix -i "$panel/counts.gz" -o "$panel/m${m}_rep${rep}" \
            -m "$m" -k 50 "${options[@]}" -seed "$((base + m*1000 + rep))"
    done
done
Rscript "$scripts/summary.R" "$panel"
