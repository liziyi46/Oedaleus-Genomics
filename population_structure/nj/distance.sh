#!/usr/bin/env bash
set -euo pipefail

eurasia=${1:-data/eurasia}
cnmn=${2:-data/cnmn}

command -v plink >/dev/null || { echo "Missing plink" >&2; exit 1; }
for src in "$eurasia" "$cnmn"; do
    for ext in bed bim fam; do
        test -s "$src.$ext" || { echo "Missing $src.$ext" >&2; exit 1; }
    done
done

plink --bfile "$eurasia" --allow-extra-chr \
    --distance square 1-ibs flat-missing \
    --out A173_IBS

plink --bfile "$cnmn" --allow-extra-chr \
    --distance square 1-ibs flat-missing \
    --out CNMN86_IBS
