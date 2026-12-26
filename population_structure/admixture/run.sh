#!/usr/bin/env bash
set -euo pipefail

panel=${1:-}
src=${2:?Usage: bash run.sh eurasia|cnmn PLINK_PREFIX}
case "$panel" in
    eurasia) kmax=5; folds=10; n=173; snps=3477 ;;
    cnmn)    kmax=8; folds=5;  n=86;  snps=48838 ;;
    *) echo "Choose eurasia or cnmn" >&2; exit 1 ;;
esac

for cmd in admixture awk python3; do
    command -v "$cmd" >/dev/null || { echo "Missing $cmd" >&2; exit 1; }
done
for ext in bed bim fam; do
    test -s "$src.$ext" || { echo "Missing $src.$ext" >&2; exit 1; }
done
if compgen -G 'admix.*' >/dev/null || compgen -G 'K*.rep*' >/dev/null; then
    echo "Use a fresh working directory for each panel" >&2
    exit 1
fi

cp "$src.bed" admix.bed
cp "$src.fam" admix.fam
if [[ "$panel" == eurasia ]]; then
    awk 'BEGIN {OFS="\t"; print "code","original" > "chromosomes.tsv"}
        !($1 in code) {code[$1] = ++n; print n, $1 > "chromosomes.tsv"}
        {print code[$1], $2, $3, $4, $5, $6}
    ' "$src.bim" > admix.bim
else
    cp "$src.bim" admix.bim
fi

for ((k=1; k<=kmax; k++)); do
    for rep in {1..100}; do
        if [[ "$panel" == eurasia ]]; then
            seed=$((2026071900 + k * 1000 + rep))
        else
            seed=$((k * 100000 + rep))
        fi
        tag="K${k}.rep${rep}"
        admixture --cv="$folds" -s "$seed" admix.bed "$k" > "$tag.log" 2>&1 || {
            echo "ADMIXTURE failed. See $tag.log" >&2
            exit 1
        }
        for ext in Q P; do
            file="admix.$k.$ext"
            rows=$n
            if [[ "$ext" == P ]]; then rows=$snps; fi
            awk -v n="$rows" -v k="$k" 'NF != k {bad=1} END {exit (bad || NR!=n)}' "$file" ||
                { echo "Check $file for $tag" >&2; exit 1; }
            mv "$file" "$tag.$ext"
        done
    done
done
python3 "$(dirname "$0")/summarize.py" "$panel"
