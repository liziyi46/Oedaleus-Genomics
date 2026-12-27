#!/usr/bin/env bash
# bash rda_pca.sh cnmn cohort.vcf.gz prepared
# For the Eurasian cohort, replace cnmn with eurasia.
set -euo pipefail
group=$1
vcf=$2
out=$3
command -v plink >/dev/null || { echo 'PLINK 1.9 required' >&2; exit 1; }
test -d "$out"
opts=(--allow-extra-chr)
filter=(--maf 0.05)
extract=()
case "$group" in
    cnmn) ;;  # Biallelic SNP panel before individual missingness filtering.
    eurasia)
        # Common-region VCF after individual and site missingness filtering.
        command -v bcftools >/dev/null || { echo 'bcftools required' >&2; exit 1; }
        for k in {1..12}; do printf 'LG%s\t%s\n' "$k" "$k"; done > "$out/lg.tsv"
        bcftools annotate --rename-chrs "$out/lg.tsv" -Oz -o "$out/numeric.vcf.gz" "$vcf"
        vcf="$out/numeric.vcf.gz"
        opts+=(--chr-set 12)
        filter+=(--geno 0.20)
        ;;
    *) echo 'Expected cnmn or eurasia' >&2; exit 1 ;;
esac
plink --vcf "$vcf" --double-id --vcf-half-call missing --set-missing-var-ids '@:#:$1:$2' \
    "${opts[@]}" "${filter[@]}" --make-bed --out "$out/genotypes"
if [[ $group == eurasia ]]; then
    plink --bfile "$out/genotypes" "${opts[@]}" --indep-pairwise 50 5 0.2 --out "$out/ld"
    extract=(--extract "$out/ld.prune.in")
fi
plink --bfile "$out/genotypes" "${opts[@]}" "${extract[@]}" --pca 3 header --out "$out/pca"
