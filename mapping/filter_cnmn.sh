#!/usr/bin/env bash
set -euo pipefail
for tool in plink bcftools; do
    command -v "$tool" >/dev/null || { echo "Missing $tool" >&2; exit 1; }
done

# The original prefix records the 87 input samples. One failed the sample filter.
input=data/CNMN87.nomask.01_pre_geno50
base=CNMN87.nomask.02_mind50_geno20_nomaf
maf=CNMN87.nomask.03_mind50_geno20_maf01
ld=CNMN87.nomask.04_mind50_geno20_maf01_ldpruned
plink --bfile "$input" --allow-extra-chr --mind 0.50 --make-bed --out mind50
plink --bfile mind50 --allow-extra-chr --geno 0.20 --make-bed --out "$base"
plink --bfile "$base" --allow-extra-chr --recode vcf-iid bgz --out "$base"
bcftools index -f -c "$base.vcf.gz"
plink --bfile "$base" --allow-extra-chr --maf 0.01 --make-bed --out "$maf"
plink --bfile "$maf" --allow-extra-chr --indep-pairwise 50 5 0.2 --out "$maf"
plink --bfile "$maf" --allow-extra-chr --extract "$maf.prune.in" --make-bed --out "$ld"
