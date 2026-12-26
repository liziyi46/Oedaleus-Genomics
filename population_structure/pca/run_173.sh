#!/usr/bin/env bash
set -euo pipefail
for tool in bcftools plink; do
    command -v "$tool" >/dev/null || { echo "Missing $tool" >&2; exit 1; }
done
vcf=${1:-data/none.mind50.geno20.nomaf.vcf.gz}
bcftools view -q 0.01:minor -Oz -o maf01.vcf.gz "$vcf"
plink --vcf maf01.vcf.gz --double-id --allow-extra-chr \
    --set-missing-var-ids '@:#:$1:$2' --make-bed --out maf01
plink --bfile maf01 --allow-extra-chr --indep-pairwise 50 5 0.2 --out ld
plink --bfile maf01 --allow-extra-chr --extract ld.prune.in --make-bed --out pruned
plink --bfile pruned --allow-extra-chr --pca 20 --out pca173
