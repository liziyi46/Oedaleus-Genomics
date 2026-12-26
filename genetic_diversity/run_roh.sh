#!/usr/bin/env bash
set -euo pipefail
command -v plink >/dev/null || { echo "Missing plink" >&2; exit 1; }

vcf=data/none.mind50.geno20.nomaf.vcf.gz
plink --vcf "$vcf" --double-id --allow-extra-chr --make-bed --out roh
plink --bfile roh --allow-extra-chr --homozyg \
    --homozyg-snp 15 --homozyg-kb 1000 --homozyg-density 200 --homozyg-gap 1000 \
    --homozyg-window-snp 15 --homozyg-window-het 1 --homozyg-window-missing 2 --out roh
