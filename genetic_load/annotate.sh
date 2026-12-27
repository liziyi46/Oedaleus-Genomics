#!/usr/bin/env bash
# bash annotate.sh snpEff.jar snpEff.config reference_matched.vcf.gz annotated.vcf.gz
# SnpEff 5.4c with the local Lmig_trim database.
set -euo pipefail
for tool in java bcftools; do
    command -v "$tool" >/dev/null || { echo "Missing $tool" >&2; exit 1; }
done
[[ ! "$3" -ef "$4" ]] || { echo 'Choose a separate output VCF' >&2; exit 1; }
java -jar "$1" ann -noLog -noDownload -noStats -c "$2" Lmig_trim "$3" |
    bcftools view -Oz -o "$4"
bcftools index -f "$4"
