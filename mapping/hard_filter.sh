#!/usr/bin/env bash
set -euo pipefail
for tool in gatk bcftools; do
    command -v "$tool" >/dev/null || { echo "Missing $tool" >&2; exit 1; }
done
vcf=data/datasetI.206.biallelic.snp.vcf.gz
bed=${1:?Supply the verified moderate DP3 common BED}
[[ -s $bed ]] || { echo "Missing $bed" >&2; exit 1; }
[[ -s $vcf.csi || -s $vcf.tbi ]] || bcftools index -c "$vcf"
[[ $(bcftools query -l "$vcf" | wc -l) == 206 ]] || { echo "Expected 206 samples" >&2; exit 1; }

# Keep an uncompressed VCF with a GATK index for long chromosomes.
base=datasetI.206.moderate_dp3
raw=$base.biallelic.snp.vcf
bcftools view -R "$bed" -m2 -M2 -v snps -Ov -o "$raw" "$vcf"
gatk IndexFeatureFile -I "$raw"
for tag in QD SOR FS MQ MQRankSum ReadPosRankSum; do
    grep -q "^##INFO=<ID=$tag," "$raw" || { echo "Missing INFO/$tag" >&2; exit 1; }
done

filter() {
    local out=$base.$1
    shift
    gatk VariantFiltration -V "$raw" -O "$out.filtered.vcf" \
        --filter-name QD2 --filter-expression 'QD < 2.0' \
        --filter-name SOR3 --filter-expression 'SOR > 3.0' \
        --filter-name FS60 --filter-expression 'FS > 60.0' \
        --filter-name MQ40 --filter-expression 'MQ < 40.0' \
        --filter-name MQRankSum-12.5 --filter-expression 'MQRankSum < -12.5' \
        --filter-name ReadPosRankSum-8 --filter-expression 'ReadPosRankSum < -8.0' "$@"
    bcftools view -f PASS -Oz -o "$out.PASS.vcf.gz" "$out.filtered.vcf"
    bcftools index -f -c "$out.PASS.vcf.gz"
}
filter core6
filter core6_qual30 --filter-name QUAL30 --filter-expression 'QUAL < 30.0'
