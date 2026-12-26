#!/usr/bin/env bash
set -euo pipefail
for tool in plink bcftools; do
    command -v "$tool" >/dev/null || { echo "Missing $tool" >&2; exit 1; }
done

# The no-mask branch is reconstructed from the archived VCF inventory and original filtering commands.
case ${1:?Choose none or sensitivity} in
    none)
        raw=datasetI.206.moderate_dp3.core6.PASS.vcf.gz
        geno=$raw
        prefix=none
        limits=(0.50)
        ;;
    sensitivity)
        raw=data/moderate.dp3.common.biallelic.snp.tags.vcf.gz
        geno=data/moderate.dp3.common.geno20.vcf.gz
        prefix=moderate.dp3
        limits=(0.50 0.30 0.20)
        ;;
    *) exit 1 ;;
esac
convert() {
    plink --vcf "$1" --double-id --allow-extra-chr --set-missing-var-ids '@:#:$1:$2' --make-bed --out "$2"
}
convert "$geno" "$prefix.all206"
plink --bfile "$prefix.all206" --allow-extra-chr --missing --out "$prefix.all206"
[[ $(wc -l < "$prefix.all206.fam") == 206 ]] || { echo "Expected 206 samples" >&2; exit 1; }

for mind in "${limits[@]}"; do
    panel=$prefix.mind${mind#0.}
    awk -v t="$mind" 'NR>1 && $6<=t {print $2}' "$prefix.all206.imiss" | sort -u > "$panel.keep"
    bcftools view -S "$panel.keep" -Ou "$raw" |
        bcftools +fill-tags -Ou -- -t F_MISSING,AC,AN,AF,MAF,NS |
        bcftools view -i 'INFO/F_MISSING<=0.20' -Oz -o "$panel.geno20.nomaf.vcf.gz"
    bcftools index -f -c "$panel.geno20.nomaf.vcf.gz"
    if [[ $prefix == none ]]; then
        [[ $(wc -l < "$panel.keep") == 173 && $(bcftools index -n "$panel.geno20.nomaf.vcf.gz") == 13009 ]] ||
            { echo "Check the no-mask panel against the archive" >&2; exit 1; }
    fi
    for maf in 0.01 0.05; do
        out=$panel.geno20.maf${maf#0.}
        bcftools view -q "$maf:minor" -Oz -o "$out.vcf.gz" "$panel.geno20.nomaf.vcf.gz"
        bcftools index -f -c "$out.vcf.gz"
        convert "$out.vcf.gz" "$out"
        plink --bfile "$out" --allow-extra-chr --indep-pairwise 50 5 0.2 --out "$out.ld"
        plink --bfile "$out" --allow-extra-chr --extract "$out.ld.prune.in" --make-bed --out "$out.ldpruned"
    done
done
