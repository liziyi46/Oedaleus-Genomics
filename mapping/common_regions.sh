#!/usr/bin/env bash
set -euo pipefail
for tool in samtools bedtools bgzip tabix; do
    command -v "$tool" >/dev/null || { echo "Missing $tool" >&2; exit 1; }
done

# Moderate thresholds follow the shared-region record. Strict reproduces the old 01 script.
case ${1:?Choose moderate or strict} in
    strict)   cn=80; eu=50 ;;
    moderate) cn=70; eu=30 ;;
    *) exit 1 ;;
esac
cnmn=()
other=()
excluded=0
for bam in data/bam/*.bam; do
    sample=${bam##*/}
    case ${sample%.bam} in
        CH_16|OD014|FR_10|FR_11) ((++excluded)); continue ;;
    esac
    samtools quickcheck "$bam"
    [[ -s $bam.csi || -s $bam.bai || -s ${bam%.bam}.bai ]] || { echo "Missing index for $bam" >&2; exit 1; }
    if [[ ${sample%.bam} =~ ^(A[1-9]|BA1|C[12]|D[1-5]|E([1-9]|10)|N_[0-9]+)$ ]]; then
        cnmn+=("$bam")
    else
        other+=("$bam")
    fi
done
(( ${#cnmn[@]} == 87 && ${#other[@]} == 119 && excluded == 4 )) || { echo "Check BAM groups" >&2; exit 1; }

callable() {
    local group=$1 percent=$2 bam bed
    shift 2
    local minimum=$(( ($# * percent + 99) / 100 ))
    local files=()
    for bam in "$@"; do
        bed="${bam##*/}.dp$dp.bed.gz"
        samtools depth -q 20 -Q 20 "$bam" |
            awk -v d="$dp" 'BEGIN {OFS="\t"}
                $3>=d {print $1, $2-1, $2}' |
            bedtools merge -i - | bgzip -c > "$bed"
        files+=("$bed")
    done
    bedtools multiinter -i "${files[@]}" |
        awk -v n="$minimum" 'BEGIN {OFS="\t"} $4>=n {print $1,$2,$3}' |
        bedtools merge -i - > "$group.bed"
}

for dp in 1 3 5; do
    prefix="$1.dp$dp"
    callable "$prefix.cnmn" "$cn" "${cnmn[@]}"
    callable "$prefix.eu" "$eu" "${other[@]}"
    bedtools intersect -a "$prefix.cnmn.bed" -b "$prefix.eu.bed" |
        bedtools merge -i - > "$prefix.common.bed"
    bgzip -c "$prefix.common.bed" > "$prefix.common.bed.gz"
    tabix -f -C -p bed "$prefix.common.bed.gz"
done
