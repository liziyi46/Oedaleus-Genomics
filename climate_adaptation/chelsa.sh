#!/usr/bin/env bash
set -euo pipefail
command -v gdal_translate >/dev/null || { echo 'Missing gdal_translate' >&2; exit 1; }
base=https://os.zhdk.cloud.switch.ch/chelsav2/GLOBAL/climatologies
export GDAL_DISABLE_READDIR_ON_OPEN=EMPTY_DIR CPL_VSIL_CURL_ALLOWED_EXTENSIONS=.tif
clip() {
    gdal_translate -q -of GTiff -ot Float32 -unscale -r average \
        -projwin 70 60 140 33 -tr 0.5 0.5 -co COMPRESS=DEFLATE -co TILED=YES \
        "/vsicurl/$base/$1" "climate/$2.tif"
}
for bio in 3 5 6 8 13 18; do
    clip "1981-2010/bio/CHELSA_bio${bio}_1981-2010_V.2.1.tif" "current_1981-2010_BIO$bio"
    for model in GFDL-ESM4 IPSL-CM6A-LR MPI-ESM1-2-HR MRI-ESM2-0 UKESM1-0-LL; do
        for ssp in ssp126 ssp370; do
            for period in 2041-2070 2071-2100; do
                file="CHELSA_bio${bio}_${period}_${model,,}_${ssp}_V.2.1.tif"
                clip "$period/$model/$ssp/bio/$file" "${model}_${ssp}_${period}_BIO$bio"
            done
        done
    done
done
