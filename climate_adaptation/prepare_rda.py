"""python prepare_rda.py cohort.vcf.gz climate.csv prepared/pca.eigenvec prepared"""
import csv
import gzip
import math
import subprocess
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median

vcf, climate, eigenvec, out = map(Path, sys.argv[1:])
bios = ['BIO3', 'BIO5', 'BIO6', 'BIO8', 'BIO13', 'BIO18']
samples = subprocess.check_output(['bcftools', 'query', '-l', vcf], text=True).splitlines()
if not samples or len(set(samples)) != len(samples):
    raise ValueError('Missing or duplicate VCF samples')

with climate.open(encoding='utf-8-sig') as f:
    rows = list(csv.DictReader(f))
meta = {r['sample']: r for r in rows}
with eigenvec.open() as f:
    header = f.readline().lstrip('#').split()
    pc_rows = [dict(zip(header, line.split(), strict=True)) for line in f if line.strip()]
pcs = {r['IID']: [float(r[k]) for k in ('PC1', 'PC2', 'PC3')] for r in pc_rows}
if len(meta) != len(rows) or len(pcs) != len(pc_rows) or set(samples) != pcs.keys():
    raise ValueError('Check sample IDs in climate and PCA tables')

groups = defaultdict(list)
env = {}
for i, sample in enumerate(samples):
    row = meta[sample]
    lat, lon = float(row['Latitude']), float(row['Longitude'])
    values = [float(row[b]) for b in bios]
    if not (-90 <= lat <= 90 and -180 <= lon <= 180 and all(map(math.isfinite, values))):
        raise ValueError(f'Invalid site or climate values for {sample}')
    site = f'{lat:.6f}_{lon:.6f}'
    first = env.setdefault(site, [lat, lon, *values])
    if any(abs(a - b) > 1e-5 for a, b in zip(first[2:], values)):
        raise ValueError(f'Conflicting climate values at {site}')
    groups[site].append(i)
sites = sorted(groups)

with (out / 'environment_2021_sites.csv').open('w', newline='') as e, \
     (out / 'site_PCs_MAF_only.csv').open('w', newline='') as p:
    ce, cp = csv.writer(e), csv.writer(p)
    ce.writerow(['site_id', 'Latitude', 'Longitude', 'n_individuals', *bios])
    cp.writerow(['site_id', 'PC1', 'PC2', 'PC3'])
    for site in sites:
        idx = groups[site]
        lat, lon, *values = env[site]
        ce.writerow([site, lat, lon, len(idx), *values])
        axes = zip(*(pcs[samples[i]] for i in idx))
        cp.writerow([site, *(sum(axis) / len(idx) for axis in axes)])

dosage = {a + sep + b: int(a) + int(b) for a in '01' for b in '01' for sep in '/|'}
fmt = '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n'
with gzip.open(out / 'matrix_2021_site_median.tsv.gz', 'wt') as matrix, \
     gzip.open(out / 'variant_missingness_summary.tsv.gz', 'wt') as qc, \
     subprocess.Popen(['bcftools', 'query', '-f', fmt, vcf], stdout=subprocess.PIPE, text=True) as proc:
    matrix.write('variant_id\t' + '\t'.join(sites) + '\n')
    qc.write('variant_id\tindividual_called_fraction\tsite_missing_fraction\tkept_2021\n')
    for line in proc.stdout:
        chrom, pos, ref, alt, *gt = line.rstrip('\n').split('\t')
        if len(ref) != 1 or len(alt) != 1 or alt == '.':
            continue
        if len(gt) != len(samples):
            raise ValueError(f'Unexpected genotype count at {chrom}:{pos}')
        snp = f'{chrom}:{pos}:{ref}:{alt}'
        calls = [dosage.get(x) for x in gt]
        af = []
        for site in sites:
            obs = [calls[i] for i in groups[site] if calls[i] is not None]
            af.append(sum(obs) / (2 * len(obs)) if obs else None)
        # Fill missing sites with the median across observed sites at this SNP.
        observed = [x for x in af if x is not None]
        missing = af.count(None) / len(af)
        called = (len(calls) - calls.count(None)) / len(calls)
        keep = False
        if observed:
            fill = median(observed)
            af = [fill if x is None else x for x in af]
            keep = 0.05 <= sum(af) / len(af) <= 0.95 and max(af) > min(af)
            if keep:
                matrix.write(snp + '\t' + '\t'.join(f'{x:.10g}' for x in af) + '\n')
        qc.write(f'{snp}\t{called:.8g}\t{missing:.8g}\t{int(keep)}\n')
    if proc.wait():
        raise RuntimeError('bcftools query failed')
