"""python burden.py annotated.vcf.gz samples.csv results

Use the sample and country columns from Table S12 and an existing output directory.
"""
import gzip
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

vcf, metadata, folder = sys.argv[1:]
out = Path(folder)
effects = {
    'LOF': {'transcript_ablation', 'splice_acceptor_variant', 'splice_donor_variant',
            'stop_gained', 'frameshift_variant', 'stop_lost', 'start_lost'},
    'missense': {'missense_variant'},
    'synonymous': {'synonymous_variant'},
}


def annotations(info):
    ann = next((x[4:] for x in info.split(';') if x.startswith('ANN=')), '')
    classes, genes = set(), defaultdict(set)
    for record in ann.split(','):
        fields = record.split('|')
        if len(fields) < 5:
            continue
        terms = set(fields[1].split('&'))
        gene = fields[4] or fields[3]
        for name, terms_of_interest in effects.items():
            if terms & terms_of_interest:
                classes.add(name)
                if gene and name != 'synonymous':
                    genes[gene].add(name)
    return classes, genes


gt = {a + sep + b: int(a) + int(b) for a in '01' for b in '01' for sep in '/|'}
with gzip.open(vcf, 'rt') as f:
    ids = next(line for line in f if line.startswith('#CHROM\t')).rstrip().split('\t')[9:]
    if len(ids) != len(set(ids)):
        raise ValueError('Duplicate sample names in the VCF')
    samples = pd.read_csv(metadata, dtype=str, usecols=['sample', 'country']).dropna(how='all')
    data = samples.set_index('sample', verify_integrity=True).loc[ids].copy()
    data['country'] = data.country.str.strip()
    data['population'] = np.where(data.country.isin(['China', 'Mongolia']), 'OA', 'OD')
    data['cn_mn'] = (data.population == 'OA') & (data.index != 'N_330')
    if (data.country.isna().any() or data.country.eq('').any() or
            data.population.value_counts().to_dict() != {'OA': 91, 'OD': 115} or
            data.loc[data.cn_mn, 'country'].value_counts().to_dict() != {'China': 62, 'Mongolia': 28}):
        raise ValueError('Check the sample IDs and countries against Table S12')

    def zeros():
        return np.zeros(len(ids), dtype=int)

    dosage = {key: zeros() for key in effects}
    called = {key: zeros() for key in effects}
    gene_lof = defaultdict(zeros)
    for line in f:
        fields = line.rstrip().split('\t', 9)
        classes, genes = annotations(fields[7])
        if not classes:
            continue
        if ',' in fields[4]:
            raise ValueError('Expected biallelic SNPs')
        index = fields[8].split(':').index('GT')
        values = np.array([gt.get(s.split(':')[index], -1) for s in fields[9].split('\t')])
        # Only called genotypes contribute to the sum. An empty sum remains zero.
        observed = values >= 0
        values[~observed] = 0
        for key in classes:
            called[key] += observed
            dosage[key] += values
        # Retain the LoF/missense gene universe. Count each gene once per site.
        for gene, categories in genes.items():
            gene_lof[gene] += values if 'LOF' in categories else 0

if not gene_lof:
    raise ValueError('No LoF or missense annotations found in ANN')
for key in effects:
    data[key + '_allele_dosage'] = dosage[key]
    data[key + '_called_sites'] = called[key]
data['ratio'] = data.LOF_allele_dosage / data.synonymous_allele_dosage.replace(0, np.nan)
data.to_csv(out / 'individuals.tsv', sep='\t')
matrix = pd.DataFrame(gene_lof, index=data.index).T
matrix.to_csv(out / 'gene_lof.tsv', sep='\t', index_label='gene')
