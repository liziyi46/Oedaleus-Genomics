"""python compare_burden.py results"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, mannwhitneyu, ttest_ind

out = Path(sys.argv[1])
data = pd.read_table(out / 'individuals.tsv', index_col='sample', float_precision='round_trip')
matrix = pd.read_table(out / 'gene_lof.tsv', index_col='gene').loc[:, data.index]
regional = data.loc[data.cn_mn].copy()
# The regional analysis read ratios stored to eight decimal places.
regional['ratio'] = regional.ratio.round(8)

# The ratio requires positive synonymous dosage. Individuals with no called
# LoF genotypes retain a zero sum in the ratio but are excluded from panel b.
comparisons = [
    ('a', data, 'ratio'),
    ('b', data[data.LOF_called_sites > 0], 'LOF_allele_dosage'),
    ('c', data, 'missense_allele_dosage'),
    ('d', regional, 'ratio'),
    ('e', regional, 'LOF_allele_dosage'),
    ('f', regional, 'missense_allele_dosage'),
]
rows = []
for panel, df, metric in comparisons:
    if panel in 'abc':
        labels, first, second = df.population, 'OA', 'OD'
    else:
        labels, first, second = df.country, 'China', 'Mongolia'
    x, y = [df.loc[labels == name, metric].dropna() for name in (first, second)]
    if metric == 'ratio':
        test = ttest_ind(x, y, equal_var=False)
    else:
        test = mannwhitneyu(x, y, alternative='two-sided', method='asymptotic', use_continuity=True)
    rows.append((panel, metric, first, second, len(x), len(y), x.mean(), y.mean(),
                 test.statistic, test.pvalue))

columns = ['panel', 'metric', 'group1', 'group2', 'n1', 'n2', 'mean1', 'mean2', 'statistic', 'p_value']
pd.DataFrame(rows, columns=columns).to_csv(out / 'individual_tests.tsv', sep='\t', index=False)


def gene_tests(dosage, labels, first, second, filename):
    x, y = [dosage.loc[:, labels.index[labels == name]] for name in (first, second)]
    tests = ttest_ind(x, y, axis=1, equal_var=False)
    # Genes with zero dosage in both groups remain in the OA–OD correction.
    p = np.where((x.sum(axis=1) + y.sum(axis=1)) == 0, 1., tests.pvalue)
    result = pd.DataFrame({
        f'mean_{first}': x.mean(axis=1), f'mean_{second}': y.mean(axis=1),
        f'carrier_{first}': (x > 0).sum(axis=1), f'carrier_{second}': (y > 0).sum(axis=1),
        't_statistic': tests.statistic, 'df': tests.df, 'p_value': p,
        'FDR': false_discovery_control(p, method='bh'),
    })
    result.loc[result.t_statistic.isna(), 'df'] = np.nan
    result.sort_values('p_value').to_csv(out / filename, sep='\t')


gene_tests(matrix, data.population, 'OA', 'OD', 'oa_od_genes.tsv')
local = matrix[regional.index]
gene_tests(local.loc[local.sum(axis=1) > 0], regional.country, 'China', 'Mongolia', 'cn_mn_genes.tsv')
