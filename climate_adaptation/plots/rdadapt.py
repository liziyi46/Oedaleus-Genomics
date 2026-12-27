"""python plots/rdadapt.py results genes.tsv  # output of annotate_rda.py"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

out = Path(sys.argv[1])
tests = out / 'all_snp_tests.tsv.gz'
genes = pd.read_table(sys.argv[2]).dropna(subset=['gene_id'])
columns = ['variant_id', 'p.value', 'official_hit']
parts = []
n_tests = 0
for block in pd.read_table(tests, usecols=columns, chunksize=100000):
    # Unplaced scaffolds count toward the threshold but have no LG coordinate.
    n_tests += len(block)
    coords = block.variant_id.str.extract(r'^LG([1-9]|1[012]):(\d+):')
    placed = coords[0].notna()
    if block.loc[~placed, 'official_hit'].any():
        raise ValueError('A candidate lies outside LG1–LG12')
    subset = block.loc[placed].copy()
    subset[['lg', 'pos']] = coords.loc[placed].astype(int)
    parts.append(subset)
df = pd.concat(parts, ignore_index=True)
del parts
length = df.groupby('lg').pos.max()
offset = (length + 1000000).cumsum().shift(fill_value=0)
df['x'] = df.pos + df.lg.map(offset)
df['y'] = -np.log10(df['p.value'].clip(lower=1e-300))
hits = df[df.official_hit]
if not set(genes.variant_id) <= set(hits.variant_id):
    raise ValueError('Gene annotations do not match the SNP scan')

plt.rcParams.update({'font.sans-serif': ['Arial', 'DejaVu Sans'], 'font.size': 7, 'pdf.fonttype': 42})
fig, ax = plt.subplots(figsize=(7.1, 2.35), layout='constrained')
for parity, color in enumerate(['#76AFD1', '#18699E']):
    bg = df[(df.lg % 2 == parity) & ~df.official_hit]
    ax.scatter(bg.x, bg.y, color=color, s=.15 if len(df) > 100000 else 2, lw=0, rasterized=True)
ax.scatter(hits.x, hits.y, color='#E87C19', edgecolors='.3', lw=.3, s=11,
           label=f'{len(hits)} candidate SNPs')
ax.axhline(-np.log10(.01 / n_tests), ls='--', color='.35', lw=.7, label='Bonferroni threshold')
if len(genes):
    linked = hits.merge(genes[['variant_id', 'gene_id']], on='variant_id')
    labels = linked.loc[linked.groupby('gene_id')['p.value'].idxmin()].sort_values(['x', 'gene_id'])
else:
    labels = hits.assign(gene_id=hits.variant_id.str.rsplit(':', n=2).str[0])
for i, row in enumerate(labels.itertuples()):
    ax.annotate(row.gene_id, (row.x, row.y), xytext=((i + .5) / len(labels), .84 + .08 * (i % 2)),
                textcoords='axes fraction', ha='center', color='#853C16', fontsize=6,
                arrowprops=dict(arrowstyle='-', color='#A97B5D', lw=.55))
ax.set_xticks(offset + length / 2, [f'LG{i}' if i == 1 else str(i) for i in length.index])
ax.set_ylim(0, df.y.max() * 1.32)
ax.margins(x=.02)
ax.set_ylabel(r'$-\log_{10}(P)$')
ax.legend(frameon=False, loc='lower center', bbox_to_anchor=(.5, 1), ncol=2)
fig.savefig(out / 'rdadapt.pdf', dpi=600)
