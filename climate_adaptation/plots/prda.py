"""python plots/prda.py results site_groups.csv  # site_id,group (China/Mongolia or OA/OD)"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

out = Path(sys.argv[1])
group = pd.read_csv(sys.argv[2], index_col='site_id')['group']
sites = pd.read_csv(out / 'sites.csv', index_col=0)
arrows = pd.read_csv(out / 'arrows.csv', index_col=0)
pct = pd.read_csv(out / 'constrained_axes.csv', index_col='axis')['percent']
if not group.index.is_unique or set(sites.index) != set(group.index):
    raise ValueError('Expected one group per site')
if set(group) == {'China', 'Mongolia'}:
    colors = {'China': '#E69F00', 'Mongolia': '#0072B2'}
    highlight = 'BIO8'
    signs = -np.sign([arrows.loc['BIO3', 'RDA1'], arrows.loc['BIO8', 'RDA2']])
    offsets = [(-5, 5), (1, -19), (-7, -9), (9, -12), (7, 21), (13, -2)]
elif set(group) == {'OA', 'OD'}:
    colors = {'OA': '#2475A5', 'OD': '#D68B3B'}
    highlight = 'BIO18'
    signs = np.sign(arrows.loc['BIO18'].to_numpy())
    offsets = [(0, -7), (-5, -4), (-4, 5), (3, 5), (5, -4), (4, 4)]
else:
    raise ValueError('Expected China/Mongolia or OA/OD')

# Match the axis orientation of the figure, reflecting sites and vectors together.
signs[signs == 0] = 1
sites *= signs
arrows *= signs
arrows *= 0.74 * (sites.abs().max() / arrows.abs().max()).min()
plt.rcParams.update({'font.sans-serif': ['Arial', 'DejaVu Sans'], 'font.size': 7, 'pdf.fonttype': 42})
fig, ax = plt.subplots(figsize=(3.35, 2.95), layout='constrained')
ax.axhline(0, ls='--', lw=.6, color='.65')
ax.axvline(0, ls='--', lw=.6, color='.65')
for name, color in colors.items():
    points = sites.loc[group[group == name].index]
    ax.scatter(points.RDA1, points.RDA2, s=13, color=color, edgecolors='.25', lw=.3, label=name)
for (bio, row), offset in zip(arrows.iterrows(), offsets, strict=True):
    color = '#C42626' if bio == highlight else '#222222'
    ax.annotate('', tuple(row), (0, 0), arrowprops=dict(arrowstyle='->', color=color, lw=1, shrinkB=0))
    ax.annotate(bio, tuple(row), xytext=offset, textcoords='offset points', color=color,
                ha='right' if offset[0] < 0 else 'left', va='center', weight='bold')
for axis, label in zip([ax.set_xlabel, ax.set_ylabel], ['RDA1', 'RDA2']):
    axis(f'{label} ({pct[label]:.1f}% constrained)')
ax.margins(x=.23, y=.26)
ax.legend(frameon=False, loc='upper left')
fig.savefig(out / 'prda.pdf')
