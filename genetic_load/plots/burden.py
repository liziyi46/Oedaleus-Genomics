"""python plots/burden.py results genes.gff3.gz"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, ListedColormap, to_rgb
from matplotlib.ticker import MaxNLocator
from matplotlib.transforms import Bbox

out, gff = map(Path, sys.argv[1:])
people = pd.read_table(out / 'individuals.tsv')
tests = pd.read_table(out / 'individual_tests.tsv', index_col='panel')
genes = pd.read_table(out / 'oa_od_genes.tsv')
terms = pd.read_table(out / 'oa_od_kegg.tsv')
colors = {'OA': '#a57c1d', 'OD': '#286bb7', 'China': '#e8a300', 'Mongolia': '#257dbc'}
# Display labels only. Gene membership and significance come from the enrichment table.
names = {
    'ko04015': 'Rap1 signaling pathway',
    'ko04020': 'Calcium signaling pathway',
    'ko04022': 'cGMP-PKG signaling pathway',
    'ko04072': 'Phospholipase D signaling pathway',
    'ko04211': 'Longevity regulating pathway',
    'ko04261': 'Adrenergic signaling in cardiomyocytes',
    'ko04270': 'Vascular smooth muscle contraction',
    'ko04540': 'Gap junction',
    'ko04713': 'Circadian entrainment',
    'ko04714': 'Thermogenesis',
    'ko04722': 'Neurotrophin signaling pathway',
    'ko04750': 'Inflammatory mediator regulation of TRP channels',
    'ko04911': 'Insulin secretion',
    'ko04915': 'Estrogen signaling pathway',
    'ko04918': 'Thyroid hormone synthesis',
    'ko04923': 'Regulation of lipolysis in adipocytes',
    'ko04925': 'Aldosterone synthesis and secretion',
    'ko04926': 'Relaxin signaling pathway',
    'ko04927': 'Cortisol synthesis and secretion',
    'ko04934': 'Cushing syndrome',
    'ko04970': 'Salivary secretion',
    'ko04979': 'Cholesterol metabolism',
}
plt.rcParams.update({'font.sans-serif': ['Arial', 'Liberation Sans', 'DejaVu Sans'],
                     'font.size': 7, 'pdf.fonttype': 42, 'axes.linewidth': .7})
fig = plt.figure(figsize=(210 / 25.4, 260 / 25.4), dpi=180)
rng = np.random.default_rng(20261011)  # Horizontal jitter only.


def panel(label, title, x, y, w, h):
    ax = fig.add_axes([x / 210, y / 260, w / 210, h / 260])
    ax.set_title(title, fontsize=8, weight='bold')
    ax.set_title(label, loc='left', fontsize=9, weight='bold')
    ax.tick_params(length=2.4, pad=2)
    return ax


def boxplot(label, x, y, title, data, group, pair, metric):
    ax = panel(label, title, x, y, 51, 31)
    values = [data.loc[data[group] == key, metric].dropna().to_numpy() for key in pair]
    test = tests.loc[label]
    if [len(v) for v in values] != [test.n1, test.n2]:
        raise ValueError(f'Panel {label} does not match test sample sizes')
    for i, (key, v) in enumerate(zip(pair, values), 1):
        color = colors[key]
        edge = np.array(to_rgb(color)) * .75
        bp = ax.boxplot(v, positions=[i], widths=.48, patch_artist=True, showfliers=False)
        bp['boxes'][0].set(facecolor=color, edgecolor=edge, alpha=.77)
        for part in bp['whiskers'] + bp['caps'] + bp['medians']:
            part.set(color=edge, linewidth=.75)
        ax.scatter(i + rng.uniform(-.105, .105, len(v)), v, s=9, color=color,
                   edgecolor='#444444', linewidth=.28, alpha=.82, zorder=4)
    top = max(v.max() for v in values)
    ax.plot([1, 1, 2, 2], top * np.array([1.035, 1.055, 1.055, 1.035]), 'k-', lw=.65)
    p = test.p_value
    ax.text(1.5, top * 1.073, f'P = {p:.2e}' if p < .001 else f'P = {p:.3f}', ha='center', va='bottom')
    ax.set(xlim=(.55, 2.45), ylim=(-.025 * top, 1.23 * top))
    ax.set_xticks([1, 2], [f'{k}\n(n={len(v)})' for k, v in zip(pair, values)])
    ax.yaxis.set_major_locator(MaxNLocator(4, integer=metric != 'ratio'))
    if label in 'ad':
        ax.set_ylabel('LoF / synonymous dosage')
    if label in 'be':
        ax.set_ylabel('Alternative-allele dosage')


for code, y, data, group, pair in [('abc', 221, people, 'population', ['OA', 'OD']),
                                    ('def', 177, people[people.cn_mn], 'country', ['China', 'Mongolia'])]:
    boxplot(code[0], 18, y, 'Normalized LoF', data, group, pair, 'ratio')
    # Only panel b requires a called LoF genotype.
    called = data[data.LOF_called_sites > 0] if code[1] == 'b' else data
    boxplot(code[1], 85, y, 'Total LoF dosage', called, group, pair, 'LOF_allele_dosage')
    boxplot(code[2], 152, y, 'Total missense dosage', data, group, pair, 'missense_allele_dosage')

# Cumulative positions use the last annotated coordinate of each linkage group.
ref = pd.read_table(gff, comment='#', header=None, usecols=[0, 2, 3, 4, 8],
                    names=['chrom', 'feature', 'start', 'end', 'attributes'])
ref = ref[ref.chrom.str.fullmatch(r'LG(?:[1-9]|1[012])')].copy()
ref['lg'] = ref.chrom.str[2:].astype(int)
offset = ref.groupby('lg').end.max().cumsum().shift(fill_value=0)
ref = ref[ref.feature == 'gene'].copy()
ref['gene'] = ref.attributes.str.extract(r'(LOCMIG\d+)')
ref['x'] = ref.start + ref.lg.map(offset)
g = genes.merge(ref[['gene', 'lg', 'x']], on='gene', validate='one_to_one')
g['y'] = -np.log10(g.FDR.clip(lower=np.finfo(float).tiny))
hits = g[g.FDR < .05]
ax = panel('g', 'Gene-level LoF burden (OA–OD)', 18, 94, 185, 67)
for lg, group in g.groupby('lg'):
    ax.scatter(group.x, group.y, s=7, color=colors['OD' if lg % 2 else 'OA'], alpha=.8, lw=0)
ax.axhline(-np.log10(.05), color='#b2191e', ls='--', lw=.7)
ax.scatter(hits.x, hits.y, marker=(8, 2, 0), s=24, color='#b2191e', lw=.65, zorder=4)
score = r'$-\log_{10}(\mathrm{FDR})$'
ax.set(ylabel=score, ylim=(-.2, max(50, g.y.max() * 1.13)))
ax.margins(x=.016)
mid = g.groupby('lg').x.agg(lambda a: (a.min() + a.max()) / 2)
ax.set_xticks(mid, ['LG1' if i == 1 else str(i) for i in mid.index])


def label_genes(ax, hits):
    # Label crowded points first, keeping text clear of other significant points.
    fig.canvas.draw()
    xy = ax.transData.transform(hits[['x', 'y']].to_numpy())
    unit = fig.dpi / 72
    boxes = [Bbox.from_bounds(x - 2*unit, y - 2*unit, 4*unit, 4*unit) for x, y in xy]
    distances = np.linalg.norm(xy[:, None] - xy[None, :], axis=2)
    np.fill_diagonal(distances, np.inf)
    angles = np.radians([90, 45, 135, 0, 180, -45, -135, -90, 30, 60, 120, 150, -30, -60, -120, -150])
    shifts = np.arange(5, 240, 3)[:, None] * np.exp(1j * angles)
    for i in np.argsort(distances.min(axis=1)):
        row = hits.iloc[i]
        for shift in shifts.ravel():
            x, y = xy[i] + unit * np.array([shift.real, shift.imag])
            box = Bbox.from_bounds(x - 26*unit, y - 4.4*unit, 52*unit, 8.8*unit)
            if not (ax.bbox.contains(box.x0, box.y0) and ax.bbox.contains(box.x1, box.y1)):
                continue
            if box.y0 < ax.transData.transform((0, -np.log10(.05) + .22))[1] or any(box.overlaps(b) for b in boxes):
                continue
            boxes.append(box)
            tx, ty = ax.transData.inverted().transform((x, y))
            ax.plot([row.x, tx], [row.y, ty], color='#777777', lw=.3)
            ax.text(tx, ty, row.gene, ha='center', va='center', fontsize=6.4, zorder=5,
                    bbox=dict(facecolor='white', edgecolor='none', pad=.1))
            break
        else:
            raise ValueError(f'No room to label {row.gene}')


label_genes(ax, hits)
terms = terms[terms.FDR < .05].sort_values(['fold_enrichment', 'FDR']).reset_index(drop=True)
h = panel('h', 'KEGG enrichment', 90, 11, 45, 69)
m = panel('i', 'Gene–pathway membership', 138, 11, 65, 69)
cmap = LinearSegmentedColormap.from_list('FDR', ['#1653a4', '#c4160c'])
sizes = 21 * terms.candidate_term_count - 20
points = h.scatter(terms.fold_enrichment, terms.index, s=sizes, c=-np.log10(terms.FDR),
                   cmap=cmap, edgecolors='#444444', lw=.25)
h.axvline(1, color='#aaaaaa', lw=.55, ls='--')
h.set_yticks(terms.index, terms.term_id.replace(names), fontsize=6.4)
h.set(xlabel='Fold enrichment', xlim=(0, 1.1 * terms.fold_enrichment.max()), ylim=(-.5, len(terms) - .5))
h.xaxis.set_major_locator(MaxNLocator(4))
matrix = terms.candidate_genes.str.get_dummies(sep=',')
matrix = matrix[matrix.sum().sort_values(ascending=False, kind='stable').index]
m.pcolormesh(matrix, cmap=ListedColormap(['white', '#b2191e']), edgecolors='#dddddd', lw=.25)
m.set_xticks(np.arange(len(matrix.columns)) + .5, [k[:6] + '\n' + k[6:] for k in matrix], fontsize=5.8)
m.set_yticks([])
cb = fig.colorbar(points, cax=fig.add_axes([.047, .143, .014, .138]))
cb.ax.tick_params(labelsize=6.3, length=1.5, pad=1)
cb.ax.yaxis.set_label_position('left')
cb.set_label(score, labelpad=2)
counts = sorted(terms.candidate_term_count.unique())
handles = [h.scatter([], [], s=21*n - 20, color='#777777') for n in counts]
fig.legend(handles, counts, title='Gene number', frameon=False, loc='lower left',
           bbox_to_anchor=(.02, .05), fontsize=6.5, title_fontsize=6.5)
fig.savefig(out / 'burden.pdf')
