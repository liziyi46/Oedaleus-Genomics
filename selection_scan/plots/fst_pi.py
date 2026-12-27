"""python plots/fst_pi.py eurasia cnmn"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

plt.rcParams.update({
    'font.sans-serif': ['Arial', 'Liberation Sans', 'DejaVu Sans'], 'font.size': 7,
    'axes.spines.top': False, 'axes.spines.right': False, 'axes.linewidth': .6,
    'xtick.labelsize': 6, 'ytick.labelsize': 6, 'pdf.fonttype': 42,
})


def plot(folder, first, second, colors):
    data = pd.read_table(folder / 'windows.tsv')
    # Use the scan cutoffs before joining the China–Mongolia windows.
    q = pd.read_table(folder / 'thresholds.tsv').iloc[0]
    x, y = data.LOG2_PI_RATIO, data.FST
    left = (y >= q.FST_q99) & (x <= q.pi_q01)
    right = (y >= q.FST_q99) & (x >= q.pi_q99)
    if not data.DOUBLE_EVIDENCE.eq(left | right).all():
        raise ValueError(f'Window flags disagree with thresholds in {folder}')

    fig, ax = plt.subplots(figsize=(3.5, 2.65), layout='constrained')
    ax.scatter(x, y, c='#B8B8B8', s=2, alpha=.45, lw=0)
    ax.axhline(q.FST_q99, color='black', lw=.6, ls='--')
    for cutoff in (q.pi_q01, q.pi_q99):
        ax.axvline(cutoff, color='black', lw=.6, ls='--')
    ax.axvline(0, color='black', lw=.5, ls=':')
    # Each highlighted point is a single window meeting both cutoffs.
    for mask, color in zip((left, right), colors):
        ax.scatter(x[mask], y[mask], s=9, c=color, edgecolors='black', lw=.25, zorder=3)
    ax.set_title(f'{first} vs {second}', fontsize=7)
    ax.set_ylabel(r'$F_{\mathrm{ST}}$')
    ax.set_xlabel(rf'$\log_2(\pi_{{\mathrm{{{first}}}}}/\pi_{{\mathrm{{{second}}}}})$')
    fig.savefig(folder / 'fst_pi.pdf')
    plt.close(fig)


eurasia, cnmn = map(Path, sys.argv[1:])
plot(eurasia, 'OA', 'OD', ('#A6761D', '#009E73'))
plot(cnmn, 'China', 'Mongolia', ('#E69F00', '#0072B2'))
