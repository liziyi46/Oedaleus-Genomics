"""python regions.py cnmn cnmn genes.gff3.gz
python regions.py eurasia eurasia genes.gff3.gz
"""
import gzip
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

panel, folder, gff = sys.argv[1:]
out = Path(folder)
first, second = {'cnmn': ('China', 'Mongolia'), 'eurasia': ('OA', 'OD')}[panel]
keys = ['CHROM', 'BIN_START', 'BIN_END']
lgs = [f'LG{i}' for i in range(1, 13)]


def read_windows(filename, column, minimum):
    df = pd.read_table(out / filename, float_precision='round_trip')
    df = df[df.CHROM.isin(lgs) & (df.N_VARIANTS >= minimum) & np.isfinite(df[column])]
    if column == 'PI':
        df = df[df.PI > 0]
    return df.set_index(keys, verify_integrity=True)[column]


def merge(intervals, gap):
    merged = []
    for chrom, start, end in sorted(intervals, key=lambda x: (int(x[0][2:]), x[1], x[2])):
        if merged and chrom == merged[-1][0] and start <= merged[-1][2] + gap:
            merged[-1] = (chrom, merged[-1][1], max(end, merged[-1][2]))
        else:
            merged.append((chrom, start, end))
    return merged


def annotate(regions):
    opener = gzip.open if gff.endswith('.gz') else open
    with opener(gff, 'rt') as f:
        for line in f:
            if line.startswith('##FASTA'):
                break
            fields = line.rstrip().split('\t')
            if len(fields) != 9 or fields[2] != 'gene' or fields[0] not in lgs:
                continue
            left, right = map(int, fields[3:5])
            for group, chrom, start, end in regions:
                if chrom == fields[0] and start <= right and left <= end:
                    gene = re.search(r'LOCMIG\d+', fields[8])
                    if not gene:
                        raise ValueError(f'Missing gene ID at {chrom}:{left}-{right}')
                    yield group, chrom, start, end, gene[0], left, right


regional = panel == 'cnmn'
fst = read_windows('fst.windowed.weir.fst', 'WEIGHTED_FST', 20 if regional else 0)
a, b = [read_windows(f'{group}.windowed.pi', 'PI', 5 if regional else 0)
        for group in (first, second)]
ratio = np.log2(a / b).dropna().rename('LOG2_PI_RATIO')
windows = pd.concat([fst.rename('FST'), ratio], axis=1, join='inner')
if windows.empty:
    raise ValueError('No matched FST and diversity windows')

# Regional cutoffs use separate sets of eligible windows.
if regional:
    high = fst.clip(lower=0).quantile(.99)
    peaks = merge(fst[fst.clip(lower=0) >= high].index, 50000)
else:
    high = windows.FST.quantile(.99)
    ratio = windows.LOG2_PI_RATIO
low, upper = ratio.quantile([.01, .99])
windows['DOUBLE_EVIDENCE'] = (windows.FST >= high) & (
    (windows.LOG2_PI_RATIO <= low) | (windows.LOG2_PI_RATIO >= upper))

regions = []
for group, tail in [(first, ratio <= low), (second, ratio >= upper)]:
    if regional:
        # Intersect merged FST peaks with extreme pi windows, then join adjacent bases.
        overlaps = [(ch, max(s, i), min(e, j)) for ch, s, e in peaks
                    for c, i, j in ratio[tail].index if ch == c and s <= j and i <= e]
        hits = merge(overlaps, 1)
    else:
        hits = merge(windows[(windows.FST >= high) & tail].index, 0)
    regions.extend((group, *hit) for hit in hits)

windows.to_csv(out / 'windows.tsv', sep='\t')
cutoffs = pd.DataFrame([{'FST_q99': high, 'pi_q01': low, 'pi_q99': upper}])
cutoffs.to_csv(out / 'thresholds.tsv', sep='\t', index=False)
columns = ['population', 'chrom', 'start', 'end']
pd.DataFrame(regions, columns=columns).to_csv(out / 'regions.tsv', sep='\t', index=False)
genes = pd.DataFrame(annotate(regions), columns=columns + ['gene', 'gene_start', 'gene_end'])
genes.to_csv(out / 'genes.tsv', sep='\t', index=False)
