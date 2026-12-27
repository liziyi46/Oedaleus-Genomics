"""python windows.py cnmn cnmn.vcf.gz samples.csv cnmn
python windows.py eurasia eurasia.vcf.gz samples.csv eurasia

Use the sample and country columns of Table S12. Both panels precede MAF
filtering and LD pruning. Use a separate existing output folder for each.
"""
import shutil
import subprocess as sp
import sys
from pathlib import Path

import pandas as pd

panel, vcf, metadata, folder = sys.argv[1:]
out = Path(folder)
for tool in ('bcftools', 'vcftools'):
    if not shutil.which(tool):
        sys.exit(f'Missing {tool}')

ids = sp.check_output(['bcftools', 'query', '-l', vcf], text=True).splitlines()
table = pd.read_csv(metadata, dtype=str, usecols=['sample', 'country']).dropna(how='all')
country = table.set_index('sample', verify_integrity=True).country.loc[ids].str.strip()
if not country.index.is_unique or country.isna().any() or country.eq('').any():
    raise ValueError('Check sample IDs and countries')

if panel == 'cnmn':
    groups = country
    expected = {'China': 62, 'Mongolia': 24}
    if not groups.loc[['E1', 'E2', 'E3']].eq('China').all():
        raise ValueError('Check E1–E3 against Table S12')
elif panel == 'eurasia':
    groups = country.isin(['China', 'Mongolia']).map({True: 'OA', False: 'OD'})
    expected = {'OA': 90, 'OD': 83}
    lgs = ','.join(f'LG{i}' for i in range(1, 13))
    subset = out / 'LG1_LG12.vcf.gz'
    if subset.resolve() == Path(vcf).resolve():
        raise ValueError('Use a separate output folder for the LG subset')
    sp.run(['bcftools', 'view', '-t', lgs, '-Oz', '-o', subset, vcf], check=True)
    vcf = subset
else:
    sys.exit('Expected cnmn or eurasia')

if groups.value_counts().to_dict() != expected:
    raise ValueError(f'Expected sample counts {expected}')
files = {name: out / f'{name}.txt' for name in expected}
for name, path in files.items():
    path.write_text(''.join(f'{s}\n' for s in groups[groups == name].index))

a, b = files.values()
cmd = ['vcftools', '--gzvcf', vcf]
sp.run(cmd + ['--weir-fst-pop', a, '--weir-fst-pop', b, '--fst-window-size', '100000',
              '--fst-window-step', '50000', '--out', out / 'fst'], check=True)
for name, path in files.items():
    sp.run(cmd + ['--keep', path, '--window-pi', '100000', '--window-pi-step', '50000',
                  '--out', out / name], check=True)
