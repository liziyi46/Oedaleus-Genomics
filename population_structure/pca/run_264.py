import hashlib, sys, subprocess as sp
from pathlib import Path
import numpy as np

v = sys.argv[1] if len(sys.argv) > 1 else 'choose/all.snp.vcf.gz'
out = Path('.')
raw = sp.check_output(['bcftools', 'view', '-h', v], text=True).splitlines()[-1].split('\t')[9:]
ids = [Path(x).name.split('.bam')[0] for x in raw]
key = hashlib.sha256(('\n'.join(sorted(ids)) + '\n').encode()).hexdigest()
if len(ids) != 264 or key != '688c967db815cc67c1e34d0cf78545fa05d3ce09cacea654cd1808f146fe2467':
    sys.exit('sample IDs differ from the archived 264')
gbs = np.array([not x.endswith('.bam') for x in raw])
if gbs.sum() != 77:
    sys.exit('check source labels')

used = 0
K = np.zeros((264, 264))
calls = np.zeros(264, dtype=np.int64)
gt = {b'./.': 3, b'0/0': 0, b'0/1': 1, b'1/0': 1, b'1/1': 2, b'0/.': 3, b'1/.': 3, b'./0': 3, b'./1': 3, b'.': 3}

cmd = ['bcftools', 'query', '-i', 'N_ALT=1 && TYPE="snp"', '-f', '[%GT\\t]\\n', v]
proc = sp.Popen(cmd, stdout=sp.PIPE)
for lines in iter(lambda: proc.stdout.readlines(8 << 20), []):
    b = b''.join(lines).replace(b'|', b'/')
    for token in sorted(gt, key=len, reverse=True):
        b = b.replace(token + b'\t', bytes([gt[token]]))
    if len(b) != 265 * len(lines):
        sys.exit('check GT ploidy or format')
    a = np.frombuffer(b, 'u1').reshape(-1, 265)
    if (a[:, -1] != 10).any() or a[:, :-1].max() > 3:
        sys.exit('invalid GT')
    X = a[:, :-1].astype(float)
    ok = X != 3
    X[~ok] = 0
    n = ok.sum(1)
    p = X.sum(1) / (2 * n.clip(min=1))
    variable = (p > 0) & (p < 1)
    keep = variable & ((X == 1).sum(1) < n)
    calls += ok[keep].sum(0)
    X, p, ok = (X[keep], p[keep, None], ok[keep])
    X -= 2 * p
    X[~ok] = 0
    X /= np.sqrt(2 * p * (1 - p))
    K += X.T @ X
    used += len(X)
if proc.wait() != 0:
    sys.exit('bcftools failed')
if calls.min() == 0:
    sys.exit('no informative calls for ' + str(np.array(ids)[calls == 0]))

w, U = np.linalg.eigh(K)
w = np.maximum(w[::-1], 0)
if w[1] <= w[0] * 1e-12:
    sys.exit('rank < 2')
pct = 100 * w / w.sum()
pc = U[:, ::-1][:, :2] * np.sqrt(w[:2])

np.savetxt(out / 'variance264.tsv', np.c_[np.arange(1, 265), w, pct], delimiter='\t', header='PC\tSS\tpercent', comments='', fmt=['%d', '%.12g', '%.12g'])
with open(out / 'scores264.tsv', 'w') as f:
    print('ID', 'Source', 'PC1', 'PC2', 'Missing', sep='\t', file=f)
    for i, x in enumerate(ids):
        print(x, 'GBS' if gbs[i] else 'hyRAD', *pc[i], 1 - calls[i] / used, sep='\t', file=f)
(out / 'sites264.tsv').write_text(f'informative_snps\n{used}\n')
