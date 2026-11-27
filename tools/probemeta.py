# assets/probe_meta.tsv.gz: per Allen microarray probe, what the viewer needs to judge it.
#   detected   in how many of the six donors the probe is called present (Allen PACall) in at least half the
#              samples of some structure with 3+ samples (0 = never above background: "not detected")
#   stability  differential stability x 100: mean Pearson r, over the 15 donor pairs, of the probe's regional
#              profile (mean within-donor z per structure, over the structures sampled in all six donors)
#   status     "=" Allen's gene kept; "+" Allen gives no gene and the re-annotation does; ">" the re-annotation
#              moves the probe to another gene (by Entrez id); "?" Allen's gene kept but the probe could not be
#              mapped to one gene on re-annotation
#   symbol, entrez   the re-annotated gene for "+" and ">" rows
# Re-annotation: Arnatkeviciute, Fulcher & Fornito (2019) NeuroImage 189:353-367, as shipped with abagen
# (abagen/data/reannotated.csv.gz).
#   python probemeta.py <cache dir> <reannotated.csv.gz> <donor zips...>
# The cache dir keeps each donor's matrices as .npy so later runs skip the CSV parsing.
import sys, os, io, csv, gzip, zipfile, itertools, collections, re
import numpy as np
cache, reann, zips = sys.argv[1], sys.argv[2], sys.argv[3:]
os.makedirs(cache, exist_ok=True)
strip = lambda n: n.replace(', left', '').replace(', right', '')
def matrix(z, name, f, dtype):
    if not os.path.exists(f + '.npy'):
        ids, rows = [], []
        with z.open(name) as fh:
            for line in io.TextIOWrapper(fh, 'utf-8'):
                p = line.rstrip('\n').split(',')
                if len(p) > 2: ids.append(int(p[0])); rows.append(np.array(p[1:], dtype=dtype))
        np.save(f, np.vstack(rows)); np.save(f + '_ids', np.array(ids))
    return np.load(f + '.npy'), np.load(f + '_ids.npy')
det, prof, names, ids, probes = [], [], [], None, None
for zp in zips:
    tag = re.sub(r'\D', '', os.path.basename(zp))[-4:]
    z = zipfile.ZipFile(zp)
    X, ids = matrix(z, 'MicroarrayExpression.csv', os.path.join(cache, 'x' + tag), np.float32)
    PA, _ = matrix(z, 'PACall.csv', os.path.join(cache, 'pa' + tag), np.uint8)
    if probes is None: probes = {int(r['probe_id']): r for r in csv.DictReader(io.TextIOWrapper(z.open('Probes.csv'), 'utf-8'))}
    ann = list(csv.DictReader(io.TextIOWrapper(z.open('SampleAnnot.csv'), 'utf-8')))
    name = np.array([strip(a['structure_name']) for a in ann]); names.append(name)
    best = np.zeros(len(ids))
    for s, c in collections.Counter(name).items():
        if c >= 3: best = np.maximum(best, PA[:, name == s].mean(1))
    det.append(best >= 0.5)
    prof.append(((X - X.mean(1, keepdims=True)) / X.std(1, keepdims=True), name)); del X, PA
common = sorted(set.intersection(*(set(n) for n in names)))
P = []
for Z, name in prof:
    M = np.stack([Z[:, name == s].mean(1) for s in common], 1); M -= M.mean(1, keepdims=True)
    P.append(M / (np.sqrt((M ** 2).sum(1, keepdims=True)) + 1e-12))
pairs = list(itertools.combinations(range(len(P)), 2))
DS = sum((P[a] * P[b]).sum(1) for a, b in pairs) / len(pairs)
k = np.sum(det, 0)
RE = {r['probe_name']: r for r in csv.DictReader(gzip.open(reann, 'rt'))}
def eid(s):
    try: return str(int(float(s)))
    except (ValueError, OverflowError, TypeError): return ''
unnamed = lambda s: bool(re.match(r'^(A_\d+_P\d+|CUST_\d+_PI\d+)$', s)) or s in ('na', '')
cnt = collections.Counter()
out = io.StringIO()
out.write('# Allen probes: detected donors (0-6), differential stability x100, re-annotation status (= + > ?), symbol, entrez. See tools/probemeta.py\n')
for i, pid in enumerate(ids):
    p = probes[int(pid)]; r = RE.get(p['probe_name'])
    if unnamed(p['gene_symbol']): st = '+' if r else '='
    elif r is None: st = '?'
    else: st = '>' if eid(p['entrez_id']) and eid(r['entrez_id']) and eid(p['entrez_id']) != eid(r['entrez_id']) else '='
    cnt[st] += 1
    extra = f"\t{r['gene_symbol']}\t{eid(r['entrez_id'])}" if st in '+>' else ''
    out.write(f'{pid}\t{k[i]}\t{round(100 * DS[i])}\t{st}{extra}\n')
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'assets', 'probe_meta.tsv.gz'), 'wb').write(gzip.compress(out.getvalue().encode(), 9))
print(len(ids), 'probes;', len(common), 'structures in all donors; detected donors', dict(sorted(collections.Counter(k.tolist()).items())), '; status', dict(cnt))
