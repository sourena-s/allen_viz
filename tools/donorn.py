# assets/siletti_donorn.json.gz: for every cells-window table, each unit's nuclei per Siletti donor, taken from
# the nuclei block of its <file>_bnorm.bin.gz (bnorm.py). The window uses it for the donor make-up of each row
# (tooltips) and to warn when a Diff.'s two sides come from different donors, without loading the large tables.
import gzip, json, struct, os
import numpy as np
A = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'assets') + '/'
DONORS = ['H19.30.002', 'H19.30.001', 'H18.30.002', 'H18.30.001']   # bnorm.py's donor order (see README_siletti.md)
out = {'donors': DONORS, 'files': {}}
for name in ['siletti_hipamy', 'siletti_custom', 'siletti_clusters', 'siletti_hpa', 'siletti_brain', 'siletti_ncx', 'siletti_ncxcl']:
    b = gzip.open(A + name + '.bin.gz').read(); n = struct.unpack('<I', b[8:12])[0]; h = json.loads(b[12:12 + n])
    U = len(h['clusters']) if name in ('siletti_clusters', 'siletti_hpa') else len(h['groups'])
    bb = gzip.open(A + name + '_bnorm.bin.gz').read(); D = struct.unpack('<I', bb[4:8])[0]
    N = np.frombuffer(bb, '<f4', count=U * D, offset=8).reshape(U, D)
    out['files']['assets/' + name] = np.rint(N).astype(int).tolist()
    print(name, U, 'units; nuclei per donor', N.sum(0).astype(int).tolist())
open(A + 'siletti_donorn.json.gz', 'wb').write(gzip.compress(json.dumps(out, separators=(',', ':')).encode(), 9))
print(os.path.getsize(A + 'siletti_donorn.json.gz'), 'bytes')
