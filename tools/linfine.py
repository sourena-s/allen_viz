# Finer storage of the linear means (counts per 10k) in the cells-window tables.
# The tables stored each gene's mean per unit as a byte of the gene's maximum (256 even steps), so small means
# were rounded to 0 or to a few steps. This pass recomputes the means exactly from the CELLxGENE Census
# (2025-01-30) and rewrites the linear block with a logarithmic byte code:
#   value = lmax * ((1 + K) ** (code / 255) - 1) / K,  K = 4096   (header "linCode": "log4096")
# so each step is about 3.3% of the value from 1/4096 of the gene's maximum up.
# Units are rebuilt from Siletti's own labels (supercluster per nucleus from the 31 "Supercluster:" datasets,
# cluster_id from their obs), and a file is rewritten only if every unit's nuclei count matches its header.
#   python linfine.py maps     -> sc_map.parquet, cl_map.parquet (31 supercluster .h5ad obs tables)
#   python linfine.py pass     -> lf_<file>_S.npy (sums), lf_<file>_N.npy (nuclei), resumable
#   python linfine.py write    -> checks the counts, rewrites assets/<file>.bin.gz
import sys, os, time, gzip, json, struct
import numpy as np, pandas as pd
A = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'assets') + '/'
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
URI = "s3://cellxgene-census-public-us-west-2/cell-census/2025-01-30/soma/"
FILES = ['siletti_hipamy', 'siletti_brain', 'siletti_ncx', 'siletti_clusters', 'siletti_ncxcl']
K = 4096
CODES = ["M1C", "A46", "A44-A45", "A14", "A13", "A32", "A24", "A25", "A23", "Ig", "Idg", "FI", "S1C", "A5-A7", "A40", "A43",
         "A1C", "STG", "MTG", "ITG", "A38", "Temporal area TF", "V1C", "V2", "A19"]

def datasets():
    import cellxgene_census
    with cellxgene_census.open_soma(uri=URI, context=cellxgene_census.get_default_soma_context(tiledb_config={"vfs.s3.region": "us-west-2", "vfs.s3.no_sign_request": "true"})) as c:
        d = c["census_info"]["datasets"].read().concat().to_pandas()
    return d[d.collection_name == 'Human Brain Cell Atlas v1.0']

def head(name):
    b = gzip.open(A + name + '.bin.gz').read(); n = struct.unpack('<I', b[8:12])[0]
    return b, n, json.loads(b[12:12 + n])

def maps():
    import s3fs, h5py
    fs = s3fs.S3FileSystem(anon=True, client_kwargs={"region_name": "us-west-2"})
    sup = datasets(); sup = sup[sup.dataset_title.str.startswith('Supercluster: ')]
    parts = []
    for _, r in sup.iterrows():
        with fs.open(f"cellxgene-census-public-us-west-2/cell-census/2025-01-30/h5ads/{r.dataset_id}.h5ad", 'rb', block_size=2 ** 22) as f, h5py.File(f, 'r') as h:
            o = h['obs']; j = o['observation_joinid'][:]; g = o['cluster_id']
            cl = g['categories'][:][g['codes'][:]] if isinstance(g, h5py.Group) else g[:]
            parts.append(pd.DataFrame({'observation_joinid': [x.decode() if isinstance(x, bytes) else x for x in j],
                                       'sc': r.dataset_title.replace('Supercluster: ', ''), 'cluster': cl.astype(int)}))
        print(r.dataset_title, len(j), flush=True)
    m = pd.concat(parts); m[['observation_joinid', 'sc']].to_parquet('sc_map.parquet'); m[['observation_joinid', 'cluster']].to_parquet('cl_map.parquet')

def run_pass():
    import cellxgene_census, tiledbsoma as soma
    from scdefs import ORDER
    from wb_defs import REGIONS
    dis = [o[0] for o in ORDER]; reg_of = {p: i for i, (_, ps) in enumerate(REGIONS) for p in ps}
    F = {}
    for name in FILES:
        _, _, h = head(name); F[name] = h
        h['U'] = len(h['clusters']) if name == 'siletti_clusters' else len(h['clId']) if name == 'siletti_ncxcl' else len(h['groups'])
    key = {name: {(d, c): u for u, (d, c, _) in enumerate(F[name]['groups'])} for name in ('siletti_hipamy', 'siletti_brain', 'siletti_ncx')}
    scx = {name: {s: i for i, s in enumerate(F[name]['superclusters'])} for name in ('siletti_hipamy', 'siletti_brain', 'siletti_ncx')}
    cl_clusters = {c['id']: u for u, c in enumerate(F['siletti_clusters']['clusters'])}
    cl_ncxcl = {c: u for u, c in enumerate(F['siletti_ncxcl']['clId'])}
    sc = pd.read_parquet('sc_map.parquet').set_index('observation_joinid').sc
    cl = pd.read_parquet('cl_map.parquet').set_index('observation_joinid').cluster
    c = cellxgene_census.open_soma(uri=URI, context=cellxgene_census.get_default_soma_context(tiledb_config={"vfs.s3.region": "us-west-2", "vfs.s3.no_sign_request": "true", "soma.init_buffer_bytes": 64 * 1024 ** 2}))
    exp = c["census_data"]["homo_sapiens"]
    var = exp.ms["RNA"].var.read(column_names=["soma_joinid", "feature_name"]).concat().to_pandas()
    G = int(var.soma_joinid.max()) + 1; jid = var.drop_duplicates('feature_name').set_index('feature_name').soma_joinid
    for name in FILES:
        h = F[name]; gcol = jid.reindex(h['genes']).to_numpy(); ok = ~np.isnan(gcol.astype(float))
        h['gm'] = np.full(G, -1, np.int64); h['gm'][gcol[ok].astype(np.int64)] = np.flatnonzero(ok); h['Gf'] = len(h['genes'])
        h['S'] = np.zeros(h['U'] * h['Gf']); h['N'] = np.zeros(h['U'])
    done = set(open('lf_done.txt').read().split()) if os.path.exists('lf_done.txt') else set()
    if done:
        for name in FILES: F[name]['S'] = np.load(f'lf_{name}_S.npy'); F[name]['N'] = np.load(f'lf_{name}_N.npy')
    def save():
        for name in FILES: np.save(f'lf_{name}_S.npy', F[name]['S']); np.save(f'lf_{name}_N.npy', F[name]['N'])
        open('lf_done.txt', 'w').write('\n'.join(sorted(done)))
    ds = datasets(); ds = ds[ds.dataset_title.str.startswith('Dissection: ')]
    t0 = time.time()
    for _, row in ds.iterrows():
        if row.dataset_id in done: continue
        t = row.dataset_title.replace('Dissection: ', '')
        with exp.axis_query("RNA", obs_query=soma.AxisQuery(value_filter=f"dataset_id == '{row.dataset_id}'")) as q:
            obs = q.obs(column_names=["soma_joinid", "observation_joinid", "raw_sum"]).concat().to_pandas()
            s = obs.observation_joinid.map(sc).values; cid = obs.observation_joinid.map(cl).values
            m = {}
            if t in dis:
                d = dis.index(t)
                m['siletti_hipamy'] = np.array([key['siletti_hipamy'].get((d, scx['siletti_hipamy'].get(x, -9)), -1) for x in s])
                m['siletti_clusters'] = np.array([cl_clusters.get(int(x), -1) if x == x else -1 for x in cid])
            r = reg_of.get(t.split(' - ')[0])
            if r is not None: m['siletti_brain'] = np.array([key['siletti_brain'].get((r, scx['siletti_brain'].get(x, -9)), -1) for x in s])
            if t.startswith('Cerebral cortex (Cx)') and t.split(' - ')[-1] in CODES:
                a = CODES.index(t.split(' - ')[-1])
                m['siletti_ncx'] = np.array([key['siletti_ncx'].get((a, scx['siletti_ncx'].get(x, -9)), -1) for x in s])
                m['siletti_ncxcl'] = np.array([cl_ncxcl.get(int(x), -1) if x == x else -1 for x in cid])
            base = int(obs.soma_joinid.min()); span = int(obs.soma_joinid.max()) - base + 1
            size = np.ones(span); size[obs.soma_joinid.values - base] = obs.raw_sum.values
            UA = {}
            for name, u in m.items():
                arr = np.full(span, -1, np.int64); arr[obs.soma_joinid.values - base] = u; UA[name] = arr
                F[name]['N'] += np.bincount(u[u >= 0], minlength=F[name]['U'])
            if UA:
                for tbl in q.X("raw").tables():
                    ci = tbl["soma_dim_0"].to_numpy() - base; gj = tbl["soma_dim_1"].to_numpy(); cp = tbl["soma_data"].to_numpy() / size[ci] * 1e4
                    for name, arr in UA.items():
                        h = F[name]; g = arr[ci]; gf = h['gm'][gj]; ok = (g >= 0) & (gf >= 0)
                        h['S'] += np.bincount(g[ok] * h['Gf'] + gf[ok], weights=cp[ok], minlength=h['U'] * h['Gf'])
        done.add(row.dataset_id)
        if len(done) % 5 == 0: save()
        print(len(done), '/', len(ds), t[:70], len(obs), f'{time.time() - t0:.0f}s', flush=True)
    save(); print('pass done', flush=True)

def write():
    for name in FILES:
        b, n, h = head(name)
        U = len(h['clusters']) if name == 'siletti_clusters' else len(h['clId']) if name == 'siletti_ncxcl' else len(h['groups'])
        G = len(h['genes'])
        nh = np.array([c['n'] for c in h['clusters']]) if name == 'siletti_clusters' else np.array(h['n']) if name == 'siletti_ncxcl' and 'n' in h else np.array([g[2] for g in h['groups']]) if 'groups' in h else None
        N = np.load(f'lf_{name}_N.npy'); S = np.load(f'lf_{name}_S.npy').reshape(U, G)
        if nh is not None and not np.array_equal(N.astype(np.int64), nh.astype(np.int64)):
            bad = np.flatnonzero(N.astype(np.int64) != nh.astype(np.int64))
            print(name, f'NOT rewritten: nuclei differ in {len(bad)} of {U} units, e.g.', [(int(i), int(N[i]), int(nh[i])) for i in bad[:5]]); continue
        mean = (S / np.maximum(N, 1)[:, None]).T   # G x U
        st = ((12 + n + 7) // 8) * 8
        old = np.frombuffer(b, np.uint8, G * U, st + G * U * 2).reshape(G, U) / 255.0 * np.array(h['lmax'])[:, None]
        lmax = mean.max(1); lmax[lmax == 0] = 1
        code = np.round(255 * np.log1p(np.clip(mean / lmax[:, None], 0, 1) * K) / np.log1p(K)).astype(np.uint8)
        dec = lmax[:, None] * np.expm1(code / 255 * np.log1p(K)) / K
        hi = mean > lmax[:, None] / 1000
        print(name, f'max |old - exact| / exact over means > 1/1000 of the max: median {np.median(np.abs(old - mean)[hi] / mean[hi]):.3f}; new coding: median {np.median(np.abs(dec - mean)[hi] / mean[hi]):.4f}, max {np.max(np.abs(dec - mean)[hi] / mean[hi]):.4f}; stored 0 before: {100 * ((old == 0) & (mean > 0)).mean():.1f}% of cells, now {100 * ((code == 0) & (mean > 0)).mean():.1f}%')
        h['lmax'] = [float(f'{x:.6g}') for x in lmax]; h['linCode'] = f'log{K}'
        hb = json.dumps(h, separators=(',', ':')).encode(); st2 = ((12 + len(hb) + 7) // 8) * 8
        out = b[:8] + struct.pack('<I', len(hb)) + hb + b'\0' * (st2 - 12 - len(hb)) + b[st:st + G * U * 2] + code.tobytes() + b[st + G * U * 3:]
        open(A + name + '.bin.gz', 'wb').write(gzip.compress(out, 9))
        print(name, 'rewritten', flush=True)

{'maps': maps, 'pass': run_pass, 'write': write}[sys.argv[1]]()
