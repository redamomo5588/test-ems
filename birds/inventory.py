"""Bird radar datasets: download on the runner, verify checksums, inventory every file, auto-statistics.
Only a small JSON summary is committed (GitHub free storage). Raw data stays on the runner and is discarded.
Sources: Zenodo 10899141 (Giuntini 2024, BirdScan MR1, CC BY 4.0), Zenodo 4937957 and Dryad 10.5061/dryad.45gb4
(Urmy & Warren, terns, marine radar)."""
import json, os, sys, hashlib, re, time, urllib.request, urllib.parse, zipfile, tarfile, traceback
import numpy as np
import pandas as pd

W = '/tmp/birds'; os.makedirs(W, exist_ok=True)
MAX_FILE = 4.0e9
OUT = dict(run_id=os.environ.get('GITHUB_RUN_ID'), sources=[], files=[], errors=[])
KEY = re.compile(r'rcs|cross|wing|wbf|flap|beat|freq|speed|vel|class|species|alt|height|size|diam|sigma|dbsm|amp|band|ghz|mhz', re.I)


def get(url, dst=None, tries=4):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers={'User-Agent': 'birds-inventory/1.0'})
            with urllib.request.urlopen(req, timeout=600) as r:
                if dst is None:
                    return r.read()
                h = hashlib.md5()
                with open(dst, 'wb') as f:
                    while True:
                        b = r.read(1 << 20)
                        if not b:
                            break
                        f.write(b); h.update(b)
                return h.hexdigest()
        except Exception as e:
            if k == tries - 1:
                raise
            time.sleep(10 * (k + 1))


def stats_df(df, name):
    d = dict(table=name, rows=int(len(df)), columns=[])
    for c in df.columns:
        s = df[c]; e = dict(name=str(c), dtype=str(s.dtype), n_null=int(s.isna().sum()))
        if pd.api.types.is_numeric_dtype(s) and not pd.api.types.is_bool_dtype(s):
            v = pd.to_numeric(s, errors='coerce').dropna().to_numpy(dtype=float)
            if v.size:
                q = np.quantile(v, [0, .01, .05, .25, .5, .75, .95, .99, 1])
                e.update(n=int(v.size), mean=float(v.mean()), std=float(v.std()), q=[float(x) for x in q])
                if KEY.search(str(c)) and v.size > 20:
                    h, edges = np.histogram(v, bins=50)
                    e['hist'] = dict(counts=h.tolist(), edges=[float(x) for x in edges])
        else:
            vc = s.astype(str).value_counts()
            e.update(n_unique=int(vc.size), top=[[str(k), int(n)] for k, n in vc.head(25).items()])
        d['columns'].append(e)
    # grouped stats: numeric key columns by any categorical column that looks like a class
    cats = [c for c in df.columns if re.search(r'class|species|type|label|group', str(c), re.I) and df[c].nunique() <= 40]
    nums = [c for c in df.columns if KEY.search(str(c)) and pd.api.types.is_numeric_dtype(df[c]) and not pd.api.types.is_bool_dtype(df[c])]
    d['grouped'] = []
    for g in cats[:3]:
        for c in nums[:12]:
            try:
                t = df.groupby(g)[c].quantile([.05, .25, .5, .75, .95]).unstack()
                d['grouped'].append(dict(by=str(g), col=str(c), table={str(k): [float(x) for x in row] for k, row in t.iterrows()},
                                         n={str(k): int(v) for k, v in df.groupby(g)[c].count().items()}))
            except Exception as ex:
                d['grouped'].append(dict(by=str(g), col=str(c), error=repr(ex)[:150]))
    return d


def inspect(path):
    e = dict(path=os.path.relpath(path, W), bytes=os.path.getsize(path))
    low = path.lower()
    try:
        if low.endswith('.rds') or low.endswith('.rdata') or low.endswith('.rda'):
            import pyreadr
            res = pyreadr.read_r(path)
            e['tables'] = [stats_df(df, str(k)) for k, df in res.items() if isinstance(df, pd.DataFrame)]
        elif low.endswith(('.csv', '.txt', '.tsv')) and e['bytes'] < 2e9:
            sep = '\t' if low.endswith('.tsv') else None
            df = pd.read_csv(path, sep=sep, engine='python', nrows=5_000_000) if sep is None else pd.read_csv(path, sep=sep)
            e['tables'] = [stats_df(df, os.path.basename(path))]
        elif low.endswith(('.parquet',)):
            e['tables'] = [stats_df(pd.read_parquet(path), os.path.basename(path))]
        elif low.endswith(('.h5', '.hdf5', '.he5')):
            import h5py
            items = []
            with h5py.File(path, 'r') as f:
                def v(n, o):
                    if isinstance(o, h5py.Dataset) and len(items) < 300:
                        items.append(dict(name=n, shape=list(o.shape), dtype=str(o.dtype), attrs={k: str(o.attrs[k])[:200] for k in list(o.attrs)[:20]}))
                f.visititems(v)
                e['root_attrs'] = {k: str(f.attrs[k])[:300] for k in list(f.attrs)[:50]}
            e['datasets'] = items
        elif low.endswith(('.nc', '.nc4', '.cdf')):
            import netCDF4
            with netCDF4.Dataset(path) as ds:
                e['global_attrs'] = {k: str(ds.getncattr(k))[:300] for k in ds.ncattrs()[:50]}
                e['variables'] = [dict(name=k, shape=list(vv.shape), dtype=str(vv.dtype), attrs={a: str(vv.getncattr(a))[:200] for a in vv.ncattrs()[:15]}) for k, vv in list(ds.variables.items())[:300]]
        elif low.endswith('.mat'):
            import scipy.io
            try:
                m = scipy.io.loadmat(path, squeeze_me=True, struct_as_record=False)
                e['variables'] = [dict(name=k, type=type(vv).__name__, shape=list(getattr(vv, 'shape', ()))) for k, vv in m.items() if not k.startswith('__')][:300]
            except NotImplementedError:
                import h5py
                items = []
                with h5py.File(path, 'r') as f:
                    f.visititems(lambda n, o: items.append(dict(name=n, shape=list(o.shape), dtype=str(o.dtype))) if isinstance(o, h5py.Dataset) and len(items) < 300 else None)
                e['variables'] = items
        elif low.endswith(('.md', '.pdf', '.json', '.xml', '.r', '.py', '.m', '.yml', '.yaml', '.ipynb')):
            if low.endswith(('.md', '.txt', '.json', '.xml', '.r', '.py', '.m', '.yml', '.yaml')) and e['bytes'] < 200_000:
                e['head'] = open(path, errors='replace').read(3000)
        else:
            e['note'] = 'not parsed'
    except Exception as ex:
        e['error'] = repr(ex)[:300]
    return e


def unpack(path):
    out = []
    try:
        if zipfile.is_zipfile(path):
            d = path + '_x'; zipfile.ZipFile(path).extractall(d); out.append(d)
        elif tarfile.is_tarfile(path):
            d = path + '_x'; tarfile.open(path).extractall(d, filter='data'); out.append(d)
    except Exception as ex:
        OUT['errors'].append(dict(unpack=os.path.basename(path), error=repr(ex)[:200]))
    return out


def walk_and_inspect(root):
    for dp, dn, fn in os.walk(root):
        for f in fn:
            p = os.path.join(dp, f)
            if zipfile.is_zipfile(p) or (tarfile.is_tarfile(p) and not p.endswith(('.rds',))):
                for d in unpack(p):
                    walk_and_inspect(d)
                continue
            OUT['files'].append(inspect(p))


def zenodo(rec):
    src = dict(kind='zenodo', record=rec)
    try:
        meta = json.loads(get('https://zenodo.org/api/records/%s' % rec))
        md = meta.get('metadata', {})
        src.update(title=md.get('title'), doi=meta.get('doi'), license=(md.get('license') or {}).get('id'), access=md.get('access_right'),
                   description=re.sub('<[^>]+>', ' ', md.get('description') or '')[:3000], keywords=md.get('keywords'))
        files = meta.get('files', [])
        src['files'] = [dict(key=f['key'], size=f['size'], checksum=f.get('checksum')) for f in files]
        d = os.path.join(W, 'zenodo_%s' % rec); os.makedirs(d, exist_ok=True)
        for f in files:
            if f['size'] > MAX_FILE:
                src.setdefault('skipped', []).append(f['key']); continue
            dst = os.path.join(d, f['key'])
            md5 = get(f['links']['self'], dst)
            ok = f.get('checksum', '').endswith(md5)
            src.setdefault('md5_ok', {})[f['key']] = ok
        walk_and_inspect(d)
    except Exception as ex:
        src['error'] = repr(ex)[:400]; traceback.print_exc()
    OUT['sources'].append(src)


def dryad(doi):
    src = dict(kind='dryad', doi=doi)
    try:
        base = 'https://datadryad.org'
        ds = json.loads(get(base + '/api/v2/datasets/' + urllib.parse.quote('doi:' + doi, safe='')))
        src.update(title=ds.get('title'), license=ds.get('license'), abstract=re.sub('<[^>]+>', ' ', ds.get('abstract') or '')[:3000],
                   methods=re.sub('<[^>]+>', ' ', ds.get('methods') or '')[:3000])
        vers = json.loads(get(base + ds['_links']['stash:versions']['href']))
        vlist = vers['_embedded']['stash:versions']
        v = vlist[-1]
        fl = json.loads(get(base + v['_links']['stash:files']['href']))
        files = fl['_embedded']['stash:files']
        src['files'] = [dict(path=f.get('path'), size=f.get('size'), digest=f.get('digest'), digestType=f.get('digestType')) for f in files]
        d = os.path.join(W, 'dryad_' + doi.split('/')[-1]); os.makedirs(d, exist_ok=True)
        for f in files:
            if (f.get('size') or 0) > MAX_FILE:
                src.setdefault('skipped', []).append(f.get('path')); continue
            dst = os.path.join(d, os.path.basename(f['path']))
            md5 = get(base + f['_links']['stash:download']['href'], dst)
            if (f.get('digestType') or '').lower() == 'md5':
                src.setdefault('md5_ok', {})[f['path']] = (md5 == f.get('digest'))
        walk_and_inspect(d)
    except Exception as ex:
        src['error'] = repr(ex)[:400]; traceback.print_exc()
    OUT['sources'].append(src)


zenodo('10899141')
zenodo('4937957')
dryad('10.5061/dryad.45gb4')
os.makedirs('birds/out', exist_ok=True)
s = json.dumps(OUT, indent=1, default=str)
open('birds/out/inventory.json', 'w').write(s)
print('summary bytes', len(s))
for src in OUT['sources']:
    print(src.get('kind'), src.get('record', src.get('doi')), src.get('title'), src.get('license'), 'files', len(src.get('files', [])), 'error', src.get('error'))
