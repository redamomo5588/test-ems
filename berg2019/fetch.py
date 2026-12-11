"""Berg, Delgado & Mata-Betancourt 2019, Proc. R. Soc. B 286:20191083, Dryad doi:10.5061/dryad.7g7ff0s.
Fetch only the small README .xlsx files (no videos) + licence; also try the Royal Society ESM.
Writes berg2019/out/: files, sha256, sheet dumps (csv), report.json."""
import json, hashlib, urllib.request, urllib.parse, os, io, csv, sys
OUT = 'berg2019/out'; os.makedirs(OUT, exist_ok=True)
H = {'User-Agent': 'Mozilla/5.0 (research fetch)', 'Accept': 'application/json'}
def get(u, raw=False):
    r = urllib.request.urlopen(urllib.request.Request(u, headers=H), timeout=120); b = r.read()
    return b if raw else json.loads(b)
rep = {'dataset': 'doi:10.5061/dryad.7g7ff0s', 'files': [], 'errors': []}
base = 'https://datadryad.org'
doi = urllib.parse.quote('doi:10.5061/dryad.7g7ff0s', safe='')
try:
    ds = get(f'{base}/api/v2/datasets/{doi}')
    rep['license'] = ds.get('license'); rep['title'] = ds.get('title')
    vers = get(base + ds['_links']['stash:versions']['href'])
    vl = vers['_embedded']['stash:versions']; v = vl[-1]
    rep['versions'] = [x['_links']['self']['href'] for x in vl]
    files = []; u = base + v['_links']['stash:files']['href']
    while u:
        pg = get(u); files += pg['_embedded']['stash:files']
        nx = pg.get('_links', {}).get('next', {}).get('href'); u = base + nx if nx else None
    rep['raw_files'] = files
    for f in files:
        e = {'path': f.get('path'), 'size': f.get('size')}
        if (f.get('size') or 0) < 5_000_000:
            fid = f['_links']['self']['href'].rstrip('/').split('/')[-1]
            for href in [f['_links'].get('stash:download', {}).get('href'), f'/api/v2/files/{fid}/download',
                         f'/stash/downloads/file_stream/{fid}', f'/downloads/file_stream/{fid}']:
                if not href: continue
                try:
                    b = get(base + href, raw=True)
                    if b[:2] != b'PK': e.setdefault('tries', []).append([href, 'not xlsx', len(b)]); continue
                    name = os.path.join(OUT, f['path'].replace('/', '_'))
                    open(name, 'wb').write(b); e['sha256'] = hashlib.sha256(b).hexdigest(); e['kept'] = href; break
                except Exception as ex2:
                    e.setdefault('tries', []).append([href, repr(ex2)])
        rep['files'].append(e)
except Exception as ex:
    rep['errors'].append('dryad: ' + repr(ex))
# dump every sheet of every xlsx to csv
try:
    import openpyxl
    for fn in sorted(os.listdir(OUT)):
        if fn.endswith('.xlsx'):
            wb = openpyxl.load_workbook(os.path.join(OUT, fn), data_only=True)
            for ws in wb.worksheets:
                p = os.path.join(OUT, f'{fn[:-5]}__{ws.title}.csv'.replace(' ', '_'))
                with open(p, 'w', newline='') as fh:
                    w = csv.writer(fh)
                    for row in ws.iter_rows(values_only=True): w.writerow(row)
except Exception as ex:
    rep['errors'].append('xlsx: ' + repr(ex))
# Royal Society ESM listing (may be blocked)
for u in ('https://royalsocietypublishing.org/doi/suppl/10.1098/rspb.2019.1083',):
    try:
        b = get(u, raw=True); open(os.path.join(OUT, 'rs_suppl_page.html'), 'wb').write(b[:2_000_000])
        rep['rs_suppl'] = len(b)
    except Exception as ex:
        rep['errors'].append('rs: ' + repr(ex))
json.dump(rep, open(os.path.join(OUT, 'report.json'), 'w'), indent=1)
print(json.dumps(rep, indent=1))
