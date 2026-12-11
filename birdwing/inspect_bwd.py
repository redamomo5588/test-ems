"""Inspect BirdWingData v2.1 files on the runner (licence not stated in the figshare API): write headers, row counts,
species counts and column summaries only. No data rows are committed."""
import json, urllib.request, io, csv
def get(u):
    with urllib.request.urlopen(urllib.request.Request(u, headers={'User-Agent': 'bwd-inspect/1.0'}), timeout=300) as r:
        return r.read()
a = json.loads(get('https://api.figshare.com/v2/articles/23537892/versions/2'))
out = dict(title=a.get('title'), license=a.get('license'), custom_fields=a.get('custom_fields'), description=a.get('description', '')[:3000], files={})
for f in a['files']:
    n = f['name']
    if n.endswith('.txt'):
        out['files'][n] = dict(text=get(f['download_url']).decode('utf-8', 'replace')[:4000]); continue
    if not n.endswith('.csv'):
        continue
    t = get(f['download_url']).decode('utf-8-sig', 'replace')
    rows = list(csv.reader(io.StringIO(t)))
    hdr = rows[0] if rows else []
    d = dict(header=hdr, n_rows=len(rows) - 1)
    for key in ('Species', 'species', 'ScientificName', 'Scientific_name'):
        if key in hdr:
            i = hdr.index(key); d['n_species'] = len({r[i] for r in rows[1:] if len(r) > i}); break
    d['wingbeat_like_columns'] = [h for h in hdr if any(k in h.lower() for k in ('beat', 'freq', 'flap', 'hz'))]
    out['files'][n] = d
json.dump(out, open('birdwing/bwd_inspect.json', 'w'), indent=1)
print(json.dumps({k: (v.get('n_rows'), v.get('wingbeat_like_columns')) for k, v in out['files'].items() if isinstance(v, dict) and 'header' in v}, indent=1))
