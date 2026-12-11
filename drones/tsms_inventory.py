"""TSMS-Drone (Han & Jung 2026, Sci. Data 13:407; figshare+ 10.25452/figshare.plus.30027313): list files, sizes, licence.
Inventory only, nothing downloaded except the article record."""
import json, urllib.request
def get(u):
    with urllib.request.urlopen(urllib.request.Request(u, headers={'User-Agent': 'tsms-inv/1.0'}), timeout=120) as r:
        return r.read()
out = {}
for url in ('https://api.figshare.com/v2/articles/30027313',):
    try:
        a = json.loads(get(url))
        files = a.get('files', [])
        if len(files) >= 10:   # paginate if needed
            files = []
            for p in range(1, 50):
                b = json.loads(get(url + '/files?page=%d&page_size=1000' % p))
                if not b: break
                files += b
        out = dict(title=a.get('title'), doi=a.get('doi'), license=a.get('license'), n_files=len(files),
                   total_bytes=sum(f['size'] for f in files), files=[dict(name=f['name'], size=f['size']) for f in files][:500],
                   description=a.get('description', '')[:4000])
    except Exception as ex:
        out = dict(error=repr(ex)[:400])
json.dump(out, open('drones/tsms_inventory.json', 'w'), indent=1)
print(out.get('title'), out.get('license'), out.get('n_files'), out.get('total_bytes'), out.get('error'))
