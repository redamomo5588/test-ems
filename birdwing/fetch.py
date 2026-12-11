"""Fetch open wing-morphology datasets from figshare (API), record licence / size / md5, keep files only if the licence is
CC BY / CC0 and the file is small. Targets: BirdWingData v2 (Shiomi et al. 2025; 10.6084/m9.figshare.23537892.v2),
Fox, Brunton & Shephard 2026 appendix (10.6084/m9.figshare.32089083), Reznikov et al. 2025 supplementary collection
(10.6084/m9.figshare.c.8044373)."""
import json, os, hashlib, urllib.request
OUT = 'birdwing/data'; os.makedirs(OUT, exist_ok=True)
KEEP_MAX = 25e6
rep = []
# licence confirmed outside the figshare API (record page), evidence URL kept in the report
LIC_OVERRIDE = {32089083: ('CC BY 4.0', 'https://researchportal.murdoch.edu.au/esploro/outputs/dataset/Avian-wingspan-database-empirical-and-predicted/991005878748907891')}


def get(url):
    req = urllib.request.Request(url, headers={'User-Agent': 'birdwing-fetch/1.0'})
    with urllib.request.urlopen(req, timeout=300) as r:
        return r.read()


def article(aid, version=None, tag=''):
    url = 'https://api.figshare.com/v2/articles/%s' % aid + ('/versions/%s' % version if version else '')
    a = json.loads(get(url))
    lic = (a.get('license') or {}).get('name')
    if not lic:                                    # version endpoint may omit the licence: read the article record
        b = json.loads(get('https://api.figshare.com/v2/articles/%s' % aid))
        lic = (b.get('license') or {}).get('name'); a.setdefault('doi', b.get('doi'))
    lic_src = 'figshare API'
    if not lic and aid in LIC_OVERRIDE:
        lic, lic_src = LIC_OVERRIDE[aid]
    e = dict(tag=tag, id=aid, version=version, title=a.get('title'), doi=a.get('doi'), license=lic, license_source=lic_src, files=[])
    ok_lic = bool(lic) and (lic.startswith('CC BY') or lic.startswith('CC0'))
    for f in a.get('files', []):
        d = dict(name=f['name'], size=f['size'], md5_figshare=f.get('computed_md5') or f.get('supplied_md5'))
        try:
            b = get(f['download_url']); d['md5'] = hashlib.md5(b).hexdigest(); d['md5_ok'] = (d['md5'] == d['md5_figshare'])
            if ok_lic and len(b) <= KEEP_MAX:
                p = os.path.join(OUT, '%s_%s' % (tag, f['name'])); open(p, 'wb').write(b); d['kept'] = p
                d['sha256'] = hashlib.sha256(b).hexdigest()
            else:
                d['kept'] = None; d['why_not_kept'] = 'licence' if not ok_lic else 'size'
        except Exception as ex:
            d['error'] = repr(ex)[:300]
        e['files'].append(d)
    rep.append(e)


for aid, ver, tag in ((23537892, 2, 'birdwingdata'), (32089083, None, 'fox2026')):
    try:
        article(aid, ver, tag)
    except Exception as ex:
        rep.append(dict(tag=tag, id=aid, error=repr(ex)[:300]))
try:
    for a in json.loads(get('https://api.figshare.com/v2/collections/8044373/articles?page_size=100')):
        article(a['id'], None, 'reznikov_' + str(a['id']))
except Exception as ex:
    rep.append(dict(tag='reznikov_collection', error=repr(ex)[:300]))
json.dump(rep, open('birdwing/fetch_report.json', 'w'), indent=1)
print(json.dumps(rep, indent=1)[:6000])
