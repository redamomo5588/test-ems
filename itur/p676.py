"""ITU-R P.676 gaseous specific attenuation at the radar LO centres, standard atmosphere (ITU-R P.835 mean annual reference:
15 C, 1013.25 hPa, 7.5 g/m3), sea level, horizontal path. Annex 1 (line-by-line, 'exact') and Annex 2 (approximate) where
itur provides them. Two-way loss at the G0 coverage ends. Output: itur/out/p676.json + stdout."""
import json, os, platform
import itur
from itur.models import itu676

F = [9.57, 9.76, 9.94, 10.13, 10.0, 10.15]          # GHz: LO centres A7, 10.0, band centre 10.15
P, T_C, RHO = 1013.25, 15.0, 7.5                     # hPa, C, g/m3
T_K = T_C + 273.15
R_M = [1105.58062, 2520.37144, 4239.11896, 21915.52668, 23838.42032, 33373.81886]
out = dict(itur_version=itur.__version__, python=platform.python_version(), P_hPa=P, T_K=T_K, rho_gm3=RHO,
           run_id=os.environ.get('GITHUB_RUN_ID'), functions=[n for n in dir(itu676) if not n.startswith('_')], rows=[])
try:
    out['p676_version'] = itu676.get_version()
except Exception as e:
    out['p676_version'] = 'get_version failed: %r' % e


def val(q):
    return float(getattr(q, 'value', q))


for f in F:
    row = dict(f_GHz=f)
    for name in ('gamma0_exact', 'gammaw_exact', 'gamma0_approx', 'gammaw_approx', 'gamma_exact'):
        fn = getattr(itu676, name, None)
        if fn is None:
            continue
        try:
            row[name + '_dB_per_km'] = val(fn(f, P, RHO, T_K))
        except Exception as e:
            row[name + '_error'] = repr(e)[:200]
    if 'gamma0_exact_dB_per_km' in row and 'gammaw_exact_dB_per_km' in row:
        g = row['gamma0_exact_dB_per_km'] + row['gammaw_exact_dB_per_km']
        row['gamma_total_exact_dB_per_km'] = g
        row['two_way_loss_dB'] = {('%.5f' % r): 2 * g * r / 1000.0 for r in R_M}
    if 'gamma0_approx_dB_per_km' in row and 'gammaw_approx_dB_per_km' in row:
        row['gamma_total_approx_dB_per_km'] = row['gamma0_approx_dB_per_km'] + row['gammaw_approx_dB_per_km']
    out['rows'].append(row)
os.makedirs('itur/out', exist_ok=True)
json.dump(out, open('itur/out/p676.json', 'w'), indent=1)
print(json.dumps(out, indent=1))
