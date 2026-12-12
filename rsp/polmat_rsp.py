"""RadarSimPy polarimetry check (free tier): can its RCS engine be our free polarimetric (Sinclair) source?
1. Full polarisation response of a plate and of a dihedral rotated 0 / 22.5 / 45 deg, for 6 polarisations
   (H, V, +45, -45, two circulars), all 36 tx/rx pairs, vs closed form |a . S b|^2 (S plate = diag(1,1),
   S dihedral(t) = [[cos2t, sin2t], [sin2t, -cos2t]] in the H/V frame, times sqrt(sigma_max)); both conjugation conventions tried.
2. Material: dielectric plate eps_r = 4 and 10 at broadside vs PEC: |Gamma|^2 with Gamma = (1 - sqrt(eps)) / (1 + sqrt(eps)).
Convention from the smoke test: (phi, theta) = propagation direction; reflectors open toward -x."""
import json, math, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import radarsimpy as rs
from radarsimpy.simulator import sim_rcs
C = 299_792_458.0; F = 9.94e9; LAM = C / F; DENS = 20
OUT = {'radarsimpy': rs.__version__, 'f_hz': F, 'tests': {}}
def stl(path, tris):
    with open(path, 'w') as fh:
        fh.write('solid t\n')
        for a, b, c in tris:
            n = np.cross(np.subtract(b, a), np.subtract(c, a)); n = n / np.linalg.norm(n)
            fh.write(f' facet normal {n[0]:.9e} {n[1]:.9e} {n[2]:.9e}\n  outer loop\n')
            for p in (a, b, c): fh.write(f'   vertex {p[0]:.9e} {p[1]:.9e} {p[2]:.9e}\n')
            fh.write('  endloop\n endfacet\n')
        fh.write('endsolid t\n')
    return path
quad = lambda p0, p1, p2, p3: [(p0, p1, p2), (p0, p2, p3)]
neg = lambda tris: [tuple(tuple(-np.asarray(v, float)) for v in t) for t in tris]
def rcs(model, ipol, opol, perm=None):
    tgt = {'model': model, 'unit': 'm', 'location': (0, 0, 0)}
    if perm is not None: tgt['permittivity'] = perm
    r = sim_rcs([tgt], F, np.array([0.0]), np.array([90.0]), list(ipol), obs_pol=list(opol), density=DENS)
    return float(np.asarray(r).ravel()[0])
s2 = math.sqrt(0.5)
P = {'H': np.array([0, 1, 0], complex), 'V': np.array([0, 0, 1], complex), 'D': np.array([0, s2, s2], complex), 'A': np.array([0, s2, -s2], complex),
     'C1': np.array([0, s2, 1j * s2]), 'C2': np.array([0, s2, -1j * s2])}
def hv(p): return np.array([p[1], p[2]])          # H, V components
a, b = 0.30, 0.30
plate = stl(os.path.join(HERE, 'p_plate.stl'), quad((0, -a/2, -b/2), (0, a/2, -b/2), (0, a/2, b/2), (0, -a/2, b/2)))
sp = 4 * math.pi * (a * b) ** 2 / LAM ** 2
w, h = 0.20, 0.15; u1 = np.array([1, 1, 0]) / math.sqrt(2); u2 = np.array([1, -1, 0]) / math.sqrt(2); z = np.array([0, 0, 1.0])
def dihedral(t):
    r = math.radians(t); R = np.array([[1, 0, 0], [0, math.cos(r), -math.sin(r)], [0, math.sin(r), math.cos(r)]]); Pt = lambda v: tuple(R @ np.asarray(v, float))
    p = [Pt(-z * w / 2), Pt(z * w / 2), Pt(u1 * h + z * w / 2), Pt(u1 * h - z * w / 2)]; q = [Pt(-z * w / 2), Pt(u2 * h - z * w / 2), Pt(u2 * h + z * w / 2), Pt(z * w / 2)]
    return stl(os.path.join(HERE, f'p_dih_{t}.stl'), neg(quad(*p) + quad(*q)))
sd = 8 * math.pi * w ** 2 * h ** 2 / LAM ** 2
cases = [('plate', plate, np.eye(2), sp)]
for t in (0.0, 22.5, 45.0):
    r = math.radians(2 * t); cases.append((f'dihedral_{t}', dihedral(t), np.array([[math.cos(r), math.sin(r)], [math.sin(r), -math.cos(r)]]), sd))
summary = {}
for name, m, S, smax in cases:
    got = {}; pred = {'T': {}, 'H': {}}
    for ki, pi in P.items():
        for ko, po in P.items():
            g = rcs(m, pi, po); got[f'{ki}>{ko}'] = g
            pred['T'][f'{ki}>{ko}'] = smax * abs(hv(po) @ S @ hv(pi)) ** 2           # a^T S b
            pred['H'][f'{ki}>{ko}'] = smax * abs(np.conj(hv(po)) @ S @ hv(pi)) ** 2  # a^H S b
    res = {}
    for conv in ('T', 'H'):
        err = [10 * math.log10(max(got[k], 1e-30) / pred[conv][k]) for k in got if pred[conv][k] > smax * 0.01]
        miss = [k for k in got if pred[conv][k] <= smax * 1e-4 and got[k] > smax * 0.01]
        res[conv] = dict(n_strong=len(err), max_abs_err_db=round(max(abs(e) for e in err), 5), rms_err_db=round(math.sqrt(sum(e * e for e in err) / len(err)), 5), predicted_null_but_strong=miss)
    best = min(res, key=lambda c: (len(res[c]['predicted_null_but_strong']), res[c]['rms_err_db']))
    summary[name] = dict(best_convention=best, **res[best])
    OUT['tests'][name] = dict(got_dbsm={k: round(10 * math.log10(max(v, 1e-30)), 5) for k, v in got.items()}, fits=res)
    print(f"{name:14s} best conv a^{best} S b: strong pairs {res[best]['n_strong']}, max |err| {res[best]['max_abs_err_db']:.5f} dB, rms {res[best]['rms_err_db']:.5f} dB, wrong nulls {res[best]['predicted_null_but_strong']} | other conv rms {res['H' if best=='T' else 'T']['rms_err_db']:.5f} dB, wrong nulls {len(res['H' if best=='T' else 'T']['predicted_null_but_strong'])}")
OUT['summary'] = summary
# 2. dielectric plate
mat = {}
for er in (4.0, 10.0):
    g = rcs(plate, P['V'], P['V'], perm=complex(er, 0)); G = (1 - math.sqrt(er)) / (1 + math.sqrt(er))
    mat[str(er)] = dict(got_db=round(10 * math.log10(g), 5), expected_db=round(10 * math.log10(sp * G * G), 5), err_db=round(10 * math.log10(g / (sp * G * G)), 5))
    print(f"dielectric plate eps_r {er}: got {mat[str(er)]['got_db']:.5f} dBsm, expected |Gamma|^2 sigma {mat[str(er)]['expected_db']:.5f} dBsm, err {mat[str(er)]['err_db']:+.5f} dB")
OUT['dielectric'] = mat
json.dump(OUT, open(os.path.join(HERE, 'polmat_rsp_result.json'), 'w'), indent=1)
