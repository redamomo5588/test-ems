"""RadarSimPy free-tier smoke test (dummy scenes, closed-form answers). Run on Windows with the
radarsimpy/ folder from the vendor zip placed next to this script.
  pip install numpy meshio
  python smoke_rsp.py            -> prints table, writes smoke_rsp_result.json
Free tier: <=3 RCS targets, <=8 faces/mesh, 1 Tx / 1 Rx. All scenes here comply."""
import json, math, os, sys, time, platform
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import radarsimpy as rs
from radarsimpy.simulator import sim_rcs

C = 299_792_458.0
F = 9.94e9                      # our LO centre used for the test
LAM = C / F
K = 2 * math.pi / LAM
V, H = [0, 0, 1], [0, 1, 0]     # RadarSimPy convention: V = z, H = y
DENS = 10                       # rays per wavelength^2
OUT = {'radarsimpy': rs.__version__, 'licensed': bool(rs.is_licensed()), 'python': sys.version.split()[0],
       'os': platform.platform(), 'f_hz': F, 'lambda_m': LAM, 'density': DENS, 'tests': []}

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

def quad(p0, p1, p2, p3):        # two triangles, consistent winding
    return [(p0, p1, p2), (p0, p2, p3)]

def rcs_db(model, phi, theta, ipol, opol=None):
    tgt = {'model': model, 'unit': 'm', 'location': (0, 0, 0)}
    phi = np.atleast_1d(np.asarray(phi, float)); theta = np.atleast_1d(np.asarray(theta, float))
    kw = {'density': DENS}
    if opol is not None: kw['obs_pol'] = opol
    r = np.atleast_1d(np.asarray(sim_rcs([tgt], F, phi, theta, ipol, **kw), float))
    with np.errstate(divide='ignore'): return 10 * np.log10(r)

def record(name, got, exp, tol, note=''):
    ok = None if tol is None else bool(abs(got - exp) <= tol)
    OUT['tests'].append({'test': name, 'got_db': round(float(got), 5), 'expected_db': None if exp is None else round(float(exp), 5),
                         'tol_db': tol, 'pass': ok, 'note': note})
    print(f"{name:42s} got {got:10.5f}  exp {('%.5f' % exp) if exp is not None else '   -   ':>10s}  {('PASS' if ok else 'FAIL') if ok is not None else 'info'}  {note}")

t0 = time.time()
# 1. Flat plate a x b in the y-z plane, normal +x; broadside = phi 0, theta 90
a, b = 0.30, 0.30
plate = stl(os.path.join(HERE, 'plate.stl'), quad((0, -a/2, -b/2), (0, a/2, -b/2), (0, a/2, b/2), (0, -a/2, b/2)))
s0 = 10 * math.log10(4 * math.pi * (a * b) ** 2 / LAM ** 2)
for pol, nm in ((V, 'VV'), (H, 'HH')):
    record(f'plate {nm} broadside', rcs_db(plate, 0, 90, pol)[0], s0, 0.5, '4*pi*A^2/lambda^2')
record('plate VH broadside (cross-pol)', rcs_db(plate, 0, 90, V, H)[0], None, None, 'expect very low')
for ph in (1.0, 2.0, 4.0):     # PO azimuth pattern, edge a along y
    x = K * a * math.sin(math.radians(ph))
    e = s0 + 20 * math.log10(abs(math.cos(math.radians(ph)) * math.sin(x) / x))
    record(f'plate VV az {ph:.1f} deg', rcs_db(plate, ph, 90, V)[0], e, 1.0, 'PO sinc^2 * cos^2')
# 2. Triangular trihedral, edge L, faces in xy / yz / zx planes, axis (1,1,1)
L = 0.20
o, ex, ey, ez = (0, 0, 0), (L, 0, 0), (0, L, 0), (0, 0, L)
tri = stl(os.path.join(HERE, 'trihedral.stl'), [(o, ex, ey), (o, ey, ez), (o, ez, ex)])
th_ax = math.degrees(math.acos(1 / math.sqrt(3)))
st = 10 * math.log10(4 * math.pi * L ** 4 / (3 * LAM ** 2))
record('trihedral VV on axis', rcs_db(tri, 45, th_ax, V)[0], st, 1.0, '4*pi*L^4/(3*lambda^2)')
record('trihedral HH on axis', rcs_db(tri, 45, th_ax, H)[0], st, 1.0, '')
record('trihedral VH on axis (cross-pol)', rcs_db(tri, 45, th_ax, V, H)[0], None, None, 'expect very low')
# 3. Dihedral: fold line along z through origin, plates toward +x at +-45 deg, height w along z, width h from fold
w, h = 0.20, 0.15
u1 = np.array([1, 1, 0]) / math.sqrt(2); u2 = np.array([1, -1, 0]) / math.sqrt(2); z = np.array([0, 0, 1.0])
def dihedral(rot_deg):
    r = math.radians(rot_deg); R = np.array([[1, 0, 0], [0, math.cos(r), -math.sin(r)], [0, math.sin(r), math.cos(r)]])  # about x (LOS)
    P = lambda v: tuple(R @ np.asarray(v, float))
    p = [P(-z * w / 2), P(z * w / 2), P(u1 * h + z * w / 2), P(u1 * h - z * w / 2)]
    q = [P(-z * w / 2), P(u2 * h - z * w / 2), P(u2 * h + z * w / 2), P(z * w / 2)]
    return stl(os.path.join(HERE, f'dihedral_{int(rot_deg)}.stl'), quad(*p) + quad(*q))
sd = 10 * math.log10(8 * math.pi * w ** 2 * h ** 2 / LAM ** 2)
d0, d45 = dihedral(0), dihedral(45)
record('dihedral 0deg VV', rcs_db(d0, 0, 90, V)[0], sd, 1.0, '8*pi*w^2*h^2/lambda^2')
record('dihedral 0deg HH', rcs_db(d0, 0, 90, H)[0], sd, 1.0, '')
record('dihedral 0deg VH (cross-pol)', rcs_db(d0, 0, 90, V, H)[0], None, None, 'expect very low')
record('dihedral 45deg VH (pol conversion)', rcs_db(d45, 0, 90, V, H)[0], sd, 1.0, 'all power to cross-pol')
record('dihedral 45deg VV', rcs_db(d45, 0, 90, V)[0], None, None, 'expect very low')

# 4. Convention probe: corner opening direction (+/-) and face winding (in/out) for trihedral and dihedral
def flip(tris): return [(a, c, b) for a, b, c in tris]
def neg(tris): return [tuple(tuple(-np.asarray(v, float)) for v in t) for t in tris]
base_t = [(o, ex, ey), (o, ey, ez), (o, ez, ex)]
for sgn in (1, -1):
    for wind in ('A', 'B'):
        tt = base_t if sgn == 1 else neg(base_t)
        tt = tt if wind == 'A' else flip(tt)
        m = stl(os.path.join(HERE, f'tri_{sgn}_{wind}.stl'), tt)
        record(f'probe trihedral open{sgn:+d} wind{wind} VV', rcs_db(m, 45, th_ax, V)[0], st, 1.0, '')
pq = lambda rot: None
for sgn in (1, -1):
    for wind in ('A', 'B'):
        p = [(-z * w / 2), (z * w / 2), (u1 * h + z * w / 2), (u1 * h - z * w / 2)]
        q = [(-z * w / 2), (u2 * h - z * w / 2), (u2 * h + z * w / 2), (z * w / 2)]
        tt = [tuple(tuple(v) for v in t) for t in quad(*[tuple(x) for x in p]) + quad(*[tuple(x) for x in q])]
        tt = tt if sgn == 1 else neg(tt)
        tt = tt if wind == 'A' else flip(tt)
        m = stl(os.path.join(HERE, f'dih_{sgn}_{wind}.stl'), tt)
        record(f'probe dihedral open{sgn:+d} wind{wind} VV', rcs_db(m, 0, 90, V)[0], sd, 1.0, '')
OUT['runtime_s'] = round(time.time() - t0, 3)
n = [t['pass'] for t in OUT['tests'] if t['pass'] is not None]
OUT['summary'] = f'{sum(n)}/{len(n)} PASS'
print(OUT['summary'], f"runtime {OUT['runtime_s']} s, licensed {OUT['licensed']}")
json.dump(OUT, open(os.path.join(HERE, 'smoke_rsp_result.json'), 'w'), indent=1)
