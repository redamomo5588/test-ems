"""bird_rcs.py - bird BODY RCS, equal-volume water sphere (Reznikov, Melnikov & Sapir 2025, J. R. Soc. Interface 22:20250510;
code DOI 10.5281/zenodo.16895220), extended to the radar LO centres 9.57 / 9.76 / 9.94 / 10.13 GHz.
Two independent solvers: PyTMatrix (T-matrix, as Reznikov) and an own Bohren-Huffman Mie series (backscatter).
Gate 1: reproduce Reznikov's published T-matrix sphere RCS (C 5.3 cm, S 10 cm, their refractive indices).
Gate 2: T-matrix vs Mie agreement on every computed case.
Water at X-band: ITU-R P.840 double-Debye permittivity at body temperature 40 C (Reznikov used 40 C water).
Output: birdrcs/out/ (gates.json, species_sphere_rcs_xband.csv, summary.json). Wings and body shape: not modelled here."""
import json, os, cmath, math, time
import numpy as np
import pandas as pd
from pytmatrix import tmatrix

C = 299792458.0
F_GHZ = [9.57, 9.76, 9.94, 10.13]
T_BODY_K = 313.15
X_TM_MAX = 35.0      # T-matrix cross-check only up to size parameter 35 (convergence / run time); Mie covers all


def eps_p840(f_ghz, t_k):
    th = 300.0 / t_k
    e0 = 77.66 + 103.3 * (th - 1); e1 = 5.48; e2 = 3.51
    fp = 20.20 - 146.0 * (th - 1) + 316.0 * (th - 1) ** 2; fs = 39.8 * fp
    re = (e0 - e1) / (1 + (f_ghz / fp) ** 2) + (e1 - e2) / (1 + (f_ghz / fs) ** 2) + e2
    im = f_ghz * (e0 - e1) / (fp * (1 + (f_ghz / fp) ** 2)) + f_ghz * (e1 - e2) / (fs * (1 + (f_ghz / fs) ** 2))
    return complex(re, -im)


def radius_cm(mass_g, rho=1.0):
    return (3.0 * (mass_g / rho) / (4.0 * math.pi)) ** (1.0 / 3.0)


def rcs_tmatrix(r_cm, lam_cm, m):
    # same call as Reznikov script.py: backscatter geometry, S22, rcs = 4 pi |S22|^2 (cm2)
    s = tmatrix.Scatterer(radius=r_cm, wavelength=lam_cm, m=m, axis_ratio=1.000001, thet=90, thet0=90, phi0=180, phi=0)
    S = s.get_S()
    return 4.0 * math.pi * abs(S[1, 1]) ** 2


def rcs_mie(r_cm, lam_cm, m):
    """Bohren & Huffman (1983) BHMIE backscatter; m with positive imaginary part (absorbing, BH convention)."""
    x = 2.0 * math.pi * r_cm / lam_cm
    mx = m * x
    nstop = int(x + 4.0 * x ** (1.0 / 3.0) + 2.0)
    nmx = int(max(nstop, abs(mx)) + 16)
    D = np.zeros(nmx + 1, dtype=complex)
    for n in range(nmx, 0, -1):
        D[n - 1] = n / mx - 1.0 / (D[n] + n / mx)
    psi0, psi1 = math.cos(x), math.sin(x)
    chi0, chi1 = -math.sin(x), math.cos(x)
    xi1 = complex(psi1, -chi1)
    acc = 0j
    for n in range(1, nstop + 1):
        psi = (2 * n - 1) * psi1 / x - psi0
        chi = (2 * n - 1) * chi1 / x - chi0
        xi = complex(psi, -chi)
        an = ((D[n] / m + n / x) * psi - psi1) / ((D[n] / m + n / x) * xi - xi1)
        bn = ((m * D[n] + n / x) * psi - psi1) / ((m * D[n] + n / x) * xi - xi1)
        acc += (2 * n + 1) * (-1) ** n * (an - bn)
        psi0, psi1 = psi1, psi
        chi0, chi1 = chi1, chi
        xi1 = complex(psi1, -chi1)
    qback = abs(acc) ** 2 / x ** 2
    return qback * math.pi * r_cm ** 2


os.makedirs('birdrcs/out', exist_ok=True)
t0 = time.time()
# ---------------- gate 1: reproduce Reznikov (published T-matrix sphere values, cm2, C / S band, as printed in the paper)
REZ = {'Ciconia nigra': (3100, 173, 188), 'Buteo buteo': (690, 49, 99), 'Accipiter brevipes': (168, 15, 53),
       'Grus grus': (5050, 217, 215), 'Pelecanus onocrotalus': (7750, 292, 260)}
M_C, M_S = complex(8.45, 0.74), complex(8.52, 0.428)    # Reznikov script.py comments, 40 C
g1 = []
for sp, (mass, pc, ps) in REZ.items():
    r = radius_cm(mass)
    for band, lam, m, pub in (('C', 5.3, M_C, pc), ('S', 10.0, M_S, ps)):
        tm = rcs_tmatrix(r, lam, m); mi = rcs_mie(r, lam, m)
        g1.append(dict(species=sp, mass_g=mass, band=band, published_cm2=pub, tmatrix_cm2=round(tm, 5), mie_cm2=round(mi, 5),
                       d_tm_vs_pub_cm2=round(tm - pub, 5), rel_tm_vs_mie=round((tm - mi) / mi, 8)))
gate1_pass = all(abs(g['d_tm_vs_pub_cm2']) <= 0.5 for g in g1)          # published values are integers
# ---------------- X-band: all AVONET species
av = pd.read_csv('birdrcs/avonet_mass.csv')
rows = []; tm_fail = 0; worst_rel = 0.0
for f in F_GHZ:
    e = eps_p840(f, T_BODY_K); m = cmath.sqrt(e); m = complex(m.real, -m.imag)  # BH / pytmatrix convention: +imag absorbing
    lam_cm = C / (f * 1e9) * 100.0
    for i, s in av.iterrows():
        r = radius_cm(s.mass_g)
        mi = rcs_mie(r, lam_cm, m)
        try:
            if 2 * math.pi * r / lam_cm > X_TM_MAX:
                raise ValueError('x above X_TM_MAX')
            tm = rcs_tmatrix(r, lam_cm, m)
            rel = (tm - mi) / mi; worst_rel = max(worst_rel, abs(rel))
        except Exception as ex:
            tm, rel = float('nan'), float('nan'); tm_fail += 1
        rows.append(dict(species=s.species, f_ghz=f, mass_g=s.mass_g, radius_cm=r, x=2 * math.pi * r / lam_cm,
                         m_re=m.real, m_im=m.imag, rcs_mie_cm2=mi, rcs_tmatrix_cm2=tm, rel_tm_vs_mie=rel))
    print('done', f, 'GHz', round(time.time() - t0, 1), 's', flush=True)
df = pd.DataFrame(rows)
df['rcs_mie_dbsm'] = 10 * np.log10(df['rcs_mie_cm2'] * 1e-4)
wide = df.pivot_table(index='species', columns='f_ghz', values='rcs_mie_dbsm')
wide.columns = [f'rcs_dbsm_{c:.2f}GHz' for c in wide.columns]
wide = av.set_index('species').join(wide).reset_index()
wide['radius_cm'] = wide['mass_g'].map(radius_cm)
wide.round(5).to_csv('birdrcs/out/species_sphere_rcs_xband.csv', index=False)
gates = dict(gate1_reproduce_reznikov=dict(pass_=gate1_pass, rule='|T-matrix - published| <= 0.5 cm2 (published integers)', rows=g1),
             gate2_tmatrix_vs_mie=dict(worst_abs_rel=worst_rel, tmatrix_failures_or_skipped=tm_fail, x_tm_max=X_TM_MAX, cases=len(df)),
             water=dict(model='ITU-R P.840 double-Debye', T_K=T_BODY_K,
                        m_by_f={f'{f:.2f}': [round(cmath.sqrt(eps_p840(f, T_BODY_K)).real, 5), round(-cmath.sqrt(eps_p840(f, T_BODY_K)).imag, 5)] for f in F_GHZ},
                        check_vs_reznikov={'C_5.3cm': [round(x, 5) for x in (cmath.sqrt(eps_p840(C / 0.053 / 1e9, T_BODY_K)).real, -cmath.sqrt(eps_p840(C / 0.053 / 1e9, T_BODY_K)).imag)],
                                           'S_10cm': [round(x, 5) for x in (cmath.sqrt(eps_p840(C / 0.10 / 1e9, T_BODY_K)).real, -cmath.sqrt(eps_p840(C / 0.10 / 1e9, T_BODY_K)).imag)],
                                           'reznikov_C': [8.45, 0.74], 'reznikov_S': [8.52, 0.428]}),
             run_id=os.environ.get('GITHUB_RUN_ID'), seconds=round(time.time() - t0, 1))
json.dump(gates, open('birdrcs/out/gates.json', 'w'), indent=1, default=str)
mb = [3, 10, 20, 35.5, 100, 300, 1000, 3350, 7750]
summ = {f'{f:.2f}GHz': {str(m_): round(10 * math.log10(rcs_mie(radius_cm(m_), C / (f * 1e9) * 100, complex(cmath.sqrt(eps_p840(f, T_BODY_K)).real, -cmath.sqrt(eps_p840(f, T_BODY_K)).imag)) * 1e-4), 5) for m_ in mb} for f in F_GHZ}
json.dump(dict(sphere_rcs_dbsm_by_mass_g=summ), open('birdrcs/out/summary.json', 'w'), indent=1)
print(json.dumps(gates['gate1_reproduce_reznikov']['pass_']), gates['gate2_tmatrix_vs_mie'])
