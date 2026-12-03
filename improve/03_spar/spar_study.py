"""SOPDU rev C.3 spar re-size for the new operating points.
Loads: loads.json (sim/model.js, same setup as sim/sweep.js). Beam: Euler-Bernoulli FE, clamped at X 40
(root-fitting socket exit, as analysis/sanity.py and model.js r0 = 0.040), free at X 585.
python3 spar_study.py -> spar_study.json, spar_study.png, printed table
"""
import json, numpy as np, os
HERE = os.path.dirname(os.path.abspath(__file__))
L = json.load(open(os.path.join(HERE, 'loads.json')))
RHO_CF = 1.55e-3            # g/mm^3 (model.js / wingspec CARBON_DENSITY)
E_PUL = 120e3               # MPa, model.js E_CF
XS = np.array(L['XS']); CH = np.array(L['chord']); Y0 = L['membraneY0']; mA = L['mA']; SLV = L['sleeveLM']
dx = (XS[1] - XS[0]) * 1e-3; r = XS * 1e-3
N_GUST = 2.5                # limit load factor (pull-up / gust), applied to the aero part only
ZETA = 0.03                 # structural damping ratio for the harmonic amplification
E_CP = 0.30                 # chordwise centre of pressure aft of the spar (fraction of chord) for torsion
SIG_FAT = 300.0             # MPa fatigue allowable (ANALYSIS.md)
SIG_STAT = 600.0            # MPa static allowable used for the gust case (~0.45 x Goodwinds 1.37 GPa flexural min)
TAU_FAT = 30.0              # MPa shear fatigue allowable for a UD pultruded tube (in-plane shear ~70-90 MPa static)
F_RATIO = 2.5               # first bending mode / flap frequency

def chord(x): return np.interp(x, [40, 120, 180, 250, 315, 380, 450, 520, 590], [210, 212, 210, 204, 194, 178, 156, 128, 96])
def tube_lm(od, i): return RHO_CF * np.pi / 4 * (od**2 - i**2)          # g/mm == kg/m
def tube_I(od, i): return np.pi * (od**4 - i**4) / 64
def tube_J(od, i): return np.pi * (od**4 - i**4) / 32

class Spar:
    """segments: list of (x0, x1, od, id, E_MPa, name). Concentric overlapping tubes are bonded (sum EI)."""
    def __init__(self, name, segs, note=''):
        self.name, self.segs, self.note = name, segs, note
    def at(self, x):
        s = [g for g in self.segs if g[0] <= x <= g[1]]
        EI = sum(g[4] * tube_I(g[2], g[3]) for g in s)             # N mm^2
        GJ = sum(g[4] / 25 * tube_J(g[2], g[3]) for g in s)        # G ~ E/25 for UD (indicative, not used for stress)
        lm = sum(tube_lm(g[2], g[3]) for g in s)
        J = sum(tube_J(g[2], g[3]) for g in s)
        od = max([g[2] for g in s] or [0])
        # bending stress = M * E_k * c_k / EI for each tube; return worst factor sigma/M (MPa per N mm)
        sfac = max([g[4] * g[2] / 2 / EI for g in s] or [0])
        return EI, lm, od, J, sfac
    def mass(self): return sum(tube_lm(g[2], g[3]) * (g[1] - g[0]) for g in self.segs)
    def tubes(self): return [(g[5], g[2], g[3], g[1] - g[0], tube_lm(g[2], g[3]) * (g[1] - g[0])) for g in self.segs]

# ---------------- FE beam ----------------
X0, X1, NE = 40.0, 585.0, 218
xn = np.linspace(X0, X1, NE + 1)
POINT_MASS = [(177.5, 0.25e-3), (313.4, 0.20e-3), (447.5, 0.20e-3), (585.0, 0.06e-3)]  # collars + tip plug, kg (~0.94 g/wing incl. pegs)
def fe(sp):
    n = len(xn); K = np.zeros((2 * n, 2 * n)); Mm = np.zeros_like(K)
    for e in range(NE):
        a, b = xn[e], xn[e + 1]; le = (b - a) * 1e-3; xm = 0.5 * (a + b)
        EI, lm, _, _, _ = sp.at(xm); EI *= 1e-6      # N m^2
        m = lm + SLV + (chord(xm) - Y0) * 1e-3 * mA  # kg/m: tube + sleeve/boss + membrane strip (model.js lineMass)
        k = EI / le**3 * np.array([[12, 6*le, -12, 6*le], [6*le, 4*le**2, -6*le, 2*le**2], [-12, -6*le, 12, -6*le], [6*le, 2*le**2, -6*le, 4*le**2]])
        mm = m * le / 420 * np.array([[156, 22*le, 54, -13*le], [22*le, 4*le**2, 13*le, -3*le**2], [54, 13*le, 156, -22*le], [-13*le, -3*le**2, -22*le, 4*le**2]])
        idx = [2*e, 2*e+1, 2*e+2, 2*e+3]
        K[np.ix_(idx, idx)] += k; Mm[np.ix_(idx, idx)] += mm
    for xp, mp in POINT_MASS:
        i = int(np.argmin(abs(xn - xp))); Mm[2*i, 2*i] += mp
    free = np.arange(2, 2 * n)
    Kf, Mf = K[np.ix_(free, free)], Mm[np.ix_(free, free)]
    w2 = np.linalg.eigvals(np.linalg.solve(Mf, Kf)).real; w2 = np.sort(w2[w2 > 0])
    f1, f2 = np.sqrt(w2[:2]) / (2 * np.pi)
    Kinv = np.linalg.inv(Kf)
    return f1, f2, Kinv, free

def daf(h, f, f1): return 1.0 / np.sqrt((1 - (h * f / f1)**2)**2 + (2 * ZETA * h * f / f1)**2)

def amplify(sig_t, f, f1):
    """apply single-mode harmonic amplification to a periodic time series (last axis = time)"""
    F = np.fft.rfft(sig_t, axis=-1); h = np.arange(F.shape[-1])
    return np.fft.irfft(F * daf(h, f, f1), n=sig_t.shape[-1], axis=-1)

XC = sorted(set(list(np.arange(40, 586, 5.0)) + [270.0, 309.9, 310.1, 177.5, 250.0]))
def moments(sp, case, k_aero=1.0):
    """M(x,t) [N m] at XC and T(x,t) torsion [N m], quasi-static, from model loads"""
    NN = np.array(case['NN']) * k_aero; aD = np.array(case['aDown'])         # (nt, nst)
    lm_st = np.array([sp.at(x)[1] for x in XS]) + SLV + (CH - Y0) * 1e-3 * mA
    ql = NN + lm_st[None, :] * aD                                               # N/m
    mem = (CH - Y0) * 1e-3 * mA
    tq = NN * E_CP * CH * 1e-3 + mem[None, :] * aD * (CH + Y0) / 2 * 1e-3    # N m / m
    if case.get('fa'):
        om = 2 * np.pi * case['f']; t = np.array(case['t'])
        thdd = -np.radians(case['fa']) * om**2 * np.cos(om * t + np.radians(case['fp']))
        Ip = mA * ((CH * 1e-3)**3 - (Y0 * 1e-3)**3) / 3                       # kg m^2 / m
        tq = tq + thdd[:, None] * Ip[None, :]
    Mx = np.zeros((len(XC), NN.shape[0])); Tx = np.zeros_like(Mx)
    for i, x in enumerate(XC):
        sel = XS > x; arm = (r[sel] - x * 1e-3)
        Mx[i] = (ql[:, sel] * arm[None, :]).sum(1) * dx
        Tx[i] = tq[:, sel].sum(1) * dx
    return Mx, Tx, ql

def tipdefl(sp, case, Kinv, free, k_aero=1.0):
    """quasi-static tip deflection time series [mm] from station loads (lumped at nearest FE node)"""
    _, _, ql = moments(sp, case, k_aero)
    n = len(xn); out = []
    for q in ql:
        Fv = np.zeros(2 * n)
        for j, x in enumerate(XS):
            i = int(np.argmin(abs(xn - x))); Fv[2 * i] += q[j] * dx
        u = Kinv @ Fv[free]; out.append(u[-2] * 1e3)
    return np.array(out)

def evaluate(sp, cases):
    f1, f2, Kinv, free = fe(sp)
    res = dict(name=sp.name, note=sp.note, mass_g=sp.mass(), tubes=sp.tubes(), f1=f1, f2=f2, cases={})
    SF = np.array([sp.at(x)[4] for x in XC]); J = np.array([sp.at(x)[3] for x in XC]); OD = np.array([sp.at(x)[2] for x in XC])
    for c in cases:
        row = {}
        for tag, k in (('cycle', 1.0), ('gust', N_GUST / c['LW'])):
            Mx, Tx, _ = moments(sp, c, k)
            Md = amplify(Mx, c['f'], f1)
            sig = np.abs(Md).max(1) * 1e3 * SF                              # MPa
            tau = np.abs(Tx).max(1) * 1e3 * (OD / 2) / J
            i = int(np.argmax(sig))
            sq = np.abs(Mx).max(1) * 1e3 * SF
            w = amplify(tipdefl(sp, c, Kinv, free, k), c['f'], f1)
            row[tag] = dict(sig_max=float(sig.max()), x_at=float(XC[i]), sig_qs_max=float(sq.max()),
                            sig_40=float(sig[XC.index(40.0)]), sig_310=float(sig[XC.index(310.1)]), sig_270=float(sig[XC.index(270.0)]),
                            tau_max=float(tau.max()), tip_mm=float(np.abs(w).max()), tip_pp_mm=float(w.max() - w.min()),
                            sig_x=[float(v) for v in sig])
        row['f_ratio'] = f1 / c['f']; row['daf1'] = float(daf(1, c['f'], f1)); row['daf2'] = float(daf(2, c['f'], f1))
        res['cases'][c['id']] = row
    return res

P = E_PUL
CANDS = [
 Spar('A0 baseline', [(8, 585, 4, 2.5, P, '4/2.5'), (8, 310, 6, 4, P, '6/4 doubler')], 'rev C.3 as built'),
 Spar('A0 4/2.5 only', [(8, 585, 4, 2.5, P, '4/2.5')], 'old rev A (reference)'),
 Spar('T1 6/4 + 4/2.5 telescoped', [(8, 310, 6, 4, P, '6/4 root tube'), (270, 585, 4, 2.5, P, '4/2.5 outer, 40 mm in 6/4')],
      'same ODs (6 to X310, 4 beyond): no printed-part change'),
 Spar('T2 6/4 + 4/3 telescoped', [(8, 310, 6, 4, P, '6/4 root tube'), (270, 585, 4, 3, P, '4/3 outer, 40 mm in 6/4')],
      'same ODs: no printed-part change'),
 Spar('T3 6/4 + 4/3 full-length core', [(8, 310, 6, 4, P, '6/4 doubler'), (8, 585, 4, 3, P, '4/3')], 'same ODs: no printed-part change'),
 Spar('D1 doubler to X250', [(8, 585, 4, 2.5, P, '4/2.5'), (8, 250, 6, 4, P, '6/4 doubler')], 'P2 bores outboard of 250 -> 4.25: part change'),
 Spar('D2 doubler to X177.5', [(8, 585, 4, 2.5, P, '4/2.5'), (8, 174, 6, 4, P, '6/4 doubler')], 'P2 all 4.25 bores, collar 1 stepped: part change'),
 Spar('T4 6/4 to X174 + 4/3 tel.', [(8, 174, 6, 4, P, '6/4 root tube'), (134, 585, 4, 3, P, '4/3 outer, 40 mm in 6/4')], 'P2 bores 4.25: part change'),
 Spar('S1 5/3 single', [(8, 585, 5, 3, P, '5/3')], 'all bores 5.25, socket 5.1: part change'),
 Spar('S2 5/4 single', [(8, 585, 5, 4, P, '5/4')], 'thin 0.5 wall; all bores 5.25: part change'),
 Spar('S3 6/4 single', [(8, 585, 6, 4, P, '6/4')], 'all bores 6.25: part change'),
]
if __name__ == '__main__':
    cases = L['cases']
    allres = []
    hdr = f"{'candidate':32s} {'g':>5s} {'f1':>5s} | " + ' | '.join(f"{c['id']}: sig cyc/gust  tau  tip" for c in cases)
    print(hdr)
    for sp in CANDS:
        R = evaluate(sp, cases); allres.append(R)
        s = f"{R['name']:32s} {R['mass_g']:5.2f} {R['f1']:5.2f} | " + ' | '.join(
            f"{c['id']}: {R['cases'][c['id']]['cycle']['sig_max']:4.0f}@{R['cases'][c['id']]['cycle']['x_at']:3.0f}/{R['cases'][c['id']]['gust']['sig_max']:4.0f} {R['cases'][c['id']]['cycle']['tau_max']:3.0f} {R['cases'][c['id']]['cycle']['tip_mm']:4.0f}/{R['cases'][c['id']]['gust']['tip_mm']:4.0f}"
            for c in cases)
        print(s)
    # E sensitivity for the recommended candidate(s)
    sens = []
    for E in (120e3, 100e3, 80e3):
        for nm in ('A0 baseline', 'T1 6/4 + 4/2.5 telescoped', 'T2 6/4 + 4/3 telescoped'):
            base = [c for c in CANDS if c.name == nm][0]
            sp = Spar(nm + f' E{E/1e3:.0f}', [(g[0], g[1], g[2], g[3], E, g[5]) for g in base.segs])
            R = evaluate(sp, [c for c in cases if c['id'] in ('cruise', 'feather')]); sens.append(R)
            print('E', E / 1e3, nm, 'f1 %.2f' % R['f1'], {k: (round(v['cycle']['sig_max']), round(v['gust']['sig_max']), round(v['cycle']['tip_mm'])) for k, v in R['cases'].items()})
    json.dump(dict(assumptions=dict(E_MPa=E_PUL, rho=RHO_CF, n_gust=N_GUST, zeta=ZETA, e_cp=E_CP, sig_fat=SIG_FAT, sig_stat=SIG_STAT,
                   tau_fat=TAU_FAT, f_ratio=F_RATIO, clamp_x=X0, XC=XC), results=allres, E_sens=sens), open(os.path.join(HERE, 'spar_study.json'), 'w'), indent=1)
