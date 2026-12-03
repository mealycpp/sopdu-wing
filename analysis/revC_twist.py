"""Rev C.1 twist / trim check: every rod is 1.0 mm (uxcell 1.0 x 305 bars).
Same quasi-steady strip model as final.py / sanity.py, extended to a vein EI profile along the
chord (rod part + TPU part) and a per-station rod pitch:
  * main panels: rods only on W.RODDED_ROOTS; the pitch at a station is the mean rod spacing in a
    66 mm window (the membrane averages the 22/44 alternation);
  * P4 (X >= 480): the fingers are spanwise and not representable as chordwise strips. Each
    finger is checked as a spanwise cantilever: 1.0 rod over the inboard FINGER_ROD_FRAC of the
    rachis + solid 2.0 x 2.0 TPU tail, against the analysis schedule's finger (0.8/0.7/0.6 by X).
    The strip model then uses the schedule's equivalent compliance at X >= 480 (0.7 -> 91.5 mm,
    0.6 -> 169.8 mm equivalent 1.0-rod pitch) scaled by that finger compliance ratio.
Membrane areal mass from the actual panel TPU + fabric + rod masses."""
import sys, io, contextlib, json
sys.path.insert(0, '/home/rscl/sopdu-wing/analysis'); sys.path.insert(0, '/home/rscl/sopdu-wing')
with contextlib.redirect_stdout(io.StringIO()):
    import sanity as S
import numpy as np
from scipy.optimize import brentq
import wingspec as W

E_CF = 120e3
P = '/home/rscl/sopdu-wing/parts'
cs, xi, shape = S.cs, S.xi, S.shape
EI_ROD = E_CF * np.pi * W.ROD_D ** 4 / 64
# vein section from wingspec (rev C.2: 2.1 wide x 2.0 tall, channel 1.2 x 1.2 centred at Z 1.0)
_VW = W.ROD_D + W.CHANNEL_CLEAR + 2 * W.CHANNEL_WALL; _VH = W.vein_top_z(W.ROD_D)
_CW = W.ROD_D + W.CHANNEL_CLEAR; _CH = W.pause2_z(W.ROD_D) - W.FABRIC_Z
I_BOX = (_VW * _VH ** 3 - _CW * _CH ** 3) / 12    # mm^4, channel symmetric about mid-height
I_SOLID = _VW * _VH ** 3 / 12                      # mm^4: solid TPU vein / rachis tail


def defl_var(EI, L, w):
    n = len(w); ds = L / (n - 1)
    V_ = np.cumsum(w[::-1])[::-1] * ds; M = np.cumsum(V_[::-1])[::-1] * ds
    return np.sum(np.cumsum(M / EI) * ds) * ds


def finger_ratio(E_tpu):
    """finger tip compliance (rev C.1 layout) / (analysis schedule finger), mean over fingers"""
    J = json.load(open(f'{P}/P4_rods.json'))
    rs = []
    for k in range(W.N_PRIMARIES):
        Lf = J['notes']['finger_len'][k]
        x0 = J['notes']['finger_root_x'][k]; x1 = J['notes']['finger_tip_x'][k]
        s = np.linspace(0, 1, 200); x = x0 + (x1 - x0) * s
        dref = np.where(x < 480, 0.8, np.where(x < 540, 0.7, 0.6))
        ref = defl_var(E_CF * np.pi * dref ** 4 / 64 + E_tpu * I_BOX, Lf, np.ones(200))
        EI = np.where(s <= W.FINGER_ROD_FRAC, EI_ROD + E_tpu * I_BOX, E_tpu * I_SOLID)
        rs.append(defl_var(EI, Lf, np.ones(200)) / ref)
    return float(np.mean(rs)), [round(r, 2) for r in rs]


def lay_C1(fr, win=66.0):
    r = np.array(W.RODDED_ROOTS, float)
    def lay(x):
        if x >= 540: return 169.8 * fr, EI_ROD
        if x >= 480: return 91.5 * fr, EI_ROD
        n = np.sum((r >= x - win / 2) & (r < x + win / 2))
        return win / max(n, 1), EI_ROD
    return lay


def lay_sched(x):
    for xb, d in [(250, 1.0), (400, 0.9), (480, 0.8), (540, 0.7), (1e9, 0.6)]:
        if x < xb: return 22.0, E_CF * np.pi * d ** 4 / 64


def lay_B2(x):          # rev B.2 as built: 22 mm pitch, 1.0 / 0.9 / 0.8 (P4 0.8)
    d = 0.8 if x >= 450 else W._vein_rod_d_revB(x)
    return 22.0, E_CF * np.pi * d ** 4 / 64


def run(fh, lay, E_tpu=26.0, nt=48):
    om = 2 * np.pi * fh; t = np.linspace(0, 1 / fh, nt, endpoint=False)
    xs = np.linspace(60, 580, 27); r = xs * 1e-3
    ua, ui, cc, pk = [], [], [], np.zeros(len(xs))
    for x in xs:
        p, EIr = lay(x); c = W.chord(x); L = (c - W.MEMBRANE_Y0) / cs; b = p * cs
        EI = np.full(len(xi), EIr + E_tpu * I_BOX)
        ua.append(defl_var(EI, L, shape * 1e-6 * b)); ui.append(defl_var(EI, L, np.ones_like(xi) * 1e-6 * b)); cc.append(c)
    TH = np.zeros((nt, len(xs))); Lz = np.zeros(nt)
    for i, tt in enumerate(t):
        phi = S.PHI_AMP * np.cos(om * tt); phid = -S.PHI_AMP * om * np.sin(om * tt); phidd = -S.PHI_AMP * om ** 2 * np.cos(om * tt)
        lift = 0
        for j, x in enumerate(xs):
            wf = -r[j] * phid; q = 0.5 * S.RHO_AIR * (S.V ** 2 + wf ** 2); ag = S.ALPHA0 + np.arctan2(wf, S.V)
            dpi = S.mA_kgm2 * (-r[j] * phidd)
            th = brentq(lambda th: th - np.arctan2(ua[j] * q * S.CN(ag - th) + ui[j] * dpi, cc[j]), -1.56, 1.56)
            TH[i, j] = th
            pk[j] = max(pk[j], abs(q * S.CN(ag - th)) + abs(dpi))
            lift += q * S.CN(ag - th) * cc[j] * 1e-3 * np.cos(S.ALPHA0 - th) * np.cos(phi) * (xs[1] - xs[0]) * 1e-3
        Lz[i] = lift
    th = np.degrees(TH[nt // 4])
    return dict(twist=[round(th[0], 1), round(th[13], 1), round(th[-1], 1)], twist_max=round(th.max(), 1),
                L_W=round(2 * Lz.mean() / S.WEIGHT, 3), p_peak=pk, xs=xs)


# areal mass
C = json.load(open(f'{P}/revC_panels.json'))['panels']
tpu = sum(v['mass_g'] for v in C.values())
rod_mm = sum(r['cut_length'] for v in C.values() for r in v['rods'])
rod_g = S.RHO_CF * np.pi / 4 * W.ROD_D ** 2 * rod_mm
S.mA_kgm2 = (tpu + S.m_fab + rod_g) * 1e-3 / (S.A_mem * 1e-6)
out = dict(rev='C.1', mA_kgm2=round(S.mA_kgm2, 4), tpu_g=round(tpu, 2), rod_mm=round(rod_mm, 0), rod_g=round(rod_g, 2),
           rodded_roots=list(W.RODDED_ROOTS), finger_rod_frac=W.FINGER_ROD_FRAC, cases={})
fr = {E: finger_ratio(E) for E in (9.2, 26.0, 60.0)}
out['finger_compliance_vs_schedule'] = {str(E): v for E, v in fr.items()}
print('finger compliance / schedule (E 9.2, 26, 60):', {E: round(v[0], 2) for E, v in fr.items()})


def case(name, lay, a, E=26.0):
    S.ALPHA0 = np.radians(a)
    res = {}
    for fh in (4.5, 5.0):
        R = run(fh, lay, E); res[str(fh)] = {k: R[k] for k in ('twist', 'twist_max', 'L_W')}
    out['cases'][f'{name} @ {a} deg'] = res
    print(f'{name:38s} {a:5.1f} deg  4.5 Hz {res["4.5"]}  5 Hz {res["5.0"]}')
    return res


case('analysis schedule (0.6-1.0 rods)', lay_sched, 14.0)
case('rev B.2 as built', lay_B2, 14.0)
for E in (26.0, 9.2, 60.0):
    case(f'rev C.1 (E_TPU {E} fingers)', lay_C1(fr[E][0]), 14.0, E)
# minimum incidence (0.5 deg steps, max 15.5) for L/W >= 1.05 at 4.5 and 5 Hz, nominal E
mi = None
for a in np.arange(12.5, 15.51, 0.5):
    r = case('rev C.1 trim search', lay_C1(fr[26.0][0]), float(a))
    if min(r['4.5']['L_W'], r['5.0']['L_W']) >= 1.05:
        mi = float(a); break
out['min_incidence_deg'] = mi
for E in (9.2, 60.0):
    S.ALPHA0 = np.radians(mi or 15.5)
    out[f'L_W_at_min_incidence_E{E}'] = [run(fh, lay_C1(fr[E][0]), E)['L_W'] for fh in (4.5, 5.0)]
# membrane sag between rods (same tension model as rev C): local peak pressure, rod spacing
S.ALPHA0 = np.radians(mi or 14.0)
R5 = run(5.0, lay_C1(fr[26.0][0]))
Et = 20000.0
roots = np.array(W.RODDED_ROOTS)
sag = []
for x, p in zip(R5['xs'], R5['p_peak']):
    if x >= 470: continue
    i = np.searchsorted(roots, x)
    span = (roots[min(i, len(roots) - 1)] - roots[max(i - 1, 0)]) * cs
    span = max(span, W.VEIN_PITCH * cs)
    dl = (3 * p * span * 1e-3 / (64 * Et)) ** (1 / 3)
    sag.append((float(x), round(float(p), 0), round(float(span), 1), round(dl * span, 2)))
out['membrane_sag_x_p_span_sag'] = sag
out['max_sag_mm'] = max(s[3] for s in sag)
print('min incidence', mi, ' max sag mm', out['max_sag_mm'], ' areal mass', out['mA_kgm2'])
json.dump(out, open('/home/rscl/sopdu-wing/analysis/revC_twist.json', 'w'), indent=1, default=float)
