"""Rev D twist / L-W check (quasi-steady strip model, v1 aerodynamics) -- Python twin of the simulator's
rev D page derivation (sim/model.js layout(..., 'gull') + stationInputs + kRoot), used by sim/validate.py.

Differences from revC_twist.py (rev C.1):
  * gull-tip P4 (D3): no finger special case. Every rod -- including the P4 fan / lead rods, entered by their
    equivalent 14-deg grid root (parts/P4_rods.json notes.gull.rods[].equiv_root) -- is a chordwise cantilever;
    pitch = mean rod spacing in a 66 mm window (as lay_C1). Chord = TE - LE of the gull planform
    (wingspec.chord, sampled every 2.5 mm exactly as sim/build.py exports it).
  * rod-root rotational spring (D2): extra TE deflection = M_root * L / k with k = ROOT_K_DBL (X < 312.5)
    / ROOT_K_TUBE (bond windows); variants: TPU-only roots (dry window / rev C.4) and clamped.
  * areal mass from the rev D panels, fabric 37 g/m^2.
Writes analysis/revD_twist.json."""
import sys, io, contextlib, json, re
sys.path.insert(0, '/home/rscl/sopdu-wing/analysis'); sys.path.insert(0, '/home/rscl/sopdu-wing')
with contextlib.redirect_stdout(io.StringIO()):
    import sanity as S
import numpy as np
from scipy.optimize import brentq
import wingspec as W

E_CF = 120e3
P = '/home/rscl/sopdu-wing/parts'
cs, xi, shape = S.cs, S.xi, S.shape
PX = np.arange(40.0, 590.0 + 1e-9, 2.5); PC = np.array([W.chord(x) for x in PX])      # = build.py geo.planX/planC
PL = np.array([W.leading_edge_y(x) for x in PX])                                        # = build.py geo.leX/leY
chord = lambda x: float(np.interp(x, PX, PC))
lead = lambda x: float(np.interp(x, PX, PL))
_xi = np.linspace(0.005, 1, 60); _sh = np.sqrt((1 - _xi + 1e-3) / _xi); _NRM = np.trapezoid(_sh, _xi)
shape_fn = lambda v: np.sqrt((1 - np.clip(v, 0.005, 1) + 1e-3) / np.clip(v, 0.005, 1)) / _NRM
EI_ROD = E_CF * np.pi * W.ROD_D ** 4 / 64
_VW = W.ROD_D + W.CHANNEL_CLEAR + 2 * W.CHANNEL_WALL; _VH = W.vein_top_z(W.ROD_D)
_CW = W.ROD_D + W.CHANNEL_CLEAR; _CH = W.pause2_z(W.ROD_D) - W.FABRIC_Z
I_BOX = (_VW * _VH ** 3 - _CW * _CH ** 3) / 12
NB = 60
XS = np.linspace(60, 580, 27)


def roots_from_parts():
    roots = []
    for n in ('P1', 'P2', 'P3', 'P4'):
        J = json.load(open(f'{P}/{n}_rods.json'))
        eq = {r['label']: r['equiv_root'] for r in (J.get('notes', {}).get('gull', {}) or {}).get('rods', [])}
        for r in J['rods']:
            m = re.search(r'-v(\d+(?:\.\d+)?)$', r['label'])
            roots.append(float(m.group(1)) if m else float(eq[r['label']]))
    return sorted(roots)


ROOTS = roots_from_parts()


def pitch_at(x, win=66.0):
    r = np.array(ROOTS)
    n = np.sum((r >= x - win / 2) & (r < x + win / 2))
    return win / max(n, 1)


def beam(EI, L, w):
    n = len(w); ds = L / (n - 1)
    V_ = np.cumsum(w[::-1])[::-1] * ds; M = np.cumsum(V_[::-1])[::-1] * ds
    return np.sum(np.cumsum(M / EI) * ds) * ds, M[0]


def beam_defl(EI, L, w):
    n = len(w); ds = L / (n - 1)
    V_ = np.cumsum(w[::-1])[::-1] * ds; M = np.cumsum(V_[::-1])[::-1] * ds
    return np.cumsum(np.cumsum(M / EI) * ds) * ds, M[0]


def kroot(x, mode):
    if mode == 'clamped': return 0.0
    if mode == 'tpu': return W.ROOT_K_TPU_ONLY[0] if x < 312.5 else W.ROOT_K_TPU_ONLY[1]
    return W.ROOT_K_DBL if x < 312.5 else W.ROOT_K_TUBE


def run(fh, V, amp_deg, alpha_deg, mode='window', E_tpu=26.0, nt=48, mA=None, weight=0.35 * 9.81):
    om = 2 * np.pi * fh; t = np.linspace(0, 1 / fh, nt, endpoint=False); r = XS * 1e-3
    amp = np.radians(amp_deg); a0 = np.radians(alpha_deg)
    ua, ui, cc = [], [], []
    for x in XS:
        c = chord(x); L = (c - W.MEMBRANE_Y0) / cs; b = pitch_at(x) * cs
        EI = np.full(NB, EI_ROD + E_tpu * I_BOX)
        le = lead(x)
        if le > W.MEMBRANE_Y0:      # gull-tip strip: cantilever spar -> TE, loaded on [LE, TE], twist from TE - LE
            Lf = (c + le - W.MEMBRANE_Y0) / cs; sle = (le - W.MEMBRANE_Y0) / cs; sk = np.arange(NB) * Lf / (NB - 1)
            on = sk >= sle
            wa = np.where(on, shape_fn((sk - sle) / (Lf - sle)), 0.0) * 1e-6 * b; wi = np.where(on, 1.0, 0.0) * 1e-6 * b
            Da, Ma = beam_defl(EI, Lf, wa); Di, Mi = beam_defl(EI, Lf, wi)
            k = kroot(x, mode); ex = (Lf - sle) / k if k else 0.0
            ua.append(Da[-1] - np.interp(sle, sk, Da) + Ma * ex); ui.append(Di[-1] - np.interp(sle, sk, Di) + Mi * ex); cc.append(c)
            continue
        da, Ma = beam(EI, L, shape * 1e-6 * b); di, Mi = beam(EI, L, np.ones(NB) * 1e-6 * b)
        k = kroot(x, mode); ex = L / k if k else 0.0
        ua.append(da + Ma * ex); ui.append(di + Mi * ex); cc.append(c)
    TH = np.zeros((nt, len(XS))); Lz = np.zeros(nt)
    dx = (XS[1] - XS[0]) * 1e-3
    for i, tt in enumerate(t):
        phi = amp * np.cos(om * tt); phid = -amp * om * np.sin(om * tt); phidd = -amp * om ** 2 * np.cos(om * tt)
        lift = 0.0
        for j in range(len(XS)):
            wf = -r[j] * phid; q = 0.5 * S.RHO_AIR * (V ** 2 + wf ** 2); ag = a0 + np.arctan2(wf, V)
            dpi = mA * (-r[j] * phidd)
            th = brentq(lambda th: th - np.arctan2(ua[j] * q * S.CN(ag - th) + ui[j] * dpi, cc[j]), -1.56, 1.56, xtol=2e-12)
            TH[i, j] = th
            lift += q * S.CN(ag - th) * cc[j] * 1e-3 * np.cos(a0 - th) * np.cos(phi) * dx
        Lz[i] = lift
    th = np.degrees(TH[nt // 4])
    return dict(twist_root=round(float(th[0]), 3), twist_mid=round(float(th[13]), 3), twist_tip=round(float(th[-1]), 3),
                twist_max=round(float(th.max()), 3), L_W=round(float(2 * Lz.mean() / weight), 4))


# areal mass (as the simulator: (TPU + fabric + rods) / A_mem, A_mem from the gull chord)
Cj = json.load(open(f'{P}/revC_panels.json'))['panels']
tpu = sum(v['mass_g'] for v in Cj.values())
rod_mm = sum(r['cut_length'] for v in Cj.values() for r in v['rods'])
rod_g = S.RHO_CF * np.pi / 4 * W.ROD_D ** 2 * rod_mm
Xg = np.linspace(40, 590, 111); A_mem = np.trapezoid([chord(x) - W.MEMBRANE_Y0 for x in Xg], Xg) - 4 * 4 * 120
m_fab = A_mem * 1e-6 * W.FABRIC_GSM
mA = (tpu + m_fab + rod_g) * 1e-3 / (A_mem * 1e-6)
out = dict(rev=W.REV, model='v1 quasi-steady strip model (sanity.py CN), nt 48, brentq [-1.56, 1.56]', mA_kgm2=round(mA, 5),
           tpu_g=round(tpu, 2), fabric_g=round(m_fab, 3), rod_mm=round(rod_mm, 1), rod_g=round(rod_g, 3), A_mem_mm2=round(A_mem, 1),
           roots=ROOTS, root_k=dict(doubler=W.ROOT_K_DBL, tube=W.ROOT_K_TUBE, tpu_only=W.ROOT_K_TPU_ONLY), cases={})
CASES = [('ref 6 m/s +-30 14deg', 6.0, 30.0, 14.0, (4.5, 5.0)), ('cruise 12 m/s +-20 6deg', 12.0, 20.0, 6.0, (3.5,)),
         ('first-flight 8 m/s +-30 8deg', 8.0, 30.0, 8.0, (4.0,))]
for lab, V, amp, a, fs in CASES:
    for fh in fs:
        for mode in ('window', 'tpu', 'clamped'):
            k = f'{lab} | {fh} Hz | roots {mode}'
            out['cases'][k] = dict(V=V, amp=amp, alpha=a, f=fh, roots=mode, **run(fh, V, amp, a, mode, mA=mA))
            print(f'{k:52s} {out["cases"][k]}')
json.dump(out, open('/home/rscl/sopdu-wing/analysis/revD_twist.json', 'w'), indent=1)
