"""SOPDU tail sizing: V-fan all-moving tail on the rev C.3 flapping wing.
Wing lift / moment polars come from the validated quasi-steady model (wing_moments.js -> wing_polars.json).
Tail aero from a vortex lattice (vlm.py). All lengths in m unless noted; x aft of the wing spar (root LE)."""
import json, math, sys
import numpy as np
sys.path.insert(0, '/home/rscl/sopdu-wing')
import wingspec as WS
import vlm

RHO, G = 1.225, 9.81
MASS = 0.350; W = MASS * G
HERE = '/home/rscl/sopdu-wing/improve/09_tail'

# ---------------- wing geometry (wingspec planform) ----------------
xs = np.linspace(40, 590, 1101)
cs = np.array([WS.chord(x) for x in xs])
S_half = np.trapezoid(cs, xs) * 1e-6 + 0.040 * 0.210          # same body strip as sim/model.js
S_W = 2 * S_half
x_all = np.r_[0, 40, xs]; c_all = np.r_[210, 210, cs]
MAC = 2 / S_W * np.trapezoid(c_all ** 2, x_all) * 1e-9          # m
Y_MAC = 2 / S_W * np.trapezoid(c_all * x_all, x_all) * 1e-9     # spanwise station of MAC (m)
B_W = 1.26                                                   # tip-to-tip incl. fuselage gap (BRIEF)
AR_W = B_W ** 2 / S_W

# ---------------- wing polars ----------------
WP = json.load(open(f'{HERE}/wing_polars.json'))
OPS = [tuple(o) for o in WP['ops']]
def polar(V):
    P = [p for p in WP['points'] if p['V'] == V]
    a = np.array([p['alpha'] for p in P])
    return dict(a=a, L=np.array([p['L'] for p in P]), M=np.array([p['M'] for p in P]),
                T=np.array([p['Tles'] for p in P]), M1=np.array([p['M1'] for p in P]),
                op=[o for o in OPS if o[0] == V][0])

# ---------------- tail geometry ----------------
def panel_quads(t):
    """Half-tail planform in its own panel frame (mm-free, m): X aft from root LE, Y outward along the dihedral.
    Inboard trailing corner cut back (fork notch) so the two all-moving halves clear each other at +-25 deg
    differential: inboard edge from (X_h + 0.033, 0) to the TE at Y = y_cut."""
    tl = math.tan(math.radians(t['sweep_le']))
    Xh = t['hf'] * t['cr']; s = t['s']
    te = lambda Y: t['cr'] + (s * tl + t['ct'] - t['cr']) * Y / s
    le = lambda Y: Y * tl
    yc = t.get('y_cut', 0.0)
    if yc <= 0:
        return [[(0, 0), (le(s), s), (te(s), s), (t['cr'], 0)]]
    x0 = Xh + t.get('x_cut', 0.033)
    return [[(0, 0), (le(yc), yc), (te(yc), yc), (x0, 0)],
            [(le(yc), yc), (le(s), s), (te(s), s), (te(yc), yc)]]

def tail_surfs(t, delta_r=0.0, delta_l=0.0, nc=8, ns=10):
    """t: dict xa (apex x), cr, ct, s (half span along dihedral), sweep_le (deg), gam (deg), yr (root y offset), hf (hinge frac of cr),
    y_cut/x_cut (inboard fork notch)"""
    g = math.radians(t['gam'])
    out = []
    quads = panel_quads(t)
    for side, d in ((1, delta_r), (-1, delta_l)):
        es = np.array([0, side * math.cos(g), math.sin(g)])
        r0 = np.array([0, side * t['yr'], 0.0])
        P = lambda X, Y: r0 + np.array([t['xa'] + X, 0, 0]) + es * Y
        hp = P(t['hf'] * t['cr'], 0)
        for qd in quads:
            (a, b, c_, e) = [P(*p) for p in qd]          # LEin, LEout, TEout, TEin
            corners = [a, b, c_, e] if side > 0 else [b, a, e, c_]
            frac = (qd[1][1] - qd[0][1]) / t['s']
            out.append(dict(corners=corners, nc=nc, ns=max(3, int(round(ns * frac))), hinge=(hp, es), delta=d, side=side, es=es, hp=hp))
    return out

def tail_area(t):
    from shapely.geometry import Polygon
    from shapely.ops import unary_union
    return 2 * unary_union([Polygon(q) for q in panel_quads(t)]).area

def tail_run(t, alpha=0.0, beta=0.0, dr=0.0, dl=0.0, V=10.0):
    surfs = tail_surfs(t, dr, dl)
    L = vlm.lattice(surfs)
    Vi = V * np.array([math.cos(alpha) * math.cos(beta), -math.sin(beta), math.sin(alpha)])
    Gm, F = vlm.solve(L, Vi)
    Q = L['Q']
    res = dict(F=F.sum(0), Q=Q, Fp=F, own=L['own'])
    # hinge moment of each half about its hinge axis (N m), sign: + = TE-down moment
    hm = []
    for side in (1, -1):
        tot = 0.0
        for k, s in enumerate(surfs):
            if s['side'] != side: continue
            m = (L['own'] == k)
            tot += float(np.cross(Q[m] - s['hp'], F[m]).sum(0) @ s['hinge'][1])
        hm.append(tot)
    res['hm'] = hm
    return res

def fix_delta_sign(t):
    """returns +1/-1 so that delta>0 increases tail lift on each half (TE down)."""
    base = tail_run(t)['F'][2]
    sr = 1 if tail_run(t, dr=math.radians(2))['F'][2] > base else -1
    sl = 1 if tail_run(t, dl=math.radians(2))['F'][2] > base else -1
    return sr, sl

def tail_derivs(t):
    V = 10.0; q = 0.5 * RHO * V * V; da = math.radians(1)
    sr, sl = fix_delta_sign(t)
    r0 = tail_run(t, V=V); ra = tail_run(t, alpha=da, V=V)
    Lq_a = (ra['F'][2] - r0['F'][2]) / da / q                   # m^2 per rad  (a_t * S_t)
    x_t = float((ra['Fp'][:, 2] - r0['Fp'][:, 2]) @ ra['Q'][:, 0] / (ra['F'][2] - r0['F'][2]))
    rb = tail_run(t, beta=da, V=V)
    Yq_b = (rb['F'][1] - r0['F'][1]) / da / q                   # side force per q per rad (beta>0: wind from the right)
    x_y = float(rb['Fp'][:, 1] @ rb['Q'][:, 0] / rb['F'][1])
    z_y = float(rb['Fp'][:, 1] @ rb['Q'][:, 2] / rb['F'][1])
    rd = tail_run(t, dr=sr * da, dl=sl * da, V=V)               # symmetric (elevator)
    Lq_d = (rd['F'][2] - r0['F'][2]) / da / q
    ry = tail_run(t, dr=sr * da, dl=-sl * da, V=V)              # differential (rudder)
    Yq_dy = (ry['F'][1] - r0['F'][1]) / da / q
    Lq_dy = (ry['F'][2] - r0['F'][2]) / da / q
    # rolling-moment from differential (about boom axis) per q
    Rq_dy = float(np.cross(ry['Q'], ry['Fp'] - r0['Fp']).sum(0)[0]) / da / q
    # hinge moment per q per rad of local alpha (alpha + delta), right half, and hinge-to-CP distance
    hm_a = (ra['hm'][0] - r0['hm'][0]) / da / q
    hm_d = (rd['hm'][0] - r0['hm'][0]) / da / q
    return dict(aS=Lq_a, x_t=x_t, Yb=Yq_b, x_y=x_y, z_y=z_y, aS_d=Lq_d, Y_dy=Yq_dy, L_dy=Lq_dy, R_dy=Rq_dy,
                hm_a=hm_a, hm_d=hm_d, sgn=(sr, sl), S=tail_area(t))

# ---------------- fuselage (ASSUMED until the fuselage is designed) ----------------
FUS = dict(Lf=0.42, Wf=0.055, Kf=0.012, x_nose=-0.16, vol=0.00062, depth=0.055)
D_BODY_SCD = 0.006 * 0.4                                     # sim/SWEEP.md drag model

def stability(t, TD, V, eta=0.8, kap=1.0, h=0.04, cm0=0.0, x_cg=None, i_w=4.0):
    P = polar(V); q = 0.5 * RHO * V * V
    a = P['a']; ar = np.radians(a)
    dL = np.gradient(P['L'], ar); dM = np.gradient(P['M'], ar); dT = np.gradient(P['T'], ar)
    deps = kap * 2 / (math.pi * AR_W) * dL / (q * S_W)       # d(eps)/d(alpha)
    Nt = q * eta * TD['aS'] * (1 - deps)
    Mfa = q * FUS['Kf'] * FUS['Wf'] ** 2 * FUS['Lf'] * 180 / math.pi * 1.0   # N m / rad (Raymer form, per-deg K)
    x_np = (Nt * TD["x_t"] - dM + h * dT - Mfa) / (dL + Nt)
    # Mfa enters as a destabilising +dM/dalpha: x_np shifts forward by Mfa/(dL+Nt)
    return dict(a=a, x_np=x_np, deps=deps, dL=dL, Nt=Nt)

def trim(t, TD, V, x_cg, eta=0.8, kap=1.0, h=0.04, cm0=0.0, i_w=4.0):
    """solve alpha_w (wing root incidence to flight path) and symmetric tail delta for L=W, M_cg=0."""
    P = polar(V); q = 0.5 * RHO * V * V
    Lw = lambda al: np.interp(al, P['a'], P['L']); Mw = lambda al: np.interp(al, P['a'], P['M'])
    def tail_L(al, de):
        CLw = Lw(al) / (q * S_W)
        eps = kap * 2 * CLw / (math.pi * AR_W)
        a_t = math.radians(al - i_w) - eps + de
        return q * eta * TD['aS'] * a_t, a_t
    from scipy.optimize import fsolve
    def F(z):
        al, de = z
        Lt, _ = tail_L(al, de)
        M = Mw(al) + Lw(al) * x_cg - Lt * (TD['x_t'] - x_cg) - q * D_BODY_SCD * h + q * S_W * MAC * cm0
        return [Lw(al) + Lt - W, M]
    al, de = fsolve(F, [8.0, 0.0])
    Lt, a_t = tail_L(al, de)
    return dict(V=V, alpha_w=float(al), body_pitch=float(al - i_w), delta=math.degrees(de), alpha_t=math.degrees(a_t),
                Lt=float(Lt), Lw=float(Lw(al)), ok=bool(abs(F([al, de])[0]) < 1e-6 and 0 <= al <= 18))

if __name__ == '__main__':
    print(f'S_W {S_W:.4f} m2  MAC {MAC*1000:.1f} mm at y {Y_MAC*1000:.0f} mm  AR {AR_W:.2f}')
