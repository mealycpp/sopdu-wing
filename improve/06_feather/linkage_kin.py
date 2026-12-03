"""Phase-locked feathering from an eccentric on the flap crank shaft -- exact 3D loop closure.
Frames: body = wing frame at phi=0, theta=0 (X span, Y chord aft, Z up), flap hinge axis = Y through (0,0,ZS),
feather axis = spar axis X through (0,0,ZS).  p_body = R_flap(phi) . R_feather(theta) . p_local.
phi > 0 = wing up (tip +Z), theta > 0 = nose-up (TE / +Y side down).
Flap drive: crank on a shaft parallel to Y at (XC, ZC), radius ef, pushrod to the horn eye (-16, 0, ZS).
Feather drive: eccentric on the SAME shaft, radius ee at angle offset beta, pushrod to the ball (XB, RB, ZS) on the
feather horn (XB = 0 puts the ball on the flap axis -> no flap/feather cross-coupling to first order).
ASSUMED body geometry (fuselage not designed yet): XC = -16, ZC = -50.  Sensitivity to ZC/XC reported."""
import json, math, numpy as np
from scipy.optimize import brentq, least_squares
ZS = 4.4; EYE = np.array([-16.0, 0.0, ZS]); D2R = math.pi / 180

def Rflap(p):   # about +Y, phi>0 lifts +X
    c, s = math.cos(p), math.sin(p); return np.array([[c, 0, -s], [0, 1, 0], [s, 0, c]])
def Rfeat(t):   # about +X, t>0 moves +Y down
    c, s = math.cos(t), math.sin(t); return np.array([[1, 0, 0], [0, c, s], [0, -s, c]])
def body(p_local, phi, th):
    o = np.array([0, 0, ZS]); return o + Rflap(phi) @ Rfeat(th) @ (np.asarray(p_local) - o)

def solve(geo, n=180):
    XC, ZC, ef, ee, beta, XB, RB, Yecc = (geo[k] for k in ('XC', 'ZC', 'ef', 'ee', 'beta', 'XB', 'RB', 'Yecc')); dL = geo.get('dL', 0.0)
    g = np.linspace(0, 2 * math.pi, n, endpoint=False)          # crank angle, omega t
    C = lambda a: np.array([XC + ef * math.sin(a), 0.0, ZC + ef * math.cos(a)])
    E = lambda a: np.array([XC + ee * math.sin(a + beta), Yecc, ZC + ee * math.cos(a + beta)])
    Lf = np.linalg.norm(C(0.0) - EYE)            # rod length set so phi = 0 at mid crank? set at a = +-90 average below
    # choose Lf so that the stroke is symmetric about phi = 0
    def phi_of(a, L):
        f = lambda p: np.linalg.norm(body(EYE, p, 0) - C(a)) - L
        return brentq(f, -1.4, 1.4)
    Lf = 0.5 * (np.linalg.norm(C(0) - EYE) + np.linalg.norm(C(math.pi) - EYE))
    phi = np.array([phi_of(a, Lf) for a in g])
    B = np.array([XB, RB, ZS])
    Lt = np.linalg.norm(np.array([XC, Yecc, ZC]) - B) + dL     # feather rod length (ball-link thread adjusts dL)
    th = []; prev = 0.0; grid = np.linspace(-1.2, 1.2, 97)
    for a, p in zip(g, phi):
        f = lambda t: np.linalg.norm(body(B, p, t) - E(a)) - Lt
        v = np.array([f(t) for t in grid]); k = np.nonzero(np.sign(v[:-1]) != np.sign(v[1:]))[0]
        if len(k) == 0: raise ValueError('no closure')
        roots = [brentq(f, grid[i], grid[i + 1]) for i in k]
        prev = min(roots, key=lambda r: abs(r - prev)); th.append(prev)
    return g, phi, np.array(th)

def harm(g, y):
    a1 = 2 * np.mean(y * np.cos(g)); b1 = 2 * np.mean(y * np.sin(g))
    amp = math.hypot(a1, b1); ph = math.atan2(-b1, a1)           # y ~ amp cos(g + ph)
    fit = np.mean(y) + amp * np.cos(g + ph)
    return amp, ph, float(np.sqrt(np.mean((y - fit) ** 2))), float(np.mean(y))

def design(XC=-16.0, ZC=-50.0, th0=20.0, psi=60.0, amp=35.0, XB=0.0, RB=15.0, Yecc=15.0):
    ef = 16 * math.sin(amp * D2R)                              # first guess, refined
    geo = dict(XC=XC, ZC=ZC, ef=ef, ee=RB * math.sin(th0 * D2R), beta=0.0, XB=XB, RB=RB, Yecc=Yecc)
    def res(x):
        geo.update(ef=x[0], ee=x[1], beta=x[2], dL=x[3])
        try: g, phi, th = solve(geo, 72)
        except ValueError: return np.full(73, 1e3)
        A, P, _, _ = harm(g, phi); At, Pt, _, _ = harm(g, th)
        # target: phi = amp cos(g + P) ; theta = th0 cos(g + P + psi)
        tgt = th0 * D2R * np.cos(g + P + psi * D2R)
        return np.r_[(A / D2R - amp) * 5, (th - tgt) / D2R]
    sol = least_squares(res, [ef, geo['ee'], -psi * D2R + math.pi / 2, 0.0])
    geo.update(ef=sol.x[0], ee=sol.x[1], beta=sol.x[2], dL=sol.x[3])
    g, phi, th = solve(geo, 360)
    A, P, rp, mp = harm(g, phi); At, Pt, rt, mt = harm(g, th)
    # exact target vs. achieved over the cycle, in the sim's own time base (phi = amp cos)
    tgt = th0 * D2R * np.cos(g + P + psi * D2R)
    return dict(geo={k: round(float(v), 4) for k, v in geo.items()}, beta_deg=round(math.degrees(geo['beta']) % 360, 2),
                phi_amp=A / D2R, phi_resid_rms_deg=rp / D2R, th_amp=At / D2R, th_resid_rms_deg=rt / D2R,
                th_mean_deg=mt / D2R, phase_lead_deg=((Pt - P) / D2R) % 360,
                th_err_max_deg=float(np.max(np.abs(th - tgt)) / D2R)), (g, phi, th)

if __name__ == '__main__':
    out = {}
    d, (g, phi, th) = design(); out['nominal'] = d; print('nominal', json.dumps(d, indent=1))
    np.savetxt('/home/rscl/sopdu-wing/improve/06_feather/linkage_cycle.csv', np.c_[g / D2R, phi / D2R, th / D2R],
               delimiter=',', header='crank_deg,phi_deg,theta_deg', fmt='%.4f')
    # sensitivity: crank location, ball off the flap axis (coupling), eccentric radius set for 15/25 deg
    for tag, kw in [('ZC-35', dict(ZC=-35)), ('ZC-70', dict(ZC=-70)), ('XC-30', dict(XC=-30)), ('XB+5', dict(XB=5.0)),
                    ('th0 15', dict(th0=15)), ('th0 25', dict(th0=25))]:
        try: d2, _ = design(**kw)
        except ValueError as e: out[tag] = str(e); print(tag, 'FAILED', e); continue
        out[tag] = d2
        print(tag, 'XC',d2['geo']['XC'],'ee', d2['geo']['ee'], 'beta', d2['beta_deg'], 'phi resid', round(d2['phi_resid_rms_deg'], 2), 'th resid', round(d2['th_resid_rms_deg'], 2), 'errmax', round(d2['th_err_max_deg'], 2))
    # coupling check: hold the eccentric still, flap +-35 deg -> feather change (ball on vs off the flap axis)
    for XB in (0.0, 5.0):
        B = np.array([XB, 15.0, ZS]); E0 = body(B, 0, 0) - np.array([0, 0, 56.0]); L = 56.0
        ths = []
        for p in np.radians([-35, 0, 35]):
            ths.append(math.degrees(brentq(lambda t: np.linalg.norm(body(B, p, t) - E0) - L, -1, 1)))
        out[f'coupling_XB{XB}'] = ths; print('coupling XB', XB, ths)
    # sensitivity of the delivered motion to manufacturing: eccentric radius +-0.2 mm, phase +-3 deg
    json.dump(out, open('/home/rscl/sopdu-wing/improve/06_feather/linkage_kin.json', 'w'), indent=1)
