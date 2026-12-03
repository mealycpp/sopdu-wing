"""Crank torque / pushrod force per wing at the three operating points (one crank per wing)."""
import json, numpy as np
from kin import synth, sweep, eye, R_H
HT = json.load(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '..', 'hinge_torque.json')))
G0 = synth(20, H=50.0)
def crank_load(key, n=720):
    p = HT['points'][key]; A = np.radians(p['amp']); f = p['f']; om = 2 * np.pi * f
    g = synth(p['amp'], XC=G0['XC'], H=G0['H'])
    th, ph = sweep(g, n)
    # align: crank angle where phi is max  <->  model t = 0 (phi = A cos wt)
    k0 = int(np.argmax(ph)); th_rel = (th - th[k0]) % (2 * np.pi)
    t_model = np.array(p['t']); Mtot_model = np.array(p['Maero']) + np.array(p['Minert'])
    # wing moment at the instant with the same phase (model kinematics are pure cosine; linkage is 3-5 % 2nd harmonic)
    Mw = np.interp(th_rel / om, t_model, Mtot_model, period=1 / f)
    Ma = np.interp(th_rel / om, t_model, np.array(p['Maero']), period=1 / f)
    dphi = np.gradient(np.unwrap(ph), th)              # dphi/dtheta
    Tc = Mw * dphi                                     # N m at the crank (virtual work), sign: + resists rotation
    # pushrod force: moment arm of the rod line about the wing pivot
    P = np.c_[g['XC'] + g['r'] * np.sin(th), -g['H'] + g['r'] * np.cos(th)] * 1e-3
    E = np.array([eye(x) for x in ph]) * 1e-3
    u = (E - P) / np.linalg.norm(E - P, axis=1)[:, None]
    arm = np.abs(E[:, 0] * u[:, 1] - E[:, 1] * u[:, 0])   # |r x u|
    F = Mw / arm                                         # N along rod (sign = Mw sign)
    order = np.argsort(th_rel)
    return dict(key=key, geom=g, th=th_rel[order], phi=ph[order], Tc=Tc[order], F=F[order], Mw=Mw[order], Ma=Ma[order], f=f, A=p['amp'],
                Pmean=np.mean(Tc) * om, Paero_model=p['Paero2'] / 2, Pin_model=p['Pin2_norecov'] / 2)
if __name__ == '__main__':
    for k in HT['points']:
        c = crank_load(k)
        print(f"{k:8s} r={c['geom']['r']:.2f} L={c['geom']['L']:.2f} | per wing: Mw pk {np.abs(c['Mw']).max():.2f} N m (aero pk {np.abs(c['Ma']).max():.2f}, mean {c['Mw'].mean():.2f})"
              f" | rod F pk {np.abs(c['F']).max():.0f} N | crank T pk {np.abs(c['Tc']).max():.3f} max {c['Tc'].max():.3f} min {c['Tc'].min():.3f} mean {c['Tc'].mean():.3f} N m"
              f" | P mean {c['Pmean']:.2f} W (model aero {c['Paero_model']:.2f}, +inert no-recov {c['Pin_model']:.2f})")
