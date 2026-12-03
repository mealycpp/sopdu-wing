"""Motor + gear train + crank dynamics.  T-Motor AS2303 KV1500 (vendor: 17 g, 251 mOhm, 0.3 A idle @10 V,
10 A / 108 W peak 180 s, 2-3S).  Rigid train; rotor (+ optional flywheel) as the only flywheel; both cranks in phase."""
import math, numpy as np
from crank_load import crank_load
KV = 1500.0; KT = 60 / (2 * math.pi * KV); RM = 0.251; I0 = 0.30
J_ROTOR = 1.2e-6      # kg m^2, ESTIMATE: ~7 g of bell + magnets at r ~ 12.5 mm (not a vendor number)
ETA_MESH = 0.96       # per printed spur mesh (assumed)
ETA_ESC = 0.95
_cache = {}
def load(key):
    if key not in _cache: _cache[key] = crank_load(key)
    return _cache[key]
def flywheel_need(key, ratio, ripple=0.10):
    """crank-side inertia for a given peak-to-peak speed ripple (energy method) and the extra motor-side J."""
    c = load(key); om = 2 * math.pi * c['f']
    TL = c['Tc'] * (1 + 1 / ETA_MESH); th = c['th']
    E = np.concatenate([[0], np.cumsum((TL[1:] - TL.mean()) * np.diff(th))])
    dE = E.max() - E.min(); Jc = dE / (ripple * om ** 2)
    return dE, Jc, max(Jc / ratio ** 2 - J_ROTOR, 0.0)
def run(key, ratio, n_stage=3, Vbatt=11.1, J_fly=0.0, cycles=10, nsteps=720):
    c = load(key); om_c = 2 * math.pi * c['f']
    eta = ETA_MESH ** n_stage
    grid = np.linspace(0, 2 * math.pi, nsteps, endpoint=False)
    TLg = (np.interp(grid, c['th'], c['Tc'], period=2 * math.pi) * (1 + 1 / ETA_MESH)).tolist()
    J = (J_ROTOR + J_fly) * ratio ** 2 + 2e-5
    kvr = KV * 2 * math.pi / 60
    def simulate(duty, rec=False):
        x, w = 0.0, om_c; out = []; acc = 0.0; nacc = 0
        for cyc in range(cycles):
            T = 2 * math.pi / om_c; dt = T / nsteps
            for k in range(nsteps):
                I = (duty * Vbatt - w * ratio / kvr) / RM
                Tm = KT * (I - I0)
                TL = TLg[int((x % (2 * math.pi)) / (2 * math.pi) * nsteps) % nsteps]
                Tg = Tm * ratio
                Tin = Tg * eta if Tg >= 0 else Tg / eta
                w += (Tin - TL) / J * dt; x += w * dt
                if cyc == cycles - 1:
                    acc += w; nacc += 1
                    if rec: out.append((w, I, Tm, TL))
        return acc / nacc, out
    lo, hi = 0.05, 1.0
    if simulate(1.0)[0] < om_c:
        d = 1.0; reached = False
    else:
        reached = True
        for _ in range(22):
            d = (lo + hi) / 2
            if simulate(d)[0] < om_c: lo = d
            else: hi = d
    r = np.array(simulate(d, True)[1]); w, I, Tm, TL = r.T
    fr = w.mean() / (2 * math.pi)
    Pel = np.mean(d * Vbatt * I); Pb = Pel / ETA_ESC
    return dict(key=key, ratio=ratio, Vbatt=Vbatt, J_fly=J_fly, duty=d, reached=reached, f_target=c['f'], f_got=fr,
                rpm_motor=w.mean() * ratio * 60 / 2 / math.pi, ripple_pct=100 * (w.max() - w.min()) / w.mean(),
                I_mean=I.mean(), I_rms=math.sqrt(np.mean(I ** 2)), I_pk=I.max(), I_min=I.min(),
                Tm_mean=Tm.mean(), Tm_pk=Tm.max(), P_wings=np.mean(TL * w), P_batt=Pb, I_batt=Pb / Vbatt,
                eta_sys=np.mean(TL * w) / Pb, copper_W=np.mean(I ** 2) * RM)
if __name__ == '__main__':
    import sys
    for V, ratios in ((7.4, (32, 36)), (11.1, (44, 48))):
        for ratio in ratios:
            for k in ('cruise', 'feather', 'old'):
                dE, Jc, Jx = flywheel_need(k, ratio)
                for Jf in (0.0, Jx):
                    o = run(k, ratio, Vbatt=V, J_fly=Jf)
                    print(f"{V:4.1f}V i={ratio:3d} {k:8s} Jfly {Jf*1e6:5.2f}e-6 duty {o['duty']:.2f}{'' if o['reached'] else '(MAX)'} f {o['f_got']:.2f} "
                          f"{o['rpm_motor']:6.0f}rpm ripple {o['ripple_pct']:4.1f}% I mean/rms/pk {o['I_mean']:.2f}/{o['I_rms']:.2f}/{o['I_pk']:.2f} A "
                          f"Tm {o['Tm_mean']*1e3:.1f}/{o['Tm_pk']*1e3:.1f} mNm Pw {o['P_wings']:.1f} Pbatt {o['P_batt']:.1f} W eta {o['eta_sys']:.2f}", flush=True)
