"""Servo feasibility at the sim best feathered point, from feather_loads.json (model torque history).
Linear DC-motor torque-speed line through the vendor (stall torque, no-load speed) point, lever ratio k = servo angle / feather angle.
Feasible if k*|thd| <= w0*(1-|T|/(k*Ts)) at every phase.  Electrical power: ideal PM motor + gear efficiency eta (assumed)."""
import json, math, numpy as np, sys
H = '/home/rscl/sopdu-wing/improve/06_feather/'
KGCM = 0.0980665   # N m per kgf cm
# vendor specs (cited in REPORT.md): name: (V, kgf cm, s/60deg, mass g)
SERVOS = {
  'KST X08 V6.0 @8.4V':      (8.4, 2.8, 0.09, 8.0),
  'KST X08 Plus V2.0 @8.4V': (8.4, 5.3, 0.09, 9.0),
  'KST X08 Plus V2.0 @7.4V': (7.4, 4.85, 0.12, 9.0),
  'MKS HV75K @8.2V':         (8.2, 3.3, 0.09, 7.5),
  'KST X10 Mini/X10-710 @8.4V': (8.4, 7.5, 0.10, 23.0),
  'EMAX ES9251 II @4.8V':    (4.8, 3.75 / 13.887, 0.08, 4.0),   # 3.75 oz in
}
ETA = 0.6   # gear+motor non-ideality folded into one factor (assumption)

def check(fn, scale=1.0):
    d = json.load(open(H + fn)); T = np.array(d['T']) * scale; thd = np.array(d['thd'])
    rows = []
    for name, (V, kg, s60, m) in SERVOS.items():
        Ts = kg * KGCM; w0 = math.radians(60) / s60
        best = None
        for k in np.linspace(0.3, 3.0, 271):
            need = k * np.abs(thd); avail = w0 * (1 - np.abs(T) / (k * Ts))
            margin = np.min(avail - need) / w0          # fraction of no-load speed spare at the worst phase
            if best is None or margin > best[1]: best = (k, margin)
        k = best[0]; Tm = T / k; w = k * thd
        Pel = np.maximum(Tm ** 2 * w0 / (ETA * Ts) + Tm * w / ETA, 0)     # copper loss + shaft power, no regen
        rows.append(dict(servo=name, mass_g=m, Ts_Nm=Ts, w0_rad_s=w0, k_best=round(k, 3), servo_amp_deg=round(k * d['th0'], 1),
                         speed_margin=round(best[1], 3), feasible=bool(best[1] > 0),
                         Pel_mean_W=round(float(Pel.mean()), 2), Pel_peak_W=round(float(Pel.max()), 2),
                         Tservo_peak_Nm=round(float(np.abs(Tm).max()), 3)))
    return rows

if __name__ == '__main__':
    out = {}
    for fn, sc, tag in (('feather_loads.json', 1.0, 'nominal 11 m/s'), ('feather_loads.json', 0.4410 / 0.1676, 'envelope 11 m/s (x2.63)'),
                        ('fl_12.json', 1.0, '12 m/s psi45'), ('fl_10.json', 1.0, '10 m/s 5 Hz th25')):
        out[tag] = check(fn, sc)
        print('==', tag)
        for r in out[tag]: print(r)
    json.dump(out, open(H + 'servo_check.json', 'w'), indent=1)
