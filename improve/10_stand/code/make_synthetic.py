"""PIPELINE SELF-TEST ONLY -- writes SYNTHETIC firmware-format logs generated from the model itself
(predictions.json) with a chosen suction recovery s_true, a known balance matrix, cross-talk, HX711
noise + 12.5 ms averaging, zero drift, crank-speed ripple and a pitot.  These are NOT measurements.
  python3 code/make_synthetic.py [s_true] [out_dir] [ripple_pct]
then  python3 code/analyze.py <out_dir>   must return s ~= s_true."""
import csv, json, math, os, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(H, '..')
S_TRUE = float(sys.argv[1]) if len(sys.argv) > 1 else 0.5
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(ROOT, 'data', 'SYNTHETIC_selftest')
RIP = float(sys.argv[3]) if len(sys.argv) > 3 else 10.0
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(7)
PRED = {p['id']: p for p in json.load(open(os.path.join(ROOT, 'predictions.json')))['points']}
MAT = list(csv.DictReader([l for l in open(os.path.join(ROOT, 'test_matrix.csv')) if not l.startswith('#')]))
RHO, CPR, TOP_OFF = 1.19, 537.7, 41.0
# true balance: counts = A @ [Fx, Fz] + c0 ; TAL220B 5 kg ~43.7k counts/N, TAL220 10 kg ~21.9k counts/N at 3.3 V, 2-3 % cross-talk
A = np.array([[43700.0, 900.0], [-500.0, 21900.0]]); c0 = np.array([120000.0, -300000.0])
PRELOAD = -9.0          # N, floating mass on the lift cell
NOISE = 300.0           # counts rms per sample
KT, I0 = 0.259, lambda f: 0.25 + 0.06 * f
open(os.path.join(OUT, 'README_SYNTHETIC.txt'), 'w').write(
    f'SYNTHETIC DATA for pipeline self-test (code/make_synthetic.py), s_true={S_TRUE}, ripple={RIP}%. Not measurements.\n')

def forces(pid, cfg, V, th):
    """Fx, Fz (N) as functions of crank angle from top (rad); wing-only + tare + preload"""
    ph = (th / (2 * np.pi)) % 1.0
    tare = -0.5 * RHO * V * V * 0.003                               # stand + fixture drag
    if cfg == 'no_wing':
        return np.full_like(th, tare), np.full_like(th, PRELOAD + 0.0)
    if cfg in ('bare_drive',):
        return np.zeros_like(th), np.full_like(th, PRELOAD)
    p = PRED[pid]
    if cfg == 'dummy':
        fin = np.interp(ph, p_inert['t_over_T'], p_inert['Finertial_z_N'], period=1) * (float(p['f_hz']) / 3.5) ** 2 if p['f_hz'] else 0 * th
        return np.zeros_like(th), PRELOAD + fin
    D0 = 0.5 * RHO * V * V * 0.214 * 0.03                              # wing profile drag (true)
    if 'phase' not in p or not p['amp_deg']:
        return np.full_like(th, p['T_normal_N'] + S_TRUE * p['suction_N'] - D0 + tare), np.full_like(th, PRELOAD + p['L_N'])
    q = p['phase']; tt = q['t_over_T']
    fx = np.interp(ph, tt, q['Fx_normal_N'], period=1) + S_TRUE * np.interp(ph, tt, q['Fx_suction_N'], period=1) - D0 + tare
    fz = np.interp(ph, tt, q['Lz_N'], period=1) + np.interp(ph, tt, q['Finertial_z_N'], period=1) + PRELOAD
    return fx, fz
p_inert = PRED['C5']['phase']        # inertial history at 3.5 Hz / +-20 (scaled by f^2 for other f)

def write_run(name, cfg, V, f, dur, pid=None, Fx_const=None, Fz_const=None, drift=0.0):
    fs = 80.0; t_end = dur
    th_of = (lambda t: 2 * np.pi * f * t + (RIP / 100) * np.sin(2 * np.pi * f * t + 0.7)) if f else (lambda t: 0 * t + np.pi / 2)
    rows = [f'#SYNTHETIC selftest s_true={S_TRUE}', f'#RUN {name}']
    def F_at(t):
        if Fx_const is not None:
            return np.full_like(t, Fx_const), np.full_like(t, Fz_const)
        return forces(pid, cfg, V, th_of(t))
    for ch, k, t0 in (('T', 0, rng.uniform(0, 1 / fs)), ('L', 1, rng.uniform(0, 1 / fs))):
        ts = np.arange(t0 + 0.0125, t_end, 1 / fs)
        sub = np.linspace(-0.0125, 0, 8)                               # HX711 averages over the conversion window
        Fx, Fz = F_at((ts[:, None] + sub[None, :]).ravel())
        Fx, Fz = Fx.reshape(len(ts), 8).mean(1), Fz.reshape(len(ts), 8).mean(1)
        raw = A[k, 0] * Fx + A[k, 1] * Fz + c0[k] + drift * A[k, 0] * ts / dur + rng.normal(0, NOISE, len(ts))
        enc = np.round(th_of(ts) / (2 * np.pi) * CPR + TOP_OFF).astype(int)
        rows += [f'{ch},{int(t * 1e6) % 2**32},{int(r)},{e}' for t, r, e in zip(ts, raw, enc)]
    if f:                                                              # index edges: enc = theta*CPR/2pi + TOP_OFF; index fires at enc = k*CPR
        tg = np.arange(0, t_end, 1e-4); thg = th_of(tg)
        for kk in range(1, int(thg[-1] / (2 * np.pi)) + 1):
            # index fires where enc = k*CPR (so the top, k*CPR + TOP_OFF, is TOP_OFF counts later)
            ti = np.interp(2 * np.pi * kk - 2 * np.pi * TOP_OFF / CPR, thg, tg)
            rows.append(f'X,{int(ti * 1e6)},{int(round(kk * CPR))}')
    if cfg in ('wing', 'dummy', 'bare_drive') and f:
        p = PRED.get(pid, {}); om = 2 * np.pi * f
        pa = p.get('P_aero_W', 0) if cfg == 'wing' else 0
        pin = PRED[pid].get('P_inertial_norecov_W', 0) if cfg in ('wing', 'dummy') else 0
        I = I0(f) + (pa + pin) / (KT * om)
        for t in np.arange(0, t_end, 0.01):
            rows.append(f'E,{int(t * 1e6)},{int(22200 + rng.normal(0, 20))},{int(1000 * I + rng.normal(0, 30))}')
    if V > 0:
        for t in np.arange(0, t_end, 0.02):
            rows.append(f'A,{int(t * 1e6)},{0.5 * RHO * V * V + rng.normal(0, 1.0):.2f},25.0')
    rows.sort(key=lambda r: int(r.split(',')[1]) if r[0] != '#' else -1)
    open(os.path.join(OUT, name + '.csv'), 'w').write('\n'.join(rows) + '\n')

# calibration: hanging masses (Fz) and pulley loads (Fx), 10 s each, plus cross loads
cal = [('cal_0', 0, PRELOAD), ('cal_z1', 0, PRELOAD - 0.981), ('cal_z2', 0, PRELOAD - 1.962), ('cal_z5', 0, PRELOAD - 4.905),
       ('cal_xp1', 0.981, PRELOAD), ('cal_xp3', 2.943, PRELOAD), ('cal_xm1', -0.981, PRELOAD), ('cal_xm3', -2.943, PRELOAD), ('cal_xz', 1.962, PRELOAD - 1.962)]
with open(os.path.join(OUT, 'cal_points.csv'), 'w') as fh:
    fh.write('file,Fx_N,Fz_N\n')
    for n, fx, fz in cal:
        write_run(n, 'cal', 0, 0, 10, Fx_const=fx, Fz_const=fz)
        fh.write(f'{n}.csv,{fx},{fz - PRELOAD}\n')       # applied load; the preload is absorbed in the intercept
for m in MAT:
    V, f = float(m['V_ms']), float(m['f_hz'])
    write_run(m['id'], m['config'], V, f if float(m['amp_deg']) > 0 else 0, float(m['dwell_s']), pid=m['id'], drift=0.0)
json.dump(dict(rho=RHO, top_offset_counts=TOP_OFF, cpr=CPR, Kt=KT), open(os.path.join(OUT, 'stand_config.json'), 'w'))
print('synthetic logs ->', OUT)
