"""SOPDU stand -- data analysis: measured cycle-averaged thrust / lift / power vs sim/model.js predictions.

  python3 code/analyze.py [DATA_DIR] [--calib calib.json] [--out results_dir]
DATA_DIR holds one firmware log per run, named <run_id>.csv (ids from test_matrix.csv), plus
  cal_points.csv  (file,Fx_N,Fz_N) + the calibration logs it names   -> fits the 2x2 balance matrix
  stand_config.json (optional) -> rho, Kt, hx_delay_s, top_offset_counts, cpr, zero run map, body/tail drag
Predictions come from predictions.json (node code/predict.js).  Run predict.js again if the model changes.

Sign conventions: Fx > 0 = forward (thrust), Fz > 0 = up (lift).  Crank angle 0 = wing at top of stroke
(model t/T = 0).  Everything is averaged over an integer number of crank revolutions (index to index).
"""
import csv, json, math, os, sys, glob
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

H = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(H, '..')
args = [a for a in sys.argv[1:] if not a.startswith('--')]
opt = {sys.argv[i][2:]: sys.argv[i + 1] for i in range(1, len(sys.argv) - 1) if sys.argv[i].startswith('--')}
DATA = args[0] if args else os.path.join(ROOT, 'data')
OUT = opt.get('out', os.path.join(DATA, 'results'))
os.makedirs(OUT, exist_ok=True)

CFG = dict(rho=1.19, Kt=0.259, hx_delay_s=0.00625, cpr=537.7, top_offset_counts=0.0, zero={}, body_tail_SCD=0.006 * 0.4,
           weight_N=0.350 * 9.81, S_wing=0.214, AR=6.7, e_range=[0.7, 0.85, 0.95], sys_floor_N=0.02, ripple_flag_pct=8.0)
if os.path.exists(os.path.join(DATA, 'stand_config.json')):
    CFG.update(json.load(open(os.path.join(DATA, 'stand_config.json'))))
CLA = 2 * math.pi * CFG['AR'] / (CFG['AR'] + 2)

def read_matrix():
    rows = [l for l in open(os.path.join(ROOT, 'test_matrix.csv')) if not l.startswith('#')]
    return {r['id']: r for r in csv.DictReader(rows)}
MAT = read_matrix()
PRED = {p['id']: p for p in json.load(open(os.path.join(ROOT, 'predictions.json')))['points']}

def load_log(path):
    d = {k: [] for k in 'TLEAXM'}
    for line in open(path):
        if not line or line[0] not in d or line[1] != ',':
            continue
        f = line.strip().split(',')
        d[f[0]].append([float(x) for x in f[1:]])
    out = {k: np.array(v) if v else np.zeros((0, 4)) for k, v in d.items()}
    for k in out:                               # unwrap the 32-bit micros() counter
        if len(out[k]):
            t = out[k][:, 0]; t = np.unwrap(t * 2 * np.pi / 2 ** 32) * 2 ** 32 / (2 * np.pi); out[k][:, 0] = t * 1e-6
    return out

# ---------------- calibration: [Fx, Fz] = C @ [rawT, rawL] + b ----------------
def fit_calibration():
    cp = os.path.join(DATA, 'cal_points.csv')
    if not os.path.exists(cp):
        return json.load(open(os.path.join(DATA, 'calib.json')))
    A, Y = [], []
    for r in csv.DictReader(open(cp)):
        lg = load_log(os.path.join(DATA, r['file']))
        A.append([lg['T'][:, 1].mean(), lg['L'][:, 1].mean(), 1.0]); Y.append([float(r['Fx_N']), float(r['Fz_N'])])
    A, Y = np.array(A), np.array(Y)
    sol, *_ = np.linalg.lstsq(A, Y, rcond=None)
    res = Y - A @ sol
    cal = dict(C=sol[:2].T.tolist(), b=sol[2].tolist(), n=len(Y), rms_residual_N=np.sqrt((res ** 2).mean(0)).tolist(),
               crosstalk=[float(sol[1, 0] / sol[0, 0]), float(sol[0, 1] / sol[1, 1])])
    json.dump(cal, open(os.path.join(OUT, 'calib_fit.json'), 'w'), indent=1)
    return cal
CAL = fit_calibration()
C = np.array(CAL['C'])

# ---------------- one run -> cycle means, phase averages ----------------
def crank_angle(lg, enc, t):
    """angle from wing-top (rad, unwrapped) for encoder counts; top = index count + offset"""
    X = lg['X']
    if not len(X):
        return None
    k = np.clip(np.searchsorted(X[:, 0], t) - 1, 0, len(X) - 1)
    return 2 * np.pi * (enc - X[k, 1] - CFG['top_offset_counts']) / CFG['cpr'] + 2 * np.pi * k

def run_stats(rid):
    p = os.path.join(DATA, rid + '.csv')
    if not os.path.exists(p):
        return None
    lg = load_log(p); T, L = lg['T'], lg['L']
    X = lg['X']; out = dict(id=rid)
    if len(X) >= 3:                                         # flapping: integer revolutions between index edges
        t0, t1 = X[0, 0], X[-1, 0]; ncyc = len(X) - 1
        edges = X[:, 0]
    else:                                                   # locked / static: whole record in 8 blocks
        t0, t1 = max(T[0, 0], L[0, 0]), min(T[-1, 0], L[-1, 0]); ncyc = 0
        edges = np.linspace(t0, t1, 9)
    dly = CFG['hx_delay_s']
    def blockmeans(arr):
        tt = arr[:, 0] - dly
        return np.array([arr[(tt >= a) & (tt < b), 1].mean() for a, b in zip(edges[:-1], edges[1:])])
    bT, bL = blockmeans(T), blockmeans(L)
    F = (C @ np.vstack([bT, bL])).T + np.array(CAL['b'])     # per-block [Fx, Fz]
    out.update(ncyc=ncyc, nblk=len(F), Fx=F[:, 0].mean(), Fz=F[:, 1].mean(),
               Fx_se=F[:, 0].std(ddof=1) / math.sqrt(len(F)), Fz_se=F[:, 1].std(ddof=1) / math.sqrt(len(F)),
               Fx_drift=float(np.polyfit(np.arange(len(F)), F[:, 0], 1)[0] * len(F)))
    if ncyc:
        f_meas = ncyc / (t1 - t0); out['f_meas'] = f_meas
        # crank speed ripple from the encoder samples carried on the T rows
        tt = T[:, 0]; th = crank_angle(lg, T[:, 2], tt); m = (tt > t0) & (tt < t1)
        w = np.gradient(th[m], tt[m]); out['ripple_pct'] = float(50 * (np.percentile(w, 99) - np.percentile(w, 1)) / w.mean())
        # phase averages (36 bins), delay-corrected angle
        nb = 36; ph = {}
        for k, arr in (('T', T), ('L', L)):
            tt = arr[:, 0]; a = crank_angle(lg, arr[:, 2], tt) - 2 * np.pi * f_meas * dly
            mm = (tt > t0) & (tt < t1); b = ((a[mm] % (2 * np.pi)) / (2 * np.pi) * nb).astype(int) % nb
            v = np.array([arr[mm, 1][b == i].mean() if (b == i).any() else np.nan for i in range(nb)])
            ok = ~np.isnan(v); ph[k] = np.interp(np.arange(nb), np.arange(nb)[ok], v[ok], period=nb)
        Fp = (C @ np.vstack([ph['T'], ph['L']])).T + np.array(CAL['b'])
        out['phase'] = dict(t_over_T=((np.arange(nb) + 0.5) / nb).tolist(), Fx=Fp[:, 0].tolist(), Fz=Fp[:, 1].tolist())
        out['Fx_angmean'], out['Fz_angmean'] = float(Fp[:, 0].mean()), float(Fp[:, 1].mean())   # equal weight per crank angle
    E = lg['E']
    if len(E):
        m = (E[:, 0] >= t0) & (E[:, 0] <= t1)
        out.update(V_bus=E[m, 1].mean() * 1e-3, I=E[m, 2].mean() * 1e-3, P_el=(E[m, 1] * E[m, 2]).mean() * 1e-6)
    A = lg['A']
    if len(A):
        m = (A[:, 0] >= t0) & (A[:, 0] <= t1)
        dp = A[m, 1].mean(); out['V_air'] = math.sqrt(max(dp, 0) * 2 / CFG['rho']); out['V_air_sd'] = float(np.std(np.sqrt(np.clip(A[m, 1], 0, None) * 2 / CFG['rho'])))
    return out

runs = {rid: r for rid in MAT if (r := run_stats(rid))}
if not runs:
    sys.exit(f'no run logs found in {DATA}')
print(f'{len(runs)} runs loaded from {DATA}')

# ---------------- zero, tare ----------------
def zero_of(rid):
    z = runs.get(CFG['zero'].get(rid, 'Z0'))
    return (z['Fx'], z['Fz']) if z else (0.0, 0.0)
for rid, r in runs.items():
    zx, zz = zero_of(rid); r['X'] = r['Fx'] - zx; r['Z'] = r['Fz'] - zz
    r['V'] = r.get('V_air', float(MAT[rid]['V_ms']))
tare = [(r['V'], r['X']) for rid, r in runs.items() if MAT[rid]['config'] == 'no_wing' and r['V'] > 0]
k_tare = (sum(x * v * v for v, x in tare) / sum(v ** 4 for v, x in tare)) if tare else 0.0      # X_tare = k V^2 (k < 0)
for r in runs.values():
    r['X_tare'] = k_tare * r['V'] ** 2; r['Xc'] = r['X'] - r['X_tare']                          # wing-only X

# ---------------- drive power: I0(f) from bare drive, P_mech = Kt (I - I0) omega ----------------
bare = sorted((r['f_meas'], r['I']) for rid, r in runs.items() if MAT[rid]['config'] == 'bare_drive' and 'I' in r and 'f_meas' in r)
def I0(f):
    return float(np.interp(f, [b[0] for b in bare], [b[1] for b in bare])) if bare else 0.0
for r in runs.values():
    if 'I' in r and 'f_meas' in r:
        r['P_mech'] = CFG['Kt'] * (r['I'] - I0(r['f_meas'])) * 2 * math.pi * r['f_meas']
dummy = sorted((r['f_meas'], r['P_mech']) for rid, r in runs.items() if MAT[rid]['config'] == 'dummy' and 'P_mech' in r)

# ---------------- comparisons ----------------
res = dict(config=CFG, calibration=CAL, k_tare_N_per_ms2=k_tare, points=[], les_pairs=[])
for rid, r in runs.items():
    m = MAT[rid]; p = PRED.get(rid, {})
    row = dict(id=rid, series=m['series'], config=m['config'], V=round(r['V'], 2), f=float(m['f_hz']), amp=float(m['amp_deg']), inc=float(m['incidence_deg']),
               L_meas=round(r['Z'], 4), L_se=round(r['Fz_se'], 4), X_meas=round(r['Xc'], 4), X_se=round(r['Fx_se'], 4),
               L_model=p.get('L_N'), T_normal_model=p.get('T_normal_N'), T_les_model=p.get('T_les_N'),
               ripple_pct=round(r.get('ripple_pct', 0), 1), f_meas=round(r.get('f_meas', 0), 3))
    if 'Fx_angmean' in r:          # time mean - crank-angle mean: how much the crank-speed ripple weights the average
        row.update(dX_time_minus_angle=round(r['Fx'] - r['Fx_angmean'], 4), dL_time_minus_angle=round(r['Fz'] - r['Fz_angmean'], 4))
    if 'P_mech' in r:
        row.update(P_el=round(r['P_el'], 2), P_mech=round(r['P_mech'], 2), P_aero_model=p.get('P_aero_W'))
        if dummy and m['config'] == 'wing':
            row['P_aero_meas'] = round(r['P_mech'] - float(np.interp(r['f_meas'], [d[0] for d in dummy], [d[1] for d in dummy])), 2)
    res['points'].append(row)

# leading-edge suction: delta-X (flap - locked, same V and incidence) = dTn + s * dS
pairs = []
for rid, m in MAT.items():
    if m['pair_id'] and rid in runs and m['pair_id'] in runs and m['config'] == 'wing':
        a, b = runs[rid], runs[m['pair_id']]; pa, pb = PRED[rid], PRED[m['pair_id']]
        dX = a['Xc'] - b['Xc']; se = math.hypot(a['Fx_se'], b['Fx_se'])
        dTn = pa['T_normal_N'] - pb['T_normal_N']; dS = pa['suction_N'] - pb['suction_N']
        pairs.append(dict(id=rid, V=round(a['V'], 2), f=float(m['f_hz']), amp=float(m['amp_deg']), inc=float(m['incidence_deg']),
                          dX_meas=round(dX, 4), dX_se=round(se, 4), dX_model_normal=round(dTn, 4), dX_model_les=round(dTn + dS, 4),
                          s_point=round((dX - dTn) / dS, 3) if abs(dS) > 0.05 else None, ripple_pct=round(a.get('ripple_pct', 0), 1)))
if pairs:
    sig = np.array([math.hypot(q['dX_se'], CFG['sys_floor_N']) for q in pairs])
    y = np.array([q['dX_meas'] - q['dX_model_normal'] for q in pairs]); x = np.array([q['dX_model_les'] - q['dX_model_normal'] for q in pairs])
    w = 1 / sig ** 2; s = float((w * x * y).sum() / (w * x * x).sum()); s_se = float(1 / math.sqrt((w * x * x).sum()))
    chi2 = float((w * (y - s * x) ** 2).sum() / max(len(y) - 1, 1))
    res['les_fit'] = dict(s=round(s, 3), s_se=round(s_se, 3), s_se_scaled=round(s_se * math.sqrt(max(chi2, 1)), 3), reduced_chi2=round(chi2, 2), n=len(y),
                          meaning='s = fraction of the model LE-suction estimate that the wing actually delivers (0 = normal-force-only model, 1 = full estimate)')
    # what the cruise point needs: T_normal + s*suction >= drag (SWEEP.md), at 12/20/3.5/6
    c = PRED.get('C5')
    if c:
        res['les_fit']['s_needed_for_cruise'] = round((c['drag_model_N'] - c['T_normal_N']) / c['suction_N'], 3)
    res['les_pairs'] = pairs

# static polar: CD = CD0 + K CL^2 -> steady suction recovery
pol = [(r['Z'], -r['Xc'], r['V']) for rid, r in runs.items() if MAT[rid]['series'] == 'static_polar']
if len(pol) >= 4:
    q = np.array([0.5 * CFG['rho'] * v * v * CFG['S_wing'] for _, _, v in pol]); CL = np.array([l for l, _, _ in pol]) / q; CD = np.array([d for _, d, _ in pol]) / q
    K, CD0 = np.polyfit(CL ** 2, CD, 1)
    a_inc = np.array([float(MAT[rid]['incidence_deg']) for rid in runs if MAT[rid]['series'] == 'static_polar'])
    sl = np.polyfit(np.radians(a_inc), CL, 1)
    ids = [rid for rid in runs if MAT[rid]['series'] == 'static_polar']
    qm = np.array([0.5 * 1.225 * float(MAT[rid]['V_ms']) ** 2 * CFG['S_wing'] for rid in ids])
    slm = np.polyfit(np.radians(a_inc), np.array([PRED[rid]['L_N'] for rid in ids]) / qm, 1)
    Aj = np.array([[PRED[rid]['suction_N'], -0.5 * CFG['rho'] * runs[rid]['V'] ** 2 * CFG['S_wing']] for rid in ids])
    yj = np.array([runs[rid]['Xc'] - PRED[rid]['T_normal_N'] for rid in ids])
    (s_st, cd0_st), *_ = np.linalg.lstsq(Aj, yj, rcond=None)
    res['static_polar'] = dict(CD0=round(CD0, 4), K=round(K, 4), CLa_meas=round(sl[0], 3), CLa_model_effective=round(slm[0], 3), CLa_2D_AR=round(CLA, 3),
                               alpha0_deg=round(-math.degrees(sl[1] / sl[0]), 2), s_static_modelfit=round(float(s_st), 3), CD0_modelfit=round(float(cd0_st), 4),
                               s_static={str(e): round((1 / CLA - K) / (1 / CLA - 1 / (math.pi * e * CFG['AR'])), 3) for e in CFG['e_range']},
                               note='s_static_modelfit: X_locked = T_normal + s*suction - CD0 q S over the polar (the model has no induced drag, so real induced drag biases it low). s_static from K: classical polar estimate (K = 1/CLa no suction, 1/(pi e AR) full suction); indicative only, the model wing twists under load.')

# cruise verdict (direct, model-free): wing X at 12 m/s flapping minus body+tail drag
if 'C5' in runs:
    r = runs['C5']; D_bt = 0.5 * CFG['rho'] * r['V'] ** 2 * CFG['body_tail_SCD']
    res['cruise_verdict'] = dict(V=round(r['V'], 2), net_thrust_N=round(r['Xc'] - D_bt, 3), se=round(r['Fx_se'], 3), body_tail_drag_N=round(D_bt, 3),
                                 L_N=round(r['Z'], 3), L_over_W=round(r['Z'] / CFG['weight_N'], 3), ripple_pct=round(r.get('ripple_pct', 0), 1),
                                 closes=bool(r['Xc'] - D_bt > 0 and r['Z'] >= CFG['weight_N']))
json.dump(res, open(os.path.join(OUT, 'results.json'), 'w'), indent=1, default=float)

# ---------------- plots ----------------
fig, ax = plt.subplots(2, 2, figsize=(12, 9))
cp = [q for q in pairs if q['f'] == 3.5 and q['amp'] == 20 and q['inc'] == 6]
if cp:
    cp.sort(key=lambda q: q['V']); V = [q['V'] for q in cp]
    a = ax[0, 0]; a.errorbar(V, [q['dX_meas'] for q in cp], [2 * q['dX_se'] for q in cp], fmt='ko', label='measured (2 SE)')
    a.plot(V, [q['dX_model_normal'] for q in cp], 'b--', label='model, normal force only (s=0)')
    a.plot(V, [q['dX_model_les'] for q in cp], 'r--', label='model + LE suction (s=1)')
    if 'les_fit' in res:
        s = res['les_fit']['s']; a.plot(V, [q['dX_model_normal'] + s * (q['dX_model_les'] - q['dX_model_normal']) for q in cp], 'g-', label=f's fit = {s:.2f}')
    a.set_xlabel('V m/s'); a.set_ylabel('delta X = X(flap) - X(locked)  N'); a.set_title('3.5 Hz, +-20 deg, 6 deg: thrust increment'); a.legend(fontsize=8); a.grid(alpha=.3)
fp = sorted([q for q in pairs if abs(q['V'] - 12) < 1 and q['amp'] == 20 and q['inc'] == 6], key=lambda q: q['f'])
if fp:
    a = ax[0, 1]; F = [q['f'] for q in fp]
    a.errorbar(F, [q['dX_meas'] for q in fp], [2 * q['dX_se'] for q in fp], fmt='ko', label='measured')
    a.plot(F, [q['dX_model_normal'] for q in fp], 'b--', label='s=0'); a.plot(F, [q['dX_model_les'] for q in fp], 'r--', label='s=1')
    a.set_xlabel('f Hz'); a.set_title('12 m/s, +-20 deg: frequency sweep'); a.legend(fontsize=8); a.grid(alpha=.3)
if 'C5' in runs and 'phase' in runs['C5']:
    a = ax[1, 0]; ph = runs['C5']['phase']; p = PRED['C5']['phase']; tt = np.array(ph['t_over_T'])
    zx, zz = zero_of('C5')
    dm = runs.get('M3', {}).get('phase')
    inert = np.array(dm['Fz']) - zero_of('M3')[1] if dm else np.interp(tt, p['t_over_T'], p['Finertial_z_N'], period=1)
    a.plot(tt, np.array(ph['Fz']) - zz - inert, 'k.-', label='Fz measured - inertia (' + ('dummy run' if dm else 'model') + ')')
    a.plot(p['t_over_T'], p['Lz_N'], 'b-', label='model Lz')
    a.plot(tt, np.array(ph['Fx']) - zx - runs['C5']['X_tare'], 'm.-', label='Fx measured')
    s = res.get('les_fit', {}).get('s', 1.0)
    a.plot(p['t_over_T'], np.array(p['Fx_normal_N']) + s * np.array(p['Fx_suction_N']), 'r-', label=f'model Fx (s={s:.2f})')
    a.set_xlabel('t/T (0 = wing top)'); a.set_ylabel('N'); a.set_title('C5 phase average (12 m/s, 3.5 Hz)'); a.legend(fontsize=7); a.grid(alpha=.3)
pw = [x for x in res['points'] if 'P_aero_meas' in x and x['P_aero_model'] is not None and x['V'] > 1]
if pw:
    a = ax[1, 1]; a.plot([x['P_aero_model'] for x in pw], [x['P_aero_meas'] for x in pw], 'ko')
    mx = max(max(x['P_aero_model'] for x in pw), 1); a.plot([0, mx], [0, mx], 'k:')
    a.set_xlabel('model P_aero W'); a.set_ylabel('measured Kt(I-I0)w - dummy  W'); a.set_title('aerodynamic power'); a.grid(alpha=.3)
if os.path.exists(os.path.join(DATA, 'README_SYNTHETIC.txt')):
    fig.suptitle('SYNTHETIC SELF-TEST DATA (generated from the model, not measurements)', color='red')
ax[1, 0].set_title(ax[1, 0].get_title() + '\n(Fx measured includes wing profile drag; model Fx does not)', fontsize=9)
plt.tight_layout(); plt.savefig(os.path.join(OUT, 'comparison.png'), dpi=110)

# ---------------- text summary ----------------
L = ['# Stand results vs model', f'data: {os.path.abspath(DATA)}', '']
if os.path.exists(os.path.join(DATA, 'README_SYNTHETIC.txt')):
    L += ['**SYNTHETIC SELF-TEST DATA -- generated from the model, not measurements.**', '']
if 'les_fit' in res:
    f = res['les_fit']
    L += [f"**LE-suction recovery s = {f['s']:.2f} +- {f['s_se_scaled']:.2f}** (n {f['n']}, reduced chi2 {f['reduced_chi2']}). "
          f"Cruise 12/+-20/3.5/6 needs s >= {f.get('s_needed_for_cruise')} under the SWEEP.md drag assumption.", '']
if 'cruise_verdict' in res:
    c = res['cruise_verdict']
    L += [f"**Cruise check (model-free):** net thrust {c['net_thrust_N']:+.3f} +- {c['se']:.3f} N after {c['body_tail_drag_N']:.3f} N body+tail drag; L/W {c['L_over_W']:.2f}; crank ripple {c['ripple_pct']}% -> closes: {c['closes']}", '']
if 'static_polar' in res:
    L += ['static polar: ' + json.dumps(res['static_polar']), '']
L += ['| pair | V | f | amp | inc | dX meas | +-SE | model s=0 | model s=1 | s(point) | ripple % |', '|---|---|---|---|---|---|---|---|---|---|---|']
for q in pairs:
    L.append(f"| {q['id']} | {q['V']} | {q['f']} | {q['amp']} | {q['inc']} | {q['dX_meas']:.3f} | {q['dX_se']:.3f} | {q['dX_model_normal']:.3f} | {q['dX_model_les']:.3f} | {q['s_point']} | {q['ripple_pct']} |")
flag = [q['id'] for q in pairs if q['ripple_pct'] > CFG['ripple_flag_pct']]
if flag:
    L += ['', f"crank speed ripple > {CFG['ripple_flag_pct']}% on {flag}: model assumes sinusoidal flapping in time; treat those points as +-10% on the flapping part."]
open(os.path.join(OUT, 'results.md'), 'w').write('\n'.join(L) + '\n')
print('\n'.join(L[:8]))
