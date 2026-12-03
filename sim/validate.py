"""Validate the JS port (sim/model.js) against the Python quasi-steady model.

Three columns per case:
  py   = analysis/sanity.py functions (exec'd up to the first results block, no files written),
         run fresh with the rev C snapshot inputs below
  js   = sim/model.js run headless in node with the same inputs
  json = analysis/revC_twist.json as stored (rev C, written 21:07 before rev C.1)
The rev C inputs are frozen here (wingspec.py is moving to rev C.1); they reproduce
revC_twist.py's EI_C and areal mass exactly. Pass criterion: |js - py| and |js - json| <= 2 %
(json is rounded to 0.1 deg / 0.001, so small twists carry rounding error; abs 0.1 deg allowed).
Usage: python3 sim/validate.py
"""
import sys, os, json, math, subprocess, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
import wingspec as W

# ---- reference model: sanity.py up to (not including) its result runs / file writes ----
# rev D: sanity.py reads wingspec globally; the frozen rev C cases must see the rev C.3 spec (planform envelope,
# 31 g/m^2 fabric, 585 spar), so it is executed against the snapshot sim/ref/wingspec_revC3.py.
import importlib.util
_spec = importlib.util.spec_from_file_location('wingspec', os.path.join(HERE, 'ref', 'wingspec_revC3.py'))
_WC3 = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(_WC3)
_W_live = sys.modules['wingspec']; sys.modules['wingspec'] = _WC3
src = open(os.path.join(ROOT, 'analysis', 'sanity.py')).read()
src = src[:src.index('res={}')]
S = {'__name__': 'sanity_ref'}
exec(compile(src, 'sanity.py', 'exec'), S)
sys.modules['wingspec'] = _W_live

# ---- rev C snapshot (revC_twist.py with the rev C wingspec values) ----
E_CF, E_TPU = 120e3, 26.0
PANEL_MAX_ROD_C = {'P1': 1.0, 'P2': 1.0, 'P3': 0.9, 'P4': 0.7}
def vein_rod_d_B(x):
    for xb, d in [(250, 1.0), (400, 0.9), (480, 0.8), (540, 0.7), (1e9, 0.6)]:
        if x < xb: return d
def rod_d_at(x):
    if x >= 450.0: return 0.7
    return vein_rod_d_B(40.0 + 22.0 * np.floor((x - 40.0) / 22.0))
def channel_depth(rod): return math.ceil(round((rod + 0.10) / 0.2, 6)) * 0.2
def tpu_EI(b_out, h_out, b_in, z0_in, z1_in):
    A1 = b_out * h_out; c1 = h_out / 2
    A2 = b_in * (z1_in - z0_in); c2 = 0.5 * (z0_in + z1_in)
    A = A1 - A2; c = (A1 * c1 - A2 * c2) / A
    I = b_out * h_out ** 3 / 12 + A1 * (c1 - c) ** 2 - (b_in * (z1_in - z0_in) ** 3 / 12 + A2 * (c2 - c) ** 2)
    return E_TPU * I
def EI_C(x):
    d = rod_d_at(x)
    pn = 'P1' if x < 177.5 else 'P2' if x < 312.5 else 'P3' if x < 447.5 else 'P4'
    p2 = round(0.4 + channel_depth(PANEL_MAX_ROD_C[pn]), 3); top = round(p2 + 0.4, 3)
    return E_CF * np.pi * d ** 4 / 64 + tpu_EI(d + 1.0, top, d + 0.1, 0.4, p2)
def sched_d(x):
    for xb, d in [(250, 1.0), (400, 0.9), (480, 0.8), (540, 0.7), (1e9, 0.6)]:
        if x < xb: return d
def sched(x): return E_CF * np.pi * sched_d(x) ** 4 / 64
# rev C areal mass: TPU panels 23.10 g + fabric + rod cut list (BUILD_NOTES 9.3/9.4)
cut = {1.0: [107.1, 192.1, 212.9, 212.1, 211.3, 210.3, 208.4, 206.4, 204.5, 201.2, 197.8],
       0.9: [194.4, 189.3, 184.0, 184.0, 177.7, 171.1, 164.5], 0.8: [157.3, 149.1],
       0.7: [131.5, 113.7, 105.3, 88.6, 66.8, 39.7]}
rod_g = sum(S['RHO_CF'] * np.pi / 4 * d ** 2 * sum(L) for d, L in cut.items())
mA_C = (23.10 + S['m_fab'] + rod_g) * 1e-3 / (S['A_mem'] * 1e-6)
mA_an = 0.2021            # revC_twist.json mA_kgm2.analysis (rounded to 1e-4 there)

xs = np.linspace(60, 580, 27)
# analysis/revC_twist.json as written by the rev C revC_twist.py (21:07, before rev C.1 replaced it)
FROZEN = {('rev C', 12.5, 4.5): (4.0, 13.1, 8.9, 0.977), ('rev C', 12.5, 5.0): (4.2, 14.4, 10.1, 0.958),
          ('rev C', 14.0, 4.5): (4.3, 13.2, 8.7, 1.081), ('rev C', 14.0, 5.0): (4.5, 14.5, 9.9, 1.060),
          ('analysis', 12.5, 4.5): (4.0, 13.1, 17.0, 1.027), ('analysis', 12.5, 5.0): (4.2, 14.5, 19.5, 1.032)}
FROZEN_MA_C = 0.3219
def stored_case(name, f, a):
    v = FROZEN[(name, a, f)]
    return dict(twist_root=v[0], twist_mid=v[1], twist_tip=v[2], L_W=v[3])

cases = {}
for name, EIf, dfun, mA in [('rev C', EI_C, rod_d_at, mA_C), ('analysis', sched, sched_d, mA_an)]:
    for a in ((12.5, 14.0) if name == 'rev C' else (12.5,)):
        for f in (4.5, 5.0):
            cases[f'{name} | {a} deg | {f} Hz'] = dict(name=name, f=f, V=6.0, alpha_deg=a, mA=mA,
                EI=[float(EIf(x)) for x in xs], d=[float(dfun(x)) for x in xs])

geo = dict(planX=[40, 120, 180, 250, 315, 380, 450, 520, 590], planC=[210, 212, 210, 204, 194, 178, 156, 128, 96],
           membraneY0=3.5, sweepDeg=14.0, fabricGsm=31.0)
inp = dict(geo=geo, cases={k: {kk: v for kk, v in c.items() if kk != 'name'} for k, c in cases.items()},
           ei_cases={'rev C stationInputs': dict(d=[rod_d_at(x) for x in xs], Etpu=26.0, tpu=True)})
# ---- rev C.1: current analysis/revC_twist.json vs the page's derivation from the current rods json ----
sys.path.insert(0, HERE)
from build import extract_data
data = extract_data()
c1json = json.load(open(os.path.join(ROOT, 'analysis', 'revC_twist.json')))
c1_cases, c1_ref = {}, {}
if c1json.get('rev') == 'C.1' and data.get('tipModel') == 'fingers':   # rev C.1 finger layout only
    for jkey, kind, E in [('rev C.1 (E_TPU 26.0 fingers) @ 14.0 deg', 'current', 26.0), ('rev C.1 (E_TPU 9.2 fingers) @ 14.0 deg', 'current', 9.2),
                          ('rev C.1 (E_TPU 60.0 fingers) @ 14.0 deg', 'current', 60.0),
                          ('analysis schedule (0.6-1.0 rods) @ 14.0 deg', 'sched', 26.0)]:
        if jkey not in c1json['cases']: continue
        for f in (4.5, 5.0):
            k = f'{jkey.split(" @")[0]} | {f} Hz'
            c1_cases[k] = dict(kind=kind, E=E, f=f, alpha_deg=14.0, d=[float(sched_d(x)) for x in xs])
            r = c1json['cases'][jkey][str(f)]
            c1_ref[k] = dict(twist_root=r['twist'][0], twist_mid=r['twist'][1], twist_tip=r['twist'][2], L_W=r['L_W'])
inp['c1_cases'] = c1_cases; inp['data'] = data
# ---- rev D: page derivation from the current parts (gull layout, bond-window root springs) vs analysis/revD_twist.py
d_cases, d_ref = {}, {}
dj_path = os.path.join(ROOT, 'analysis', 'revD_twist.json')
if os.path.exists(dj_path) and data.get('tipModel') == 'gull':
    dj = json.load(open(dj_path))
    for k, c in dj['cases'].items():
        d_cases[k] = dict(V=c['V'], amp=c['amp'], alpha=c['alpha'], f=c['f'], roots=c['roots'])
        d_ref[k] = {q: c[q] for q in ('twist_root', 'twist_mid', 'twist_tip', 'L_W')}
    d_ref['_mA'] = dj['mA_kgm2']
inp['d_cases'] = d_cases

with tempfile.NamedTemporaryFile('w', suffix='.json', delete=False) as fh:
    json.dump(inp, fh); tmp = fh.name
js = json.loads(subprocess.check_output(['node', os.path.join(HERE, 'validate_run.js'), tmp]))
os.unlink(tmp)

rows = []; worst = 0.0
print(f"geometry  A_mem py {S['A_mem']:.1f} js {js['geom']['A_mem']:.1f} mm2 | m_fab py {S['m_fab']:.4f} js {js['geom']['m_fab']:.4f} g | "
      f"S py {S['S']:.5f} js {js['geom']['S']:.5f} m2 | mA rev C {mA_C:.4f} (json {FROZEN_MA_C})")
eij = np.array(js['ei_check']['rev C stationInputs']); eip = np.array([EI_C(x) for x in xs])
print(f"EI(x) from page stationInputs vs revC_twist EI_C: max rel diff {np.max(np.abs(eij / eip - 1)):.2e}")
hdr = f"{'case':30s} {'qty':10s} {'py':>8s} {'js':>8s} {'json':>8s} {'js/py-1':>9s} {'js/json-1':>9s}"
print(hdr); print('-' * len(hdr))
for k, c in cases.items():
    S['ALPHA0'] = np.radians(c['alpha_deg']); S['V'] = c['V']; S['mA_kgm2'] = c['mA']
    EImap = dict(zip(xs.tolist(), c['EI']))
    R = S['run'](c['f'], lambda x: EImap[float(x)])
    th = np.degrees(R['TH'][len(R['t']) // 4])
    py = dict(twist_root=th[0], twist_mid=th[13], twist_tip=th[-1], L_W=R['Lmean'] / S['WEIGHT'])
    jj = js['cases'][k]; st = stored_case(c['name'], c['f'], c['alpha_deg'])
    for q in ('twist_root', 'twist_mid', 'twist_tip', 'L_W'):
        e1 = jj[q] / py[q] - 1; e2 = jj[q] / st[q] - 1
        tol_abs = 0.1 if q.startswith('twist') else 0.001
        ok = abs(e1) <= 0.02 and (abs(e2) <= 0.02 or abs(jj[q] - st[q]) <= tol_abs * 0.51)
        worst = max(worst, abs(e1))
        rows.append(dict(case=k, qty=q, py=py[q], js=jj[q], json=st[q], d_py=e1, d_json=e2, ok=ok))
        print(f"{k:30s} {q:10s} {py[q]:8.3f} {jj[q]:8.3f} {st[q]:8.3f} {e1:+9.2e} {e2:+9.2e} {'ok' if ok else 'FAIL'}")
if c1_cases:
    k0 = next(iter(js['c1']))
    print(f"\ncurrent revC_twist.json (rev C.1/C.2 layout, nt 48) vs page derivation from parts/*_rods.json: "
          f"mA js {js['c1'][k0]['mA']:.4f} json {c1json['mA_kgm2']}, finger ratio E26 js {js['c1'][next(k for k in js['c1'] if '26.0' in k)]['fr']:.3f} "
          f"json {c1json['finger_compliance_vs_schedule']['26.0'][0]:.3f}")
    print(f"{'case':44s} {'qty':10s} {'js':>8s} {'json':>8s} {'js/json-1':>9s}")
    for k, ref in c1_ref.items():
        for q in ('twist_root', 'twist_mid', 'twist_tip', 'L_W'):
            a, b = js['c1'][k][q], ref[q]; e = a / b - 1
            ok = abs(e) <= 0.02 or abs(a - b) <= (0.051 if q.startswith('twist') else 0.0006)
            rows.append(dict(case='C.1 ' + k, qty=q, js=a, json=b, d_json=e, ok=ok))
            print(f"{k:44s} {q:10s} {a:8.3f} {b:8.3f} {e:+9.2e} {'ok' if ok else 'FAIL'}")
if d_cases:
    print(f"\nrev D: page derivation (layout 'gull', bond-window root springs, parts/*_rods.json) vs analysis/revD_twist.json; "
          f"mA js {js['d'][next(iter(js['d']))]['mA']:.5f} py {d_ref['_mA']}")
    print(f"{'case':52s} {'qty':10s} {'js':>8s} {'py':>8s} {'js/py-1':>9s}")
    for k in d_cases:
        for q in ('twist_root', 'twist_mid', 'twist_tip', 'L_W'):
            a, b = js['d'][k][q], d_ref[k][q]; e = a / b - 1 if b else 0.0
            ok = abs(e) <= 0.02 or abs(a - b) <= (0.02 if q.startswith('twist') else 0.0006)
            rows.append(dict(case='D ' + k, qty=q, js=a, py=b, d_py=e, ok=ok))
            print(f"{k:52s} {q:10s} {a:8.3f} {b:8.3f} {e:+9.2e} {'ok' if ok else 'FAIL'}")
allok = all(r['ok'] for r in rows)
print(f"\nmax |js/py - 1| = {worst:.2e};  all within 2 %: {allok}")
json.dump(dict(rows=rows, all_ok=allok, max_rel_js_py=worst), open(os.path.join(HERE, 'validation.json'), 'w'), indent=1)
sys.exit(0 if allok else 1)
