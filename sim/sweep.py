"""Summarise the operating-point sweep (sim/sweep.js) into sim/sweep.json and sim/SWEEP.md.
Usage: python3 sim/sweep.py [--run]   (--run re-runs node sweep.js and sweep.js --geom first, ~40 s)"""
import sys, os, json, subprocess
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
if '--run' in sys.argv:
    subprocess.check_call(['node', os.path.join(HERE, 'sweep.js')])
    subprocess.check_call(['node', os.path.join(HERE, 'sweep.js'), '--geom'])
raw = json.load(open(os.path.join(HERE, 'sweep_raw.json')))
geom = json.load(open(os.path.join(HERE, 'sweep_geom.json')))
data = json.load(open(os.path.join(HERE, 'build_data.json')))
P = raw['points']
A = {k: np.array([p[k] for p in P]) for k in P[0] if k != 'tw'}
N = len(P)
lw = A['LW'] >= 1.05
struct = (A['rod'] <= 700) & (np.maximum(A['sRoot'], A['sD']) <= 300)
tN = A['T'] >= A['drag']            # normal-force thrust only (the model as validated)
tL = A['Tles'] >= A['drag']         # + leading-edge-suction estimate (attached flow only)
feasN, feasL = lw & struct & tN, lw & struct & tL
KEYS = ['V', 'amp', 'f', 'alpha', 'LW', 'T', 'Tles', 'drag', 'P', 'Paero', 'Pin', 'rod', 'sRoot', 'sD', 'stall', 'aMax', 'J']
def row(i): return {k: round(float(A[k][i]), 4) for k in KEYS} | {'twist_down_60_320_580': [round(v, 2) for v in P[i]['tw']]}
def ranked(mask, n=8):
    i = np.where(mask)[0]; return [row(j) for j in i[np.lexsort((A['P'][i], A['stall'][i]))][:n]]
def pareto(mask):   # non-dominated on (stall fraction, power)
    i = np.where(mask)[0]; o = i[np.lexsort((A['P'][i], A['stall'][i]))]; out, best = [], np.inf
    for j in o:
        if A['P'][j] < best - 1e-9: out.append(row(j)); best = A['P'][j]
    return out
per_speed = []
for V in raw['grid']['V']:
    m = (A['V'] == V) & lw
    e = dict(V=V, n_LW=int(m.sum()))
    if m.sum():
        e['min_stall_LW'] = round(float(A['stall'][m].min()), 3); e['min_aMax_LW'] = round(float(A['aMax'][m].min()), 1)
    for lab, mm in (('normal', feasN), ('les', feasL)):
        k = mm & (A['V'] == V); e[f'n_feasible_{lab}'] = int(k.sum())
        e[f'min_stall_feasible_{lab}'] = round(float(A['stall'][k].min()), 3) if k.sum() else None
    per_speed.append(e)
# recommended cruise: stall-free, L/W >= 1.10, LE-suction thrust >= 1.2 x drag, structure OK, min power
rob = lw & struct & (A['stall'] == 0) & (A['LW'] >= 1.10) & (A['Tles'] >= 1.2 * A['drag'])
ri = np.where(rob)[0]; rec = row(ri[np.argmin(A['P'][ri])]) if len(ri) else None
out = dict(
    layout=f"rev {data['rev']} current (build_data.json {data['built']}): {len(data['roots'])} rodded roots, 1.0 mm rods, finger rod frac {data['fingerFrac']}, E_TPU 26, areal mass {raw['mA']:.4f} kg/m2 from parts",
    grid=raw['grid'], n_points=N,
    drag_model='D = 0.5 rho V^2 (0.006 m^2 x 0.4 body+tail + 0.214 m^2 x 0.03 wing profile) = 0.5 rho V^2 x 0.00882 m^2; mass 350 g',
    thrust_models=dict(normal='horizontal component of the quasi-steady normal force (validated model)',
                       les='normal + leading-edge suction estimate: Polhamus attached-flow suction CLa sin^2(a_eff) cos(a_eff) q c along the chord, only where |a_eff| <= 18 deg (estimate, not validated)'),
    constraints='L/W >= 1.05; thrust >= drag; rod root <= 700 MPa; spar <= 300 MPa (X 40 6/4 over 4/2.5, X 310 4/2.5); rank: stall fraction (outer |a_eff| > 18 deg, X >= 400) then power',
    counts=dict(LW=int(lw.sum()), LW_struct=int((lw & struct).sum()), all_normal=int(feasN.sum()), all_les=int(feasL.sum()),
                stall_free_LW=int((lw & (A['stall'] == 0)).sum()), stall_free_all_normal=int((feasN & (A['stall'] == 0)).sum()),
                stall_free_all_les=int((feasL & (A['stall'] == 0)).sum()), robust=int(rob.sum())),
    min_stall_feasible_normal=round(float(A['stall'][feasN].min()), 4) if feasN.sum() else None,
    top_normal=ranked(feasN), top_les=ranked(feasL), pareto_normal=pareto(feasN), pareto_les=pareto(feasL),
    per_speed=per_speed, recommended=rec,
    recommended_rule='stall-free, L/W >= 1.10, LE-suction thrust >= 1.2 x drag, rod <= 700, spar <= 300; minimum power',
    baseline=row(int(np.where((A['V'] == 6) & (A['amp'] == 30) & (A['f'] == 4.5) & (A['alpha'] == 14))[0][0])),
    geometry_sensitivity=[{k: (round(v, 3) if isinstance(v, float) else v) for k, v in g.items() if k in ('op', 'fingerFrac', 'Etpu', 'midPitch', 'LW', 'stall', 'aMax', 'T', 'Tles', 'P', 'tw')} for g in geom])
# ---------------- active root feathering (sweep.js --feather)
FK = KEYS + ['fa', 'fp']
fpath = os.path.join(HERE, 'sweep_feather_raw.json')
if os.path.exists(fpath):
    FR = json.load(open(fpath)); FP = FR['points']
    B = {k: np.array([p[k] for p in FP]) for k in FP[0] if k != 'tw'}
    def frow(i): return {k: round(float(B[k][i]), 4) for k in FK} | {'twist_down_60_320_580': [round(v, 2) for v in FP[i]['tw']]}
    flw = B['LW'] >= 1.05; fst = (B['rod'] <= 700) & (np.maximum(B['sRoot'], B['sD']) <= 300); fea = B['fa'] > 0
    fN = flw & fst & (B['T'] >= B['drag']) & fea; fL = flw & fst & (B['Tles'] >= B['drag']) & fea
    def best(mask, n=8):
        i = np.where(mask)[0]; return [frow(j) for j in i[np.lexsort((B['P'][i], B['stall'][i]))][:n]]
    low = []
    for V in FR['grid']['V']:
        e = dict(V=V)
        for lab, mm in (('normal', fN), ('les', fL)):
            k = mm & (B['V'] == V)
            e[f'n_{lab}'] = int(k.sum()); e[f'min_stall_{lab}'] = round(float(B['stall'][k].min()), 3) if k.sum() else None
            e[f'n_stallfree_{lab}'] = int((k & (B['stall'] == 0)).sum())
        k = flw & fea & (B['V'] == V); e['min_stall_LW_only'] = round(float(B['stall'][k].min()), 3) if k.sum() else None
        k2 = flw & fst & fea & (B['V'] == V) & (B['stall'] == 0)
        if k2.sum():
            e['best_TmD_normal'] = round(float((B['T'] - B['drag'])[k2].max()), 3); e['best_TmD_les'] = round(float((B['Tles'] - B['drag'])[k2].max()), 3)
        low.append(e)
    out['feather'] = dict(
        model='theta_f(t) = theta0 cos(omega t + psi) added to the root incidence (rigid whole-wing pitch about the spar axis); flap phi = A cos(omega t); nose-down peak at t/T = (180 - psi)/360 (psi 90 = mid-downstroke). Servo torque and power not modelled.',
        grid=FR['grid'], n_points=len(FP),
        counts=dict(all_normal=int(fN.sum()), stallfree_normal=int((fN & (B['stall'] == 0)).sum()), all_les=int(fL.sum()), stallfree_les=int((fL & (B['stall'] == 0)).sum())),
        best_normal=best(fN), best_les=best(fL), per_speed=low,
        recommended=(frow(np.where(fN & (B['stall'] == 0))[0][np.argmin(B['P'][fN & (B['stall'] == 0)])]) if (fN & (B['stall'] == 0)).any() else None))
json.dump(out, open(os.path.join(HERE, 'sweep.json'), 'w'), indent=1)

# ---------------- SWEEP.md
def tbl(rows, extra=False):
    h = '| V m/s | stroke ± ° | f Hz | incidence ° | L/W | T normal N | T +LES N | drag N | stall % | max α_eff ° | power W | rod MPa | spar X40 / X310 MPa | J |\n|' + '---|' * 14 + '\n'
    return h + ''.join(f"| {r['V']} | {r['amp']} | {r['f']} | {r['alpha']} | {r['LW']:.3f} | {r['T']:.3f} | {r['Tles']:.3f} | {r['drag']:.3f} | {r['stall']*100:.0f} | {r['aMax']:.1f} | {r['P']:.1f} | {r['rod']:.0f} | {r['sRoot']:.0f} / {r['sD']:.0f} | {r['J']:.2f} |\n" for r in rows)
c = out['counts']; b = out['baseline']
md = f"""# SOPDU wing: operating-point sweep (rev {data['rev']} current layout)

Model: `sim/model.js` (the validated port of `analysis/sanity.py` / `revC_twist.py`) on the rev {data['rev']} layout as built ({out['layout']}). Geometry unchanged. {N} points: V 5 to 12 m/s (0.5), stroke ±15 to 35° (2.5), f 3 to 6 Hz (0.25), root incidence 6 to 16° (0.5). Reproduce: `node sim/sweep.js && node sim/sweep.js --geom && python3 sim/sweep.py`. All points: `sim/sweep_raw.json`. Summary: `sim/sweep.json`.

**Drag (stated assumption).** {out['drag_model']}. That is 0.19 N at 6 m/s and 0.71 N at 11.5 m/s.
**Thrust.** "Normal" is what the model computes: the horizontal component of the normal force. "+LES" adds an estimated leading-edge suction, CLα sin²α cosα q c along the chord, counted only where |α_eff| ≤ 18° (attached flow). It is an estimate and has not been validated.
**Constraints.** {out['constraints']}.

## Bottom line

- **No operating point is stall-free with the model's own thrust.** Out of {c['all_normal']} points that meet every constraint with normal-force thrust, the lowest stall fraction is {out['min_stall_feasible_normal']*100:.0f} % of the cycle (at 11 to 12 m/s and 6° incidence). Feasible points reach down to {min(e['V'] for e in per_speed if e['n_feasible_normal'])} m/s, where at least {[e for e in per_speed if e['n_feasible_normal']][0]['min_stall_feasible_normal']*100:.0f} % of the cycle is stalled.
- **Stall-free flight with L/W ≥ 1.05 exists only from 9.5 m/s up** ({c['stall_free_LW']} points). Adding thrust ≥ drag with the LE-suction estimate leaves {c['stall_free_all_les']} points, all at V ≥ 11 m/s.
- **Counts.** {c['LW']} points give L/W ≥ 1.05. {c['LW_struct']} of those also pass rod and spar stress. Adding thrust ≥ drag leaves {c['all_normal']} points with normal-force thrust and {c['all_les']} with the LE-suction estimate.
- **The 6 m/s, ±30°, 4.5 Hz, 14° baseline** has L/W {b['LW']:.3f} and is stalled for {b['stall']*100:.0f} % of the cycle (max α_eff {b['aMax']:.0f}°). Thrust is {b['T']:.3f} N (normal), or {b['Tles']:.3f} N with LE suction, against {b['drag']:.3f} N of drag. Power is {b['P']:.1f} W and rod stress {b['rod']:.0f} MPa. With normal-force thrust it fails the thrust constraint, and it fails rod stress either way. At 6 m/s the least stall at L/W ≥ 1.05 is 40 % of the cycle, and only the LE-suction estimate finds any thrust-feasible point.
- **Grid edges.** Every optimum sits on the lower edge of the grid: 6° incidence, and ±15 to 20° stroke. The excess L/W (1.2 to 1.3) at 6° means an incidence below 6° would trade lift for thrust. Extend the grid down if this direction is pursued.

## Recommended cruise point

Rule: {out['recommended_rule']}.

{tbl([rec]) if rec else 'none'}
Twist at mid-downstroke (X 60 / 320 / 580): {' / '.join(f'{v:.1f}' for v in rec['twist_down_60_320_580'])}°.

**Caveats.**
- This point depends on leading-edge suction. With normal-force thrust alone it makes {rec['T']:.3f} N against {rec['drag']:.3f} N of drag. Bench-check thrust before trusting it.
- It is a fast cruise for a 350 g bird (41 km/h, gull-like). The reduced frequency k = π f c / V ≈ {np.pi*rec['f']*0.2/rec['V']:.2f}, which is the regime where quasi-steady is least wrong.
- Max outer α_eff {rec['aMax']:.1f}° is in the 15 to 18° amber band.

## Top 8: all constraints, normal-force thrust (ranked by stall fraction, then power)
{tbl(out['top_normal'])}
## Top 8: all constraints, thrust with LE-suction estimate
{tbl(out['top_les'])}
## Pareto front (stall fraction vs power), normal-force thrust
{tbl(out['pareto_normal'])}
## By speed (L/W ≥ 1.05)
| V | points L/W≥1.05 | min stall % | min max-α_eff ° | feasible (normal) | min stall % (normal) | feasible (+LES) | min stall % (+LES) |
|---|---|---|---|---|---|---|---|
""" + ''.join(f"| {e['V']} | {e['n_LW']} | {'' if e['n_LW']==0 else round(e['min_stall_LW']*100)} | {e.get('min_aMax_LW','')} | {e['n_feasible_normal']} | {'' if e['min_stall_feasible_normal'] is None else round(e['min_stall_feasible_normal']*100)} | {e['n_feasible_les']} | {'' if e['min_stall_feasible_les'] is None else round(e['min_stall_feasible_les']*100)} |\n" for e in per_speed) + """
## What geometry change does the model point to? (reported only; geometry not changed)

| Operating point V / ± / f / incidence | finger rod frac | E_TPU | mid pitch | L/W | stall % | max α_eff ° | twist root / mid / tip ° | T normal / +LES N | power W |
|---|---|---|---|---|---|---|---|---|---|
""" + ''.join(f"| {'/'.join(str(v) for v in g['op'])} | {g['fingerFrac']} | {g['Etpu']} | {g['midPitch']} | {g['LW']:.3f} | {g['stall']*100:.0f} | {g['aMax']:.0f} | {' / '.join(f'{v:.1f}' for v in g['tw'])} | {g['T']:.2f} / {g['Tles']:.2f} | {g['P']:.1f} |\n" for g in out['geometry_sensitivity']) + """
**Reading.** At 6 m/s the stall is set by the kinematics, not by the twist. J ≈ 1.1, so the plunge angle at the outer wing is around 50°. Removing it passively would need roughly 45° of nose-down tip twist on the downstroke, and the same amount nose-up on the upstroke. More finger compliance (finger rod fraction 0.5 or 0.3, or soft TPU) does produce 38 to 62° of tip twist, but the over-twist then pushes α_eff past -18° on the upstroke and L/W falls below 1. Opening the mid-zone pitch to 66 mm raises mid twist from 13 to 22° and leaves the outer stall unchanged.

At 8 m/s, ±15°, 3 Hz, 8°, a finger rod fraction of 0.5 cuts the stall fraction from 26 % to 7 %, but L/W drops to 0.99. Raising incidence to win the lift back costs some of that gain. So in this model, more outboard twist (lower FINGER_ROD_FRAC) helps only once J is about 2 or more.

The model's main lever is the advance ratio: fly faster, or use a smaller stroke and a lower frequency. The geometric lever is a second-order trim at that operating point. At 11.5 m/s, ±17.5°, 3.75 Hz, 6° the as-built fingers leave 3 % of the cycle stalled. FINGER_ROD_FRAC 0.5 removes it (L/W 1.12, max α_eff 13.8°, 9.6 W), but the LE-suction thrust drops to 0.64 N, short of the 0.71 N drag. A design change worth checking on the bench is a built-in (rigid) washout of about 5 to 8° at the tip. It lowers the outer geometric angle without relying on load-dependent twist. The model has no input for it yet.
"""
if 'feather' in out:
    F = out['feather']; fr = F['recommended']; fc = F['counts']
    def ftbl(rows):
        h = '| V | stroke ± | f Hz | incid. ° | θ0 ° | ψ ° | L/W | T normal / +LES N | drag N | stall % | max α_eff ° | power W | rod MPa | spar MPa |\n|' + '---|' * 14 + '\n'
        return h + ''.join(f"| {r['V']} | {r['amp']} | {r['f']} | {r['alpha']} | {r['fa']} | {r['fp']} | {r['LW']:.3f} | {r['T']:.2f} / {r['Tles']:.2f} | {r['drag']:.2f} | {r['stall']*100:.0f} | {r['aMax']:.1f} | {r['P']:.1f} | {r['rod']:.0f} | {r['sRoot']:.0f} / {r['sD']:.0f} |\n" for r in rows)
    md += f"""
## Active root feathering (servo option)

Model option: {F['model']} Grid: {F['n_points']} points. V 5 to 12 m/s (1), stroke ±15 to 35° (5), f 3 to 6 Hz (0.5), incidence 6 to 16° (2), θ0 5 to 40° (5), ψ 0 to 165° (15). Same constraints.

**Feathering is the only way the model finds stall-free flight on its own (normal-force) thrust.** {fc['stallfree_normal']} points qualify, out of {fc['all_normal']} feathered points that meet every constraint. All of them fly at V ≥ {min(e['V'] for e in F['per_speed'] if e['n_stallfree_normal'])} m/s, with θ0 20 to 25° and ψ 45 to 60°: nose-down peak just after mid-downstroke. With the LE-suction estimate, {fc['stallfree_les']} feathered points are stall-free, from {min(e['V'] for e in F['per_speed'] if e['n_stallfree_les'])} m/s up.

**Feathering removes the stall at 6 to 9 m/s, but not with thrust.** At those speeds feathering does find stall-free points with L/W ≥ 1.05 and stresses within limits. Every one of them has normal-force thrust well below drag. The amount of feathering needed to unstall the outer wing tilts the force vector aft. Best T − D by speed, stall-free:
{chr(10).join(f"- {e['V']} m/s: {e['best_TmD_normal']:+.2f} N normal, {e['best_TmD_les']:+.2f} N with LE suction" for e in F['per_speed'] if e.get('best_TmD_normal') is not None and e['V'] <= 9)}

One rigid pitch angle also cannot match a plunge angle that grows from root to tip, so unstalling the tip over-feathers the root. Least stall fraction with feathering, L/W ≥ 1.05 only (no thrust constraint), by speed: {', '.join(f"{e['V']} m/s {'-' if e['min_stall_LW_only'] is None else str(round(e['min_stall_LW_only']*100))+' %'}" for e in F['per_speed'])}.

### Best without feathering (from the main grid, normal-force thrust)
{tbl(out['top_normal'][:1])}
### Best with feathering, stall-free, normal-force thrust (min power)
{ftbl([fr]) if fr else 'none'}
Without feathering, the best point meeting every constraint on normal-force thrust is still stalled for {out['min_stall_feasible_normal']*100:.0f} % of the cycle at about 37 W. With feathering it is stall-free at {fr['P']:.1f} W (servo power excluded). At 6 m/s neither option meets the thrust constraint: feathering unstalls the wing there, but only by giving up thrust.

### Top 8 with feathering, normal-force thrust
{ftbl(F['best_normal'])}
### Top 8 with feathering, LE-suction thrust estimate
{ftbl(F['best_les'])}
"""
open(os.path.join(HERE, 'SWEEP.md'), 'w').write(md)
print(json.dumps(out['counts']), '\nrecommended', rec, '\nmin stall normal', out['min_stall_feasible_normal'])
