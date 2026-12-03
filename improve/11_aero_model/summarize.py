"""Summarise sweep_v2_raw.json / sweep_v2_feather_raw.json and plot the polars.
python3 summarize.py -> sweep_v2_summary.json, comparison.md (sweep part), polar_v1_v2.png, byspeed_v1_v2.png"""
import json, os, math
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = os.path.dirname(os.path.abspath(__file__))
J = lambda n: json.load(open(os.path.join(H, n)))

def struct(p): return p['LW'] >= 1.05 and p['rod'] <= 700 and p['sRoot'] <= 300 and p['sD'] <= 300
def feas(p, les): return struct(p) and (p['Tles'] if les else p['T']) >= p['drag']
def sfree(p): return p['stall'] == 0 and (p['sep'] is None or not (p['sep'] == p['sep']) or p['sep'] == 0)
def rec(p): return sfree(p) and p['LW'] >= 1.10 and p['Tles'] >= 1.2 * p['drag'] and p['rod'] <= 700 and p['sRoot'] <= 300 and p['sD'] <= 300
def key(p): return (p['stall'], p['P'])
def row(p, fe=False):
    s = f"| {p['V']:.0f} | {p['amp']:.0f} | {p['f']:.1f} | {p['alpha']:.0f} | "
    if fe: s += f"{p['fa']:.0f} | {p['fp']:.0f} | "
    sep = '–' if p.get('sep') is None or p['sep'] != p['sep'] else f"{100*p['sep']:.0f}"
    return s + f"{p['LW']:.3f} | {p['T']:.3f} | {p['Tles']:.3f} | {p['drag']:.3f} | {100*p['stall']:.0f} | {sep} | {p['aMax']:.1f} | {p['P']:.1f} | {p['rod']:.0f} |"
HDR = "| V | ± | f | inc | L/W | T normal | T +LES | drag | stall18 % | sep % | max α_eff | P W | rod MPa |\n|---|---|---|---|---|---|---|---|---|---|---|---|---|\n"
HDRF = "| V | ± | f | inc | θ0 | ψ | L/W | T normal | T +LES | drag | stall18 % | sep % | max α_eff | P W | rod MPa |\n|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|\n"

def fix(pts):
    for p in pts:
        if p.get('sep') is None: p['sep'] = float('nan')
    return pts

out, md = {}, []
raw = J('sweep_v2_raw.json'); P = fix(raw['points'])
models = list(raw['models'])
md.append(f"### Reduced main sweep ({len(P)//len(models)} points per model: V {raw['grid']['V'][0]}–{raw['grid']['V'][-1]} step 1, stroke ±15–35 step 5, f 3–6 step 0.5, incidence 2–16° step 1)\n")
md.append("Stall-free = outer (X ≥ 400) |α_eff| ≤ 18° all cycle (v1 metric) and, for v2, outer separation point f ≥ 0.5 all cycle.\n")
md.append("| count | " + " | ".join(models) + " |\n|---|" + "---|" * len(models) + "\n")
cnt = {}
for m in models:
    q = [p for p in P if p['model'] == m]
    cnt[m] = dict(LW=sum(p['LW'] >= 1.05 for p in q), LW_struct=sum(struct(p) for p in q), all_normal=sum(feas(p, 0) for p in q),
                  all_les=sum(feas(p, 1) for p in q), stallfree_LW=sum(sfree(p) and p['LW'] >= 1.05 for p in q),
                  stallfree_all_normal=sum(sfree(p) and feas(p, 0) for p in q), stallfree_all_les=sum(sfree(p) and feas(p, 1) for p in q),
                  recommended_rule=sum(rec(p) for p in q))
for k in cnt[models[0]]:
    md.append(f"| {k} | " + " | ".join(str(cnt[m][k]) for m in models) + " |\n")
out['counts'] = cnt
for m in models:
    q = [p for p in P if p['model'] == m]
    r = sorted([p for p in q if rec(p)], key=lambda p: p['P'])
    fn = sorted([p for p in q if feas(p, 0)], key=key)
    fl = sorted([p for p in q if feas(p, 1)], key=key)
    out[m] = dict(recommended=r[0] if r else None, best_normal=fn[:5], best_les=fl[:5])
    md.append(f"\n**{m}: recommended-rule optimum (stall-free, L/W ≥ 1.10, T+LES ≥ 1.2 D, stress; min power)**\n\n" + HDR + (row(r[0]) + "\n" if r else "| none |\n"))
    md.append(f"\n**{m}: top 3, all constraints, normal-force thrust (rank stall, power)**\n\n" + HDR + "".join(row(p) + "\n" for p in fn[:3]) + ("| none |\n" if not fn else ""))
    md.append(f"\n**{m}: top 3, all constraints, LE-suction thrust**\n\n" + HDR + "".join(row(p) + "\n" for p in fl[:3]) + ("| none |\n" if not fl else ""))
# by speed
md.append("\n**By speed: min outer stall fraction at L/W ≥ 1.05 (all), and with every constraint (normal / +LES thrust)**\n\n| V | " + " | ".join(f"{m} any | {m} normal | {m} +LES" for m in models) + " |\n|---|" + "---|" * (3 * len(models)) + "\n")
bys = {}
for V in raw['grid']['V']:
    cells = []
    for m in models:
        q = [p for p in P if p['model'] == m and p['V'] == V]
        a = [p['stall'] for p in q if p['LW'] >= 1.05]; b = [p['stall'] for p in q if feas(p, 0)]; c = [p['stall'] for p in q if feas(p, 1)]
        f = lambda v: f"{100*min(v):.0f}" if v else "–"
        cells += [f(a), f(b), f(c)]
        bys.setdefault(m, {})[V] = [min(a) if a else None, min(b) if b else None, min(c) if c else None]
    md.append(f"| {V:.0f} | " + " | ".join(cells) + " |\n")
out['byspeed'] = bys
# incidence edge
md.append("\n**Incidence of the stall-free L/W ≥ 1.05 points (grid now reaches 2°)**\n\n| model | min inc | median inc | share at inc ≤ 5° |\n|---|---|---|---|\n")
for m in models:
    a = [p['alpha'] for p in P if p['model'] == m and sfree(p) and p['LW'] >= 1.05]
    if a: md.append(f"| {m} | {min(a):.0f} | {np.median(a):.0f} | {100*np.mean(np.array(a) <= 5):.0f} % |\n")
    else: md.append(f"| {m} | – | – | – |\n")

# feathering
if os.path.exists(os.path.join(H, 'sweep_v2_feather_raw.json')):
    F = J('sweep_v2_feather_raw.json'); FP = fix(F['points']); fm = list(F['models'])
    md.append(f"\n### Reduced feathering sweep ({len(FP)//len(fm)} points per model: V 6–12 step 2, ±20–35, f 3–5, inc 4–12 step 2, θ0 5–30 step 5, ψ 0–150 step 30)\n\n| count | " + " | ".join(fm) + " |\n|---|" + "---|" * len(fm) + "\n")
    fc = {}
    for m in fm:
        q = [p for p in FP if p['model'] == m]
        fc[m] = dict(all_normal=sum(feas(p, 0) for p in q), all_les=sum(feas(p, 1) for p in q), stallfree_LW=sum(sfree(p) and p['LW'] >= 1.05 for p in q),
                     stallfree_all_normal=sum(sfree(p) and feas(p, 0) for p in q), stallfree_all_les=sum(sfree(p) and feas(p, 1) for p in q))
    for k in fc[fm[0]]: md.append(f"| {k} | " + " | ".join(str(fc[m][k]) for m in fm) + " |\n")
    out['feather_counts'] = fc
    for m in fm:
        q = [p for p in FP if p['model'] == m]
        a = sorted([p for p in q if feas(p, 0)], key=key)[:3]
        b = sorted([p for p in q if sfree(p) and feas(p, 0)], key=lambda p: p['P'])[:3]
        out.setdefault('feather', {})[m] = dict(best_normal=a, stallfree_normal=b)
        md.append(f"\n**{m} feathering: best 3 all constraints normal thrust (rank stall, power)**\n\n" + HDRF + "".join(row(p, 1) + "\n" for p in a) + ("| none |\n" if not a else ""))
        md.append(f"\n**{m} feathering: stall-free with normal thrust (min power)**\n\n" + HDRF + "".join(row(p, 1) + "\n" for p in b) + ("| none |\n" if not b else ""))
json.dump(out, open(os.path.join(H, 'sweep_v2_summary.json'), 'w'), indent=1, default=float)
open(os.path.join(H, 'sweep_comparison.md'), 'w').write("".join(md))

# polar plot
V2 = J('validation_v2.json')['polar']; R = V2['rows']; a = [r['a'] for r in R]
fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
ax[0].plot(a, [r['v1_CN'] for r in R], 'k-', lw=2, label='v1: CLa sin a cos²a + 2 sin a|sin a|')
ax[0].plot(a, [r['v2_CN'] for r in R], 'C0-', lw=2, label='v2 default (a1 15, S2 6, CD90 1.20)')
ax[0].plot(a, [r['v2_a1_12_CN'] for r in R], 'C0:', label='v2 a1 12°'); ax[0].plot(a, [r['v2_a1_18_CN'] for r in R], 'C0--', label='v2 a1 18°')
ax[0].plot(a, [r['v2_cd90_198_CN'] for r in R], 'C1-', label='v2 CD90 1.98 (2-D plate)')
ax[0].plot(a, [1.98 * math.sin(math.radians(x)) for x in a], 'C1:', lw=1, label='1.98 sin a (Hoerner 2-D)')
ax[0].plot([90], [1.155], 'rs', label='AR 6 plate at 90°, Ortiz et al. 2015'); ax[0].plot([90], [1.23], 'r^', label='Viterna-Janetzke CDmax AR 6.7')
ax[0].set_xlabel('α_eff (deg)'); ax[0].set_ylabel('CN'); ax[0].legend(fontsize=7); ax[0].set_title('normal force'); ax[0].grid(alpha=.3)
ax[1].plot(a, [r['v1_CS'] for r in R], 'k-', lw=2, label='v1 (cut at 18°)'); ax[1].plot(a, [r['v2_CS'] for r in R], 'C0-', lw=2, label='v2 η_s (√f−0.2)/0.8')
ax[1].set_xlabel('α_eff (deg)'); ax[1].set_ylabel('CS (along chord, to LE)'); ax[1].legend(fontsize=8); ax[1].set_title('leading-edge suction'); ax[1].grid(alpha=.3)
ax[2].plot(a, [r['v2_f'] for r in R], 'C0-', lw=2, label='a1 15, S1 3, S2 6'); ax[2].plot(a, [r['v2_S2_3_f'] for r in R], 'C2--', label='S2 3')
ax[2].plot(a, [r['v2_a1_12_f'] for r in R], 'C0:', label='a1 12'); ax[2].plot(a, [r['v2_a1_18_f'] for r in R], 'C0--', label='a1 18')
ax[2].set_xlabel('α_eff (deg)'); ax[2].set_ylabel('f'); ax[2].set_title('separation point (LB fit)'); ax[2].legend(fontsize=8); ax[2].grid(alpha=.3)
fig.tight_layout(); fig.savefig(os.path.join(H, 'polar_v1_v2.png'), dpi=130)
# by-speed plot
fig, ax = plt.subplots(figsize=(6.5, 3.8))
for m, c in zip(models, ['k', 'C0', 'C2']):
    Vs = sorted(bys[m]); y = [bys[m][v][0] for v in Vs]; y2 = [bys[m][v][2] for v in Vs]
    ax.plot(Vs, [100 * v if v is not None else np.nan for v in y], c + '-o', label=f'{m}: L/W ≥ 1.05')
    ax.plot(Vs, [100 * v if v is not None else np.nan for v in y2], c + '--s', mfc='none', label=f'{m}: all constraints (+LES)')
ax.set_xlabel('V (m/s)'); ax.set_ylabel('min outer stall fraction (%)'); ax.legend(fontsize=7); ax.grid(alpha=.3)
fig.tight_layout(); fig.savefig(os.path.join(H, 'byspeed_v1_v2.png'), dpi=130)
print("".join(md))
