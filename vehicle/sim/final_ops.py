"""Final rev D operating points at the real AUW and rev D drag; summary json + figure."""
import json, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from analyze import load, apply
AUW, SCD = 0.3382, 0.01087
df = apply(load(), AUW, SCD); dfo = apply(load(), AUW, 0.00882)
PTS = {'first_flight': dict(V=10, amp=20, f=4.0, alpha=11, wo=10, fa=0, fp=90),
       'first_flight_alt_25': dict(V=10, amp=25, f=3.0, alpha=11, wo=10, fa=0, fp=90),
       'cruise': dict(V=11, amp=20, f=4.0, alpha=10, wo=10, fa=0, fp=90),
       'cruise_eco_3p5Hz': dict(V=11, amp=20, f=3.5, alpha=10, wo=10, fa=0, fp=90),
       'cruise_fast_25': dict(V=12, amp=25, f=3.5, alpha=9, wo=10, fa=0, fp=90),
       'feather_cruise': dict(V=10, amp=25, f=4.5, alpha=11, wo=10, fa=15, fp=90),
       'feather_fast': dict(V=12, amp=30, f=4.5, alpha=9, wo=10, fa=15, fp=90),
       'washout0_compare': dict(V=11, amp=20, f=4.0, alpha=10, wo=0, fa=0, fp=90)}
cols = ['V','amp','f','alpha','wo','fa','fp','LW','T','Tles','drag','Tl_D','sep','sepMid','sepA','aMax','P','Paero','Pin','rod','sRoot','sD','Mpk','Mpos','Mneg']
out = {'AUW_kg': AUW, 'SCD_m2': SCD, 'SCD_note': 'body 0.01363 m2 frontal x Cd 0.25 + V-tail 0.0522 m2 x 0.02 + wing 0.214 m2 x 0.03 (SWEEP.md wing term)', 'points': {}}
for k, p in PTS.items():
    q = df
    for c, v in p.items(): q = q[np.isclose(q[c], v)]
    r = q.iloc[0]; o = {c: (float(r[c]) if c in r else None) for c in cols}
    o['Tl_D_oldSCD'] = float(dfo.loc[q.index[0], 'Tl_D']); o['unsteady_Tl_D_range'] = [round(0.75 * o['Tl_D'], 2), round(0.95 * o['Tl_D'], 2)]
    out['points'][k] = o
# by-speed: best thrust margin (LW>=1.10, struct) per family
fam = {'passive, washout 0': (df.fa == 0) & (df.wo == 0), 'passive, washout 10': (df.fa == 0) & (df.wo == 10), 'feathering eccentric (15-25 deg), washout 0/10': df.fa > 0}
bys = {}
for name, msk in fam.items():
    s = df[msk & (df.LW >= 1.10) & df.struct]
    rows = []
    for V, g in s.groupby('V'):
        b = g.sort_values('Tl_D', ascending=False).iloc[0]; c = g[g.Tl_D >= 1.2]
        rows.append(dict(V=float(V), best_Tl_D=float(b.Tl_D), n_feasible_1p2=int(len(c)), min_sepA_feasible=float(c.sepA.min()) if len(c) else None, min_P_feasible=float(c.P.min()) if len(c) else None))
    bys[name] = rows
out['by_speed'] = bys
out['counts'] = {'points': int(len(df)), 'LW>=1.05 & struct': int(((df.LW >= 1.05) & df.struct).sum()), 'feasible normal thrust': int(df.feas_n.sum()), 'feasible T+LES': int(df.feas_l.sum()),
                 'feasible T+LES >= 1.2 D & LW>=1.10': int(((df.LW >= 1.10) & df.struct & (df.Tl_D >= 1.2)).sum())}
json.dump(out, open('final_ops.json', 'w'), indent=1)
fig, ax = plt.subplots(1, 2, figsize=(12, 4.3))
for name, rows in bys.items():
    V = [r['V'] for r in rows]
    ax[0].plot(V, [r['best_Tl_D'] for r in rows], 'o-', label=name)
    ax[1].plot(V, [r['min_sepA_feasible'] if r['min_sepA_feasible'] is not None else np.nan for r in rows], 's-', label=name)
ax[0].axhline(1.2, color='k', ls='--', lw=0.8); ax[0].axhline(1.0, color='r', ls=':', lw=0.8)
ax[0].set_ylabel('best (T + LES) / drag at L/W >= 1.10'); ax[1].set_ylabel('min outer separated chord fraction (T+LES >= 1.2 D)')
for a in ax: a.set_xlabel('flight speed (m/s)'); a.grid(alpha=0.3); a.legend(fontsize=7)
for k, c in (('first_flight', 'C3'), ('cruise', 'C2')):
    p = out['points'][k]; ax[0].plot(p['V'], p['Tl_D'], '*', ms=14, color=c); ax[0].annotate(k.replace('_', ' '), (p['V'], p['Tl_D']), xytext=(4, -12), textcoords='offset points', fontsize=8)
fig.suptitle(f'SOPDU rev D, model v2 (sim/model.js rev D, root spring), AUW {AUW*1000:.0f} g, drag SCD {SCD:.4f} m2. Normal-force thrust alone never reaches drag.', fontsize=9)
plt.tight_layout(); plt.savefig('../render/operating_map.png', dpi=120)
for k, o in out['points'].items(): print(k, {c: round(o[c], 3) for c in ('LW','T','Tles','drag','Tl_D','sepA','sepMid','sep','aMax','P','rod','Mpk')}, o['unsteady_Tl_D_range'])
print(out['counts'])
