import numpy as np, matplotlib, json, os
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from crank_load import crank_load
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
for k, col in (('cruise', 'C0'), ('feather', 'C1'), ('old', 'C3')):
    c = crank_load(k); d = np.degrees(c['th'])
    lab = f"{k}: {c['f']} Hz, ±{c['A']}°, r={c['geom']['r']:.2f}"
    ax[0].plot(d, np.degrees(c['phi']), col, label=lab)
    ax[1].plot(d, c['Tc'], col, label=lab); ax[1].axhline(c['Tc'].mean(), color=col, ls=':', lw=0.8)
    ax[2].plot(d, c['F'], col, label=lab)
ax[0].set_ylabel('wing flap angle φ (deg)'); ax[1].set_ylabel('crank torque per wing (N·m)'); ax[2].set_ylabel('pushrod force (N, + = tension)')
ax[2].axhline(194, color='k', ls='--', lw=0.8); ax[2].axhline(-194, color='k', ls='--', lw=0.8); ax[2].text(5, 200, 'root-fitting design load 194 N', fontsize=8)
for a in ax: a.set_xlabel('crank angle from top of stroke (deg)'); a.grid(alpha=.3); a.set_xlim(0, 360)
ax[0].legend(fontsize=8)
plt.tight_layout(); plt.savefig(os.path.join(OUT, 'drive_loads.png'), dpi=120)
