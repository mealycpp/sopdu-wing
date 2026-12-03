import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
S = json.load(open('summary_refine.json')); C = json.load(open('candidate.json'))
fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
SER = [('rlin{}', 'linear X 40 -> tip (fingers can\'t follow)', '#1f77b4', (4, 6, 8, 12)),
       ('rout{}', 'outer X 312.5 -> tip (fingers can\'t follow)', '#ff7f0e', (6, 8, 10, 12, 14)),
       ('rhand{}', 'BUILDABLE: collar 2 -> base boss X 458, flat over hand', '#2ca02c', (4, 6, 8, 10)),
       ('rhandc1_{}', 'BUILDABLE: collar 1 -> base boss X 458, flat over hand (rec.)', '#d62728', (8, 10, 12)),
       ('rhandr_{}', 'BUILDABLE: root X 40 -> base boss X 458', '#9467bd', (10, 12, 14))]
for pat, lab, col, wl in SER:
    ws, vmin, mar8 = [0], [10.0], [np.nan]
    for w in wl:
        rows = S[pat.format(w)]; ok = [e['V'] for e in rows if e['n_sfW_L'] > 0]
        ws.append(w); vmin.append(min(ok) if ok else np.nan)
        e8 = [e for e in rows if e['V'] == 8][0]; mar8.append(e8['bestLW']['Tles'] - e8['bestLW']['drag'] if 'bestLW' in e8 else np.nan)
    ax[0].plot(ws, vmin, 'o-', color=col, label=lab, lw=2.2 if 'rec' in lab else 1.2); ax[1].plot(ws, mar8, 'o-', color=col, lw=2.2 if 'rec' in lab else 1.2)
ax[0].set_xlabel('tip washout (deg)'); ax[0].set_ylabel('lowest V with a stall-free point (m/s)')
ax[0].set_title('Stall-free, L/W>=1.05, struct OK, T+LES>=D\n(refined grid V 7-10; none with normal-force thrust)', fontsize=9)
ax[0].set_ylim(6.5, 10.5); ax[0].set_xlim(-0.5, 14.5); ax[0].grid(alpha=.3); ax[0].legend(fontsize=6.5)
ax[1].axhline(0, color='k', lw=.8); ax[1].set_xlabel('tip washout (deg)'); ax[1].set_ylabel('best (T+LES) - D at 8 m/s, stall-free (N)')
ax[1].set_title('Thrust margin at 8 m/s (LE-suction estimate)', fontsize=9); ax[1].grid(alpha=.3)
for k, lab, col in (('wo0', 'no washout', '#555'), ('wo10', 'washout 10 deg (collar 1 -> X 458)', '#d62728')):
    t = C['trace'][k]['t']; ax[2].plot(t, C['trace'][k]['a580'], color=col, label=lab + ', X 580'); ax[2].plot(t, C['trace'][k]['a460'], '--', color=col, label=lab + ', X 460')
ax[2].axhspan(18, 40, color='r', alpha=.08); ax[2].axhspan(-40, -18, color='r', alpha=.08)
ax[2].set_ylim(-25, 30); ax[2].set_xlabel('t / T (flap phi = A cos wt; 0-0.5 downstroke)'); ax[2].set_ylabel('alpha_eff (deg)')
ax[2].set_title('8.5 m/s, +-12.5 deg, 3.5 Hz, incidence 12.5 deg', fontsize=9); ax[2].legend(fontsize=7); ax[2].grid(alpha=.3)
plt.tight_layout(); plt.savefig('washout_summary.png', dpi=130)
