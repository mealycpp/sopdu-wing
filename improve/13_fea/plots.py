import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.tri import Triangulation
import run as R
Rz = json.load(open('results.json')); S = json.load(open('strip_ref.json'))

def strip(op, lo, hi):
    st = [s for s in S['points'][op]['stations'] if lo <= s['x'] <= hi]
    return [s['x'] for s in st], [s['theta_deg'] for s in st]

# ---- P3 twist
fig, ax = plt.subplots(1, 2, figsize=(12, 4.4), sharey=False)
for k, op in enumerate(('cruise', 'old')):
    a = ax[k]; xs, th = strip(op, 300, 460)
    a.plot(xs, th, 'ks--', label='strip model as implemented (sim/model.js, 66 mm pitch window)')
    ref = Rz['P3']['strip_at_rods'][op]
    a.plot([326, 370, 414], [ref[l]['theta_deg'] for l in ('P3-v326', 'P3-v370', 'P3-v414')], 'k^', ms=9, mfc='none', label='strip formula at the real rods (trib 33/44/44 mm)')
    for c in Rz['P3']['cases']:
        if c['op'] != op: continue
        f = [s for s in c['fine'] if s]
        sty = '-' if c['support'] == 'B' else ':'
        a.plot([s['xr'] for s in f], [s['theta_deg'] for s in f], 'C0' + sty, label=f"FE, strip pressure, support {c['support']}")
        if c['support'] == 'B':
            a.plot(c['coupled']['xr'], c['coupled']['theta_deg'], 'C3-', label='FE + aero coupled (self-consistent), support B')
    for r in (326, 370, 414): a.axvline(r, color='0.8', lw=0.8)
    P = S['points'][op]
    a.set_title(f"P3, {op}: V {P['V']} m/s, ±{P['amp']}°, {P['f']} Hz, {P['alpha']}° — mid-downstroke")
    a.set_xlabel('vein root station x_r on the spar [mm] (grey: rods)'); a.set_ylabel('nose-down twist atan((w_TE - w_LE)/c) [deg]'); a.grid(alpha=.3)
ax[0].legend(fontsize=7, loc='upper left')
plt.tight_layout(); plt.savefig('figures/P3_twist_vs_strip.png', dpi=140); plt.close()

# ---- deflection maps
def wmap(name, files, titles, out, vmax=None):
    fig, ax = plt.subplots(1, len(files), figsize=(5.2 * len(files), 5.6))
    ax = np.atleast_1d(ax)
    for a, fn, ti, kw in zip(ax, files, titles, [dict()] * len(files)):
        args = fn[1]
        G, M, mat = R.build(name, **args)
        d = np.load(fn[0]); w = d[2::6]
        T = Triangulation(M['X'][:, 0], M['X'][:, 1], M['tri'])
        vm = vmax or np.percentile(w, 99.5)
        tc = a.tripcolor(T, np.clip(w, 0, vm), shading='gouraud', cmap='viridis', vmin=0, vmax=vm)
        a.tricontour(T, w, levels=np.linspace(0, vm, 9), colors='w', linewidths=0.4)
        for pts, t in G['lines']:
            if t in ('rod', 'tube2x1', 'tube3x2'): a.plot(pts[:, 0], pts[:, 1], 'r-', lw=1)
        a.set_aspect('equal'); a.invert_yaxis(); a.set_title(ti + f'\nmax w {w.max():.0f} mm', fontsize=9)
        plt.colorbar(tc, ax=a, shrink=0.6, label='w [mm] (clipped at %g)' % round(vm))
    plt.tight_layout(); plt.savefig(out, dpi=130); plt.close()

wmap('P3', [('d_P3_cruise_A.npy', {}), ('d_P3_cruise_B.npy', {})], ['P3 cruise, bosses + pegs only (A)', 'P3 cruise, + LE wrap support (B, rev C.3)'], 'figures/P3_w_cruise.png')
wmap('P4', [('d_P4_V0_cruise_B.npy', {}), ('d_P4_V1_cruise_B.npy', dict(junction='rigid')), ('d_P4_V2_cruise_B.npy', dict(rod_torsion=True, junction='rigid', base_type='tube2x1'))],
     ['P4 as built (V0) - linear, fingers unrestrained', 'P4 V1: base-vein torsion locked\n(= strip-model assumption)', 'P4 V2: base vein = CF tube 2/1 bonded'], 'figures/P4_w_cruise.png', vmax=40)

# ---- P4 twist
fig, ax = plt.subplots(1, 2, figsize=(12, 4.4))
for k, op in enumerate(('cruise', 'old')):
    a = ax[k]; xs, th = strip(op, 450, 590); a.plot(xs, th, 'ks--', label='strip model (sim/model.js; fingers = equivalent strips)')
    for V, col in zip(Rz['P4']['variants'], ['C7', 'C8', 'C0', 'C2', 'C1']):
        for c in V['cases']:
            if c['op'] != op or c['support'] != 'B': continue
            f = [s for s in c['fine'] if s]
            lab = V['label'].split(' (')[0][:60]
            a.plot([s['xr'] for s in f], np.clip([s['theta_deg'] for s in f], -5, 40), color=col, label=lab)
    a.set_ylim(-2, 40); a.set_xlabel('vein root station x_r [mm]'); a.set_ylabel('twist [deg] (clipped at 40)'); a.grid(alpha=.3)
    a.set_title(f'P4 {op}, support B, strip-model pressure (linear FE)')
ax[0].legend(fontsize=7)
plt.tight_layout(); plt.savefig('figures/P4_twist_variants.png', dpi=140); plt.close()

# ---- shingle P3/P4
fig, a = plt.subplots(figsize=(6.5, 4))
c3 = [c for c in Rz['P3']['cases'] if c['op'] == 'cruise' and c['support'] == 'B'][0]['outboard_edge_w']
a.plot(c3['y'], c3['w'], 'k-', lw=2, label='P3 outboard edge (on top)')
for V, col in zip(Rz['P4']['variants'], ['C7', 'C8', 'C0', 'C2', 'C1']):
    c = [c for c in V['cases'] if c['op'] == 'cruise' and c['support'] == 'B'][0]['inboard_edge_w']
    a.plot(c['y'], np.clip(c['w'], 0, 70), color=col, label='P4 inboard edge, ' + V['label'][:3])
a.set_xlabel('chord y [mm]'); a.set_ylabel('w [mm]'); a.set_title('Shingle P3/P4 at cruise (P3 lies on top of P4)', fontsize=9); a.grid(alpha=.3); a.legend(fontsize=7)
plt.tight_layout(); plt.savefig('figures/shingle_P3_P4.png', dpi=140); plt.close()
print('ok')
