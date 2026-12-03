"""Rev C.3 figure: leading-edge fabric wrap, sections through a spar boss and between bosses
(P2, on the 6 mm doubler) and (P3, 4 mm tube), plus a top view of the notched flap.
Writes out/le_wrap_section.png."""
import sys, json, math
sys.path.insert(0, '/home/rscl/sopdu-wing'); sys.path.insert(0, '/home/rscl/sopdu-wing/parts')
import numpy as np, trimesh
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Polygon as MPoly
import wingspec as W

P = '/home/rscl/sopdu-wing/parts'


def section(tm, x):
    s = tm.section(plane_origin=[x, 0, 0], plane_normal=[1, 0, 0])
    return [] if s is None else [e[:, 1:3] for e in s.discrete]


def wrap_path(od, yf, n=120):
    """fabric centreline: fold (yf, 0.4) -> tangent under the spar -> round the front and over the
    top -> tangent down to the strip front-top edge (yf, 0.8) -> 6 mm bond land aft on the strip/fabric"""
    R = od / 2 + W.WRAP_FABRIC_T / 2
    C = np.array([0.0, W.SPAR_Z])
    def tang(P, side):
        d = P - C; L = np.linalg.norm(d)
        return math.atan2(d[1], d[0]) + side * math.acos(R / L)
    A = np.array([yf, W.FABRIC_Z]); B = np.array([yf, W.RIM_HEIGHT])
    ta, tb = tang(A, -1), tang(B, +1)
    arc = (ta - tb) % (2 * math.pi)
    th = ta - np.linspace(0, arc, n)
    circ = C + R * np.c_[np.cos(th), np.sin(th)]
    land = [B, B + [2.0, 0.0], B + [2.4, -0.35], B + [W.WRAP_BOND_LAND, -0.35]]
    return np.vstack([[yf + 4.0, W.FABRIC_Z], A, circ, land])


fig, axs = plt.subplots(2, 3, figsize=(16, 9.5), gridspec_kw=dict(width_ratios=[1, 1, 1.25]))
for row, (pn, xb_root) in enumerate((('P2', 216.0), ('P3', 370.0))):
    tm = trimesh.load(f'{P}/{pn}.stl')
    J = json.load(open(f'{P}/{pn}_rods.json'))
    w = J['wrap']; yf = w['y_fold']; od = w['spar_od']
    boss = min(J['bosses'], key=lambda b: abs(0.5 * (b[0] + b[1]) - xb_root))
    xbos = 0.5 * (boss[0] + boss[1])
    xmid = xbos + 11.0 if pn == 'P2' else xbos + 22.0
    for col, (x, title) in enumerate(((xbos, f'{pn} through the boss at X {xbos:.1f}'),
                                      (xmid, f'{pn} between bosses at X {xmid:.1f}'))):
        ax = axs[row, col]
        for e in section(tm, x):
            ax.add_patch(MPoly(e, closed=True, fc='#7fa7c9', ec='#2b5d8a', lw=0.6, alpha=0.9))
        # spar (+ doubler)
        if od > 4.5:
            ax.add_patch(Circle((0, W.SPAR_Z), W.SPAR_DOUBLER_OD / 2, fc='#333', ec='k', lw=0.5))
        ax.add_patch(Circle((0, W.SPAR_Z), W.SPAR_OD / 2, fc='#555', ec='k', lw=0.5))
        ax.add_patch(Circle((0, W.SPAR_Z), W.SPAR_ID / 2, fc='w', ec='k', lw=0.5))
        if col == 0:
            # fabric sandwiched in the boss foot from the fold line aft; flap notched here
            ax.plot([yf, 16], [W.FABRIC_Z, W.FABRIC_Z], color='#c0392b', lw=1.6, label='fabric (Z 0.4, sandwiched)')
            ax.annotate('flap notched at the boss\n(boss length + 1 mm each side)', (yf, 0.4), (-11, -2.6),
                        fontsize=7, arrowprops=dict(arrowstyle='->', lw=0.6))
        else:
            ax.plot([yf, 16], [W.FABRIC_Z, W.FABRIC_Z], color='#c0392b', lw=1.6, label='fabric')
            p = wrap_path(od, yf)
            ax.plot(p[:, 0], p[:, 1], color='#e67e22', lw=1.6, label=f'LE wrap (loop {w["loop_len"]:.1f} + 6 bond = {w["flap_w"]:.1f} mm)')
            ax.annotate('fold line', (yf, 0.4), (yf + 2, -2.2), fontsize=7, arrowprops=dict(arrowstyle='->', lw=0.6))
            ax.annotate('bond land: LE strip top\n+ fabric aft (6 mm)', (yf + 3.5, 0.5), (yf + 4, 5.6), fontsize=7,
                        arrowprops=dict(arrowstyle='->', lw=0.6))
        ax.axhline(0, color='0.6', lw=0.5)
        ax.set_xlim(-8, 16); ax.set_ylim(-3.5, 9.5); ax.set_aspect('equal'); ax.grid(alpha=0.25)
        ax.set_xlabel('Y chord (mm, LE left)'); ax.set_ylabel('Z (mm)'); ax.set_title(title, fontsize=9)
        ax.legend(fontsize=6.5, loc='upper right')
    # top view of the flap comb near the boss
    ax = axs[row, 2]
    x0v, x1v = xbos - 30, xbos + 30
    tri = tm.vertices[tm.faces]; up = tm.face_normals[:, 2] > 0.5
    c = tri[up][:, :, :2]
    sel = (c[:, :, 0].mean(1) > x0v - 3) & (c[:, :, 0].mean(1) < x1v + 3) & (c[:, :, 1].mean(1) < 25)
    from matplotlib.collections import PolyCollection
    ax.add_collection(PolyCollection(c[sel], fc='#7fa7c9', ec='none'))
    for seg in w['segments']:
        q = np.asarray(seg); ax.fill(q[:, 0], q[:, 1], fc='#f5cba7', ec='#e67e22', lw=0.8)
    ax.plot([x0v, x1v], [yf, yf], color='tab:blue', ls=(0, (6, 2, 1, 2)), lw=0.8, label='fold line')
    ax.plot([x0v, x1v], [yf - w['loop_len']] * 2, color='tab:red', ls=':', lw=0.8, label='bond land starts')
    ax.set_xlim(x0v, x1v); ax.set_ylim(yf - w['flap_w'] - 3, 25); ax.set_aspect('equal'); ax.grid(alpha=0.25)
    ax.set_title(f'{pn} top view (as on the bed): flap comb, notches at bosses', fontsize=9)
    ax.set_xlabel('X span (mm)'); ax.set_ylabel('Y chord (mm)'); ax.legend(fontsize=6.5, loc='upper right')
fig.suptitle('SOPDU rev C.3: fabric leading-edge wrap (sail-luff). Between bosses the flap wraps under the spar, round the LE, '
             'over the top and bonds onto the LE strip', fontsize=10)
plt.tight_layout()
plt.savefig('/home/rscl/sopdu-wing/out/le_wrap_section.png', dpi=130)
print('wrote out/le_wrap_section.png')
