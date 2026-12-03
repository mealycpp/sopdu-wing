"""Figures: (1) Y-Z boss sections, rev C.3 vs recommended (doubler / tube), (2) 3D crops of one P2 and one P3 boss."""
import sys, math
sys.path.insert(0, '/home/rscl/sopdu-wing'); sys.path.insert(0, '/home/rscl/sopdu-wing/parts')
import numpy as np, trimesh, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from shapely.geometry import box, Polygon, Point
import wingspec as W, panel_lib as PL
ZC = W.SPAR_Z
def prof(dbl, mode, gus=0.0, c=0.0, wall=1.2):
    rb = (3.0 if dbl else 2.0) + 0.125; R = rb + wall
    p = PL.d_profile(R, foot_h=2.0, front_h=W.RIM_HEIGHT if dbl else None)
    if gus: p = p.union(Polygon([(0, 0), (R + gus, 0), (R + gus, 2.0), (R + gus - (ZC - 2.0), ZC), (0, ZC)]))
    if mode == 'saddle': p = p.intersection(box(-20, -1, 20, ZC + c))
    return p.difference(PL.bore_profile(rb)), rb
fig, axs = plt.subplots(2, 2, figsize=(11, 7.5))
for col, dbl in enumerate((True, False)):
    for row, (lab, kw) in enumerate((('rev C.3 keyhole, full ring, teardrop bore, L 6.0', dict(mode='keyhole')),
                                     (f"recommended: saddle (cut Z {ZC + (1.2 if dbl else 1.0):.1f}) + aft gusset {2.0 if dbl else 1.0}, L {3.5 if dbl else 4.0}",
                                      dict(mode='saddle', c=1.2 if dbl else 1.0, gus=2.0 if dbl else 1.0)))):
        ax = axs[row, col]
        p, rb = prof(dbl, **kw)
        for g in PL.polys(p): ax.fill(*g.exterior.xy, color='#9ec5e8', ec='k', lw=0.6)
        rs = 3.0 if dbl else 2.0
        ax.add_patch(plt.Circle((0, ZC), rs, color='#444', alpha=0.85))
        if dbl: ax.add_patch(plt.Circle((0, ZC), 2.0, color='#777'))
        ax.add_patch(plt.Circle((0, ZC), 1.25, color='w'))
        y_le = (rb + 1.2) - 0.8
        ax.fill([y_le, 12, 12, y_le], [0, 0, 2.0, 2.0], color='#cfe3f3', ec='k', lw=0.4)   # vein (2.1 wide in X)
        yr = 2.35 if dbl else -(rb + 1.2) + 0.6
        ax.fill([yr, 12, 12, yr], [0.4, 0.4, 1.6, 1.6], color='w', ec='k', lw=0.4)
        ax.fill([yr + 0.15, 12, 12, yr + 0.15], [0.5, 0.5, 1.5, 1.5], color='#222')                # rod
        ax.plot([-6, 12], [0.4, 0.4], color='#c8a060', lw=1.5)                                       # fabric
        ax.set_xlim(-6, 12); ax.set_ylim(-0.5, 9.5); ax.set_aspect('equal'); ax.grid(alpha=0.3)
        ax.set_title(f"{'6/4 doubler (P1, P2)' if dbl else '4/2.5 tube (P3, P4)'}: {lab}", fontsize=8)
        ax.set_xlabel('Y chord (mm)'); ax.set_ylabel('Z (mm)')
fig.suptitle('SOPDU spar bosses, Y-Z section at the vein root (TPU blue, spar grey, rod black, fabric tan). '
             'Saddle: open top, snaps over the spar; LE fabric wrap carries the hoop/pull-off load', fontsize=9)
fig.tight_layout(); fig.savefig('boss_sections.png', dpi=140); plt.close(fig)
# 3D crops
fig = plt.figure(figsize=(12, 6))
k = 1
for name in ('C0', 'REC'):
    for pn, xc in (('P2', 216.8), ('P3', 370.1)):
        tm = trimesh.load(f'build/{name}/{pn}.stl')
        tm = tm.slice_plane([xc - 6, 0, 0], [1, 0, 0]).slice_plane([xc + 6, 0, 0], [-1, 0, 0]).slice_plane([0, 12, 0], [0, -1, 0])
        ax = fig.add_subplot(2, 2, k, projection='3d'); k += 1
        ax.plot_trisurf(tm.vertices[:, 0], tm.vertices[:, 1], tm.vertices[:, 2], triangles=tm.faces, color='#7fb3e0', lw=0.05, edgecolor='#335')
        ax.set_box_aspect((12, 16, 9)); ax.view_init(28, -125)
        ax.set_title(f"{name} {pn} boss at X~{xc:.0f}  (TPU {tm.volume*W.TPU_DENSITY*1000:.0f} mg in crop)", fontsize=8)
        ax.set_xlabel('X'); ax.set_ylabel('Y'); ax.set_zlabel('Z')
fig.tight_layout(); fig.savefig('boss_3d.png', dpi=130); plt.close(fig)
