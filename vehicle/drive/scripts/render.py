import os, math, numpy as np, trimesh, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from assemble import load, root_fitting, rod_pose, STL, OUT
from design import *
from shapely.geometry import Polygon
import shapely
COL = {'gear': '#c8a040', 'compound': '#d08a30', 'crank': '#8a6a30', 'plate': '#5a6a7a', 'pushrod': '#2a7ab0', 'standoff': '#888888',
       'motor': '#777777', 'fitting': '#3a9a5a'}
def col(n): return next((v for k, v in COL.items() if n.startswith(k)), '#999999')
def scene(theta=math.pi / 2, stroke=20, with_front=True):
    ms = []
    for f in sorted(os.listdir(STL)):
        n = f[:-4]
        if n.startswith('pushrod'): continue
        if not with_front and n in ('plate_front', 'motor_plate') or (not with_front and n.startswith('motor_tube')): continue
        ms.append((n, load(n)))
    rodA, ph, E, P = rod_pose('A', theta, stroke)
    rodB = rodA.copy(); rodB.apply_transform(np.diag([-1, 1, 1, 1])); rodB.invert()
    ms += [('pushrod_A', rodA), ('pushrod_B', rodB), ('fitting_A', root_fitting('A', ph)), ('fitting_B', root_fitting('B', ph))]
    # motor body as a cylinder (AS2303, 28 x 16.5) in front of the front plate
    mot = trimesh.creation.cylinder(radius=14, height=16.5, sections=40)
    mot.apply_transform(trimesh.transformations.rotation_matrix(math.pi / 2, [1, 0, 0])); mot.apply_translation([MO[0], Y['plate_front'][0] - 1 - 8.25, MO[1]])
    ms.append(('motor_body', mot))
    return ms, ph
def silhouette(ax, ms, plane='XZ'):
    for n, m in ms:
        i, j = (0, 2) if plane == 'XZ' else (1, 2)
        tri = m.triangles[:, :, [i, j]]
        polys = [Polygon(t) for t in tri if Polygon(t).area > 1e-6]
        u = shapely.union_all(polys)
        for g in getattr(u, 'geoms', [u]):
            xs, ys = g.exterior.xy; ax.fill(xs, ys, color=col(n), alpha=0.35, lw=0.6, ec=col(n))
    ax.set_aspect('equal'); ax.grid(alpha=.25)
from design import layout
C2, C1, MO = layout(26, 93, -160)
fig, axs = plt.subplots(1, 3, figsize=(18, 6.5))
for ax, (th, title) in zip(axs[:2], ((0.0, 'front view, crank pins at top'), (math.pi, 'front view, crank pins at bottom'))):
    ms, ph = scene(th, 20, with_front=False)
    silhouette(ax, ms, 'XZ'); ax.set_title(f'{title}: wings at {math.degrees(ph):+.0f} deg', fontsize=10)
    ax.set_xlim(-80, 80); ax.set_ylim(-115, 40); ax.set_xlabel('X (mm, + right wing)'); ax.set_ylabel('Z (mm, 0 = pivot)')
ms, ph = scene(math.pi / 2, 20)
silhouette(axs[2], ms, 'YZ'); axs[2].set_title('side view (Y + aft), mid-stroke', fontsize=10); axs[2].set_xlabel('Y (mm)'); axs[2].set_xlim(-50, 35); axs[2].set_ylim(-115, 40)
plt.tight_layout(); plt.savefig(os.path.join(OUT, 'drive_views.png'), dpi=110)
# iso 3D
fig = plt.figure(figsize=(10, 9)); ax = fig.add_subplot(111, projection='3d')
ms, ph = scene(math.pi / 3, 20)
for n, m in ms:
    mm = m
    pc = Poly3DCollection(mm.triangles, facecolor=col(n), edgecolor='none', alpha=0.55 if n.startswith('plate') else 0.9)
    ax.add_collection3d(pc)
ax.set_xlim(-70, 70); ax.set_ylim(-70, 70); ax.set_zlim(-110, 30); ax.view_init(18, -60)
ax.set_xlabel('X'); ax.set_ylabel('Y (aft)'); ax.set_zlabel('Z')
plt.tight_layout(); plt.savefig(os.path.join(OUT, 'drive_iso.png'), dpi=110)
print('ok')
