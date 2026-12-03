"""Close-up top views (colour = top Z) baseline vs rec vs max at the changed features -> details.png"""
import numpy as np, trimesh, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
H = '/home/rscl/sopdu-wing/improve/02_rims/gen'
WIN = [('P1', 'TE vein end (stub) + 0.9 free rim', (118, 132), (200, 214)),
       ('P1', 'solar frame corner (pocket edge fixed)', (49, 63), (4, 18)),
       ('P2', 'LE strip between bosses', (196, 214), (-2, 12)),
       ('P2', 'skewed joint rim + peg pad (overlap)', (305, 323), (0, 18)),
       ('P4', 'finger rims + barbs', (520, 560), (40, 80))]
VS = ['baseline', 'rec', 'max']
fig, ax = plt.subplots(len(WIN), 3, figsize=(11, 3.4 * len(WIN)))
for i, (p, t, xr, yr) in enumerate(WIN):
    for k, v in enumerate(VS):
        tm = trimesh.load(f'{H}/out_{v}/{p}.stl'); tri = tm.vertices[tm.faces]; up = tm.face_normals[:, 2] > 0.5
        c = tri[up].mean(1); sel = (c[:, 0] > xr[0] - 3) & (c[:, 0] < xr[1] + 3) & (c[:, 1] > yr[0] - 3) & (c[:, 1] < yr[1] + 3)
        a = ax[i, k]
        pc = PolyCollection(tri[up][sel][:, :, :2], array=tri[up][sel][:, :, 2].mean(1), cmap='viridis', clim=(0, 2.4), edgecolors='none')
        a.add_collection(pc); a.set_xlim(*xr); a.set_ylim(yr[1], yr[0]); a.set_aspect('equal')
        a.set_title(f'{p} {v}: {t}', fontsize=7); a.tick_params(labelsize=6)
fig.colorbar(pc, ax=ax, shrink=0.3, label='top Z (mm)')
fig.savefig('/home/rscl/sopdu-wing/improve/02_rims/details.png', dpi=110, bbox_inches='tight')
