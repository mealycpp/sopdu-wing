"""Shaded renders of the full rev D bird (wings + body + tail + drive) in the BODY frame.
-> vehicle/render/bird_iso.png, bird_top.png, bird_side.png, bird_front_strokes.png, bird_cutaway.png"""
import sys, os, json, math, numpy as np, trimesh, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
sys.path.insert(0, '/home/rscl/sopdu-wing/vehicle/body')
import gen_body_d as GB
from place import drive_meshes
R = '/home/rscl/sopdu-wing'; V = f'{R}/vehicle'; OUT = f'{V}/render'; os.makedirs(OUT, exist_ok=True)
BG = json.load(open(f'{V}/body/body_geom.json')); I_W = BG['I_W']; YP = BG['YP']
D = json.load(open(f'{R}/sim/build_data.json'))['geo']
ci, si = math.cos(math.radians(I_W)), math.sin(math.radians(I_W)); U = np.array([ci, 0, -si]); WV = np.array([si, 0, ci])
def rot(axis, th):
    a = axis / np.linalg.norm(axis); K = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    return np.eye(3) + math.sin(th) * K + (1 - math.cos(th)) * K @ K
def wing_xf(P, side, phi):
    P = np.asarray(P, float); X = np.abs(P[:, 0])
    B = X[:, None] * np.array([0, 1.0, 0]) + P[:, 1:2] * U + (P[:, 2:3] - 4.4) * WV
    B = B @ rot(U, math.radians(phi)).T         # tip up for +phi (right wing)
    B = B + np.array([0, YP, 0]); B[:, 1] *= side; return B
CROP = [None]
def tris_wing(m, side, phi):
    T = m.triangles
    if CROP[0] is not None: T = T[np.abs(T[:, :, 0]).max(axis=1) < CROP[0]]
    t = T.reshape(-1, 3); return wing_xf(t, side, phi).reshape(-1, 3, 3)
def fabric_mesh():
    X = np.array(D['planX']); C = np.array(D['planC']); LE = np.interp(X, D['leX'], D['leY']) if 'leX' in D else 0 * X
    y0 = np.maximum(LE, -3.0); y1 = C
    V_ = []; F = []
    for i, x in enumerate(X):
        V_ += [(x, y0[i], 0.6), (x, y1[i], 0.6)]
        if i: a = 2 * (i - 1); F += [(a, a + 2, a + 1), (a + 1, a + 2, a + 3)]
    return trimesh.Trimesh(np.array(V_), np.array(F), process=False)
WING = {s: trimesh.load(f'{R}/out/SOPDU_wing_{"right" if s > 0 else "left"}_assembly.stl') for s in (1, -1)}
SPAR = trimesh.load(f'{R}/out/_carbon_spar.stl'); RODS = trimesh.load(f'{R}/out/_carbon_rods.stl'); FAB = fabric_mesh()
TAIL = trimesh.load(f'{R}/improve/09_tail/tail_assembly_body_frame.stl').apply_translation([0, 0, BG['BOOM']['z']])
FILM = GB.to_tri(GB.loft(-215, 190, 0.0, step=3.0))
def scene(phi=0.0, cutaway=False, theta=None):
    items = []
    for s in (1, -1):
        items.append((tris_wing(FAB, s, phi), '#F2EEE3', 1.0))
        items.append((tris_wing(WING[s], s, phi), '#D85A30', 1.0))
        items.append((tris_wing(SPAR, s, phi), '#2b2b2e', 1.0))
        items.append((tris_wing(RODS, s, phi), '#2b2b2e', 1.0))
    items.append((TAIL.triangles, '#D85A30', 1.0))
    boom = trimesh.creation.cylinder(radius=3.0, segment=[[BG['BOOM']['socket'][0] + 1.5, 0, BG['BOOM']['z']], [452, 0, BG['BOOM']['z']]], sections=16)
    items.append((boom.triangles, '#2b2b2e', 1.0))
    if cutaway:
        th = theta if theta is not None else math.pi / 2
        ms, ph = drive_meshes(th, 20, i_w=I_W)
        col = lambda n: '#c8a040' if n.startswith(('gear', 'compound')) else '#5a6a7a' if n.startswith('plate') else '#2a7ab0' if n.startswith('pushrod') else '#777777'
        for n, m in ms.items():
            if n.startswith('root_fitting'): continue
            items.append((m.triangles, col(n), 1.0))
        for n in BG['parts']:
            if n.startswith('drive_mount'): items.append((trimesh.load(f'{V}/body/stl/{n}').triangles, '#4a8a5a', 1.0))
        bx = -132.3; batt = trimesh.creation.box([70, 24, 18], trimesh.transformations.translation_matrix([bx, 0, BG['BATT']['deck_z'] + 9]))
        items.append((batt.triangles, '#3060c0', 1.0))
        for c, sz, colr in (([-130, 0, -17], [30, 26, 6], '#208040'), ([-75, 0, -50], [24, 26, 12], '#202020')):
            items.append((trimesh.creation.box(sz, trimesh.transformations.translation_matrix(c)).triangles, colr, 1.0))
        items.append((trimesh.load(f'{V}/body/stl/body_chassis.stl').triangles, '#9aa0a6', 0.25))
    else:
        items.append((FILM.triangles, '#6b6f73', 1.0))
    return items
def draw(ax, items, light=(0.3, -0.5, 0.8)):
    L = np.array(light) / np.linalg.norm(light)
    allt, allc = [], []
    for t, c, a in items:
        t = np.asarray(t); n = np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0]); nn = np.linalg.norm(n, axis=1); ok = nn > 1e-9
        t = t[ok]; n = n[ok] / nn[ok, None]
        sh = 0.35 + 0.65 * np.abs(n @ L)
        rgb = np.clip(np.array(to_rgb(c))[None, :] * sh[:, None], 0, 1)
        allt.append(t); allc.append(np.c_[rgb, np.full(len(t), a)])
    pc = Poly3DCollection(np.concatenate(allt), facecolors=np.concatenate(allc), edgecolors='none', linewidths=0)
    ax.add_collection3d(pc)
def frame(ax, lim, elev, azim, title):
    (x0, x1), (y0, y1), (z0, z1) = lim
    ax.set_xlim(x0, x1); ax.set_ylim(y0, y1); ax.set_zlim(z0, z1); ax.set_box_aspect((x1 - x0, y1 - y0, z1 - z0))
    ax.set_box_aspect((x1 - x0, y1 - y0, z1 - z0), zoom=ZOOM.get(title[:4], 1.45)); ax.view_init(elev, azim); ax.set_axis_off(); ax.set_title(title, fontsize=10)
LIM = ((-230, 640), (-660, 660), (-200, 200))
ZOOM = {"SOPD": 1.6, "top ": 1.0, "side": 0.95, "fron": 1.05, "cuta": 1.5}
def one(name, items, elev, azim, title, lim=LIM, size=(14, 9), proj='persp'):
    fig = plt.figure(figsize=size); ax = fig.add_subplot(111, projection='3d', proj_type=proj)
    draw(ax, items); frame(ax, lim, elev, azim, title); plt.tight_layout(); plt.savefig(f'{OUT}/{name}', dpi=110); plt.close(fig); print(name, flush=True)
if __name__ == '__main__':
    which = sys.argv[1:] or ['iso', 'top', 'side', 'front', 'cut']
    if 'iso' in which: one('bird_iso.png', scene(10.0), 24, -125, f'SOPDU rev D bird: wings (rev D gull tip), body, V-tail. Wing incidence {I_W:.0f} deg to the boom, flap +10 deg')
    if 'top' in which: one('bird_top.png', scene(0.0), 90, -90, 'top view (nose left), flap 0', proj='ortho')
    if 'side' in which: one('bird_side.png', scene(0.0), 0, -90, 'side view (nose left), flap 0', lim=((-230, 640), (-300, 300), (-150, 150)), proj='ortho')
    if 'front' in which:
        fig = plt.figure(figsize=(16, 6))
        for k, ph in enumerate((20.0, -20.0)):
            ax = fig.add_subplot(1, 2, k + 1, projection='3d', proj_type='ortho'); draw(ax, scene(ph)); frame(ax, ((-230, 640), (-660, 660), (-260, 260)), 0, 180, f'front view from ahead, flap {ph:+.0f} deg (+-20 stroke)')
        plt.tight_layout(); plt.savefig(f'{OUT}/bird_front_strokes.png', dpi=110); plt.close(fig); print('front')
    if 'cut' in which:
        CROP[0] = 110.0
        one('bird_cutaway.png', scene(0.0, cutaway=True), 18, -55, 'cutaway (film off): drive (gold gears, grey plates, blue pushrods), green incidence mounts, blue LiPo (neck), avionics shelf, servo deck', lim=((-230, 160), (-170, 170), (-130, 60)), size=(13, 9))
