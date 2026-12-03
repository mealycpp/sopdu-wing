"""Fit checks for a candidate: horizontal faces on 0.2 layers (all Z), neighbour-panel overlap (no solid
above Z 0.8 shared), interference with collars / root rib / tip plug / spar+doubler (as built)."""
import sys, json
sys.path.insert(0, '/home/rscl/sopdu-wing')
import numpy as np, trimesh, manifold3d as m3
import wingspec as W
B = '/home/rscl/sopdu-wing/improve/01_bosses/build'
P = '/home/rscl/sopdu-wing/parts'
def man(tm): return m3.Manifold(m3.Mesh(np.asarray(tm.vertices, np.float32), np.asarray(tm.faces, np.uint32)))
def spar():
    a = m3.Manifold.cylinder(W.SPAR_X1 - W.SPAR_X0, W.SPAR_OD / 2, W.SPAR_OD / 2, 96)
    d = m3.Manifold.cylinder(W.SPAR_DOUBLER_X1 - W.SPAR_DOUBLER_X0, 3.0, 3.0, 96)
    rot = lambda m, x0: m.transform([[0, 0, 1, x0], [0, 1, 0, 0], [-1, 0, 0, W.SPAR_Z]])
    return rot(a, W.SPAR_X0) + rot(d, W.SPAR_DOUBLER_X0)
name = sys.argv[1]
M = {p: man(trimesh.load(f'{B}/{name}/{p}.stl')) for p in ('P1', 'P2', 'P3', 'P4')}
res = {}
for p in M:
    tm = trimesh.load(f'{B}/{name}/{p}.stl')
    nz = tm.face_normals[:, 2]
    z = np.round(tm.triangles_center[np.abs(nz) > 0.999][:, 2], 3)
    res[p + '_offlayer_z'] = sorted(set(float(v) for v in z if abs(v / 0.2 - round(v / 0.2)) > 1e-3))
for a, b in (('P1', 'P2'), ('P2', 'P3'), ('P3', 'P4')):
    I = (M[a] ^ M[b]); mm = I.to_mesh(); v = np.asarray(mm.vert_properties)[:, :3]
    res[f'{a}x{b}'] = dict(vol=round(I.volume(), 1), zmax=round(float(v[:, 2].max()), 3) if len(v) else 0.0)
S = spar()
others = {k: man(trimesh.load(f'{P}/{k}.stl')) for k in ('collar_1', 'collar_2', 'collar_3', 'root_rib', 'spar_tip_plug')}
others['spar+doubler'] = S
for p in M:
    for k, o in others.items():
        v = (M[p] ^ o).volume()
        if v > 1e-4: res[f'{p}^{k}'] = round(v, 4)
print(name, json.dumps(res))
