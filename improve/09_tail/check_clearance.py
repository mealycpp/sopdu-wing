"""Clearance of the two all-moving halves (and hub) over the control range; rotations about each hinge axis."""
import io, contextlib, math, json, itertools
import numpy as np, trimesh
with contextlib.redirect_stdout(io.StringIO()):
    import gen_tail as G
from shapely.geometry import Point
def rot(v, axis, ang):
    a = axis / np.linalg.norm(axis)
    return v * math.cos(ang) + np.cross(a, v) * math.sin(ang) + np.outer(v @ a, a) * (1 - math.cos(ang))
# dense sample of the planform (CAD frame) incl. boundary, thickness ignored (+-2 mm envelope added to the result)
minx, miny, maxx, maxy = G.OUT.bounds
pts = [(x, y) for x in np.arange(minx, maxx, 2.0) for y in np.arange(miny, maxy, 2.0) if G.OUT.contains(Point(x, y))]
pts += list(np.asarray(G.OUT.exterior.coords))
P = np.array(pts)
def half_body(side, delta):
    ex, es, en = G.frame(side)
    hp = np.array([G.HX, side * G.YR, 0.0])
    xyz = np.outer(P[:, 0], es) + np.outer(P[:, 1], ex)          # relative to the hinge point, on the hinge plane
    xyz = rot(xyz, es, delta * side)
    return hp + xyz
hub = trimesh.load(f'{G.HERE}/tail_hub.stl')
hv = hub.vertices
from scipy.spatial import cKDTree
res = []
for dr, dl in itertools.product(range(-25, 26, 5), repeat=2):
    R = half_body(1, math.radians(dr)); Lf = half_body(-1, math.radians(dl))
    d = cKDTree(R).query(Lf)[0].min()
    dh = min(cKDTree(hv).query(R)[0].min(), cKDTree(hv).query(Lf)[0].min())
    res.append((dr, dl, d, dh))
res = np.array(res)
worst = res[res[:, 2].argmin()]; worst_h = res[res[:, 3].argmin()]
print('min half-half gap (mid-planes) %.1f mm at dR %d dL %d; min half-hub %.1f mm at %d/%d' % (worst[2], worst[0], worst[1], worst_h[3], worst_h[0], worst_h[1]))
json.dump(dict(range_deg=25, min_gap_half_half_mm=float(worst[2]), at=worst[:2].tolist(), min_gap_half_hub_mm=float(worst_h[3]),
               note='mid-plane point sampling at 2 mm; subtract ~4 mm for panel thickness (bosses 7.7 tall)'), open(f'{G.HERE}/clearance.json', 'w'), indent=1)
