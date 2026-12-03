"""Gear bodies (final A/B, compound 1/2) with shapely + manifold3d (OCC booleans on ~1000-edge involute outlines
took > 20 min in cadquery; manifold does them in seconds).  Same drive frame and Y slabs as cad.py."""
import math, os, json, numpy as np, shapely, trimesh, manifold3d as mf
from shapely.geometry import Point, LineString
from shapely import affinity
from gears import gear_profile, root_r
from design import *
C2, C1, MO = layout(26, 93, -160)
HERE = os.path.dirname(os.path.abspath(__file__)); STL = os.path.join(HERE, '..', 'stl'); os.makedirs(STL, exist_ok=True)
RHO = 1.06e-3
def _xf(m, y0, y1):
    # local (x, y, z in [0,h]) -> world (X=x, Y=-(z - y1), Z=y)   (rotation, det +1)
    m = m.translate([0, 0, -y1])
    return m.transform(np.array([[1, 0, 0, 0], [0, 0, -1, 0], [0, 1, 0, 0]], float))
def mext(poly, y0, y1):
    polys = list(poly.geoms) if poly.geom_type == 'MultiPolygon' else [poly]
    rings = []
    for p in polys:
        p = shapely.geometry.polygon.orient(p, 1.0)
        rings.append(np.asarray(p.exterior.coords[:-1], float))
        rings += [np.asarray(h.coords[:-1], float) for h in p.interiors]
    cs = mf.CrossSection(rings, mf.FillRule.EvenOdd)
    return _xf(cs.extrude(y1 - y0), y0, y1)
def mcyl(cx, cz, r, y0, y1, seg=72):
    c = mf.Manifold.cylinder(y1 - y0, r, r, seg).translate([cx, cz, 0])
    return _xf(c, y0, y1)
def rot_gear(poly, deg, c): return affinity.translate(affinity.rotate(poly, deg, origin=(0, 0)), c[0], c[1])
def phase_align(fixed, prof, c, z, step=0.25):
    best = None
    for a in np.arange(0, 360.0 / z, step):
        p = rot_gear(prof, a, c); ov = p.intersection(fixed).area
        if best is None or ov < best[0]: best = (ov, a, p)
    return best[2], best[1], best[0]
def web_with_windows(c, rim_in, hub_r, n=5, w=3.0):
    disk = Point(*c).buffer(rim_in + 0.3, 128)
    ring = disk.difference(Point(*c).buffer(hub_r, 128))
    spokes = shapely.union_all([affinity.rotate(LineString([tuple(c), (c[0] + rim_in + 1, c[1])]).buffer(w / 2), a, origin=tuple(c))
                                for a in np.arange(0, 360, 360 / n) + 18])
    return disk.difference(ring.difference(spokes).buffer(-0.8).buffer(0.8))
def rimmed(teeth, c, rim_in, hub_r, y_rim, y_web, hub_y, n=5, w=3.0):
    rim = teeth.difference(Point(*c).buffer(rim_in, 128))
    web = web_with_windows(c, rim_in, hub_r, n, w)
    m = mext(rim, *y_rim) + mext(web, *y_web) + mcyl(c[0], c[1], hub_r, *hub_y)
    return m
FIN = GEARS['final']
# rev D (vehicle) lightening: tooth faces from the stress re-check (loads.py, rev D points), smaller hubs, thinner webs, 6 spokes
FACE_A = 10.0; FACE_B = 6.0; FACE_C2 = 10.0; FACE_C1BIG = 5.0; FACE_C1PIN = 10.0
HUB_FIN = max(R_CRANK.values()) + 2.0 + 1.6
WEB_FIN = 2.4; WEB_C = 2.0
HOLE_ANG = {20: 90.0, 25: 210.0, 30: 330.0}       # drive-frame angle of each crank-pin hole on gear A when assembled at TDC
PIN_HOLE = 3.95
def final_gear(side):
    m, z = FIN['m'], FIN['z']
    g = gear_profile(m, z, FIN['x'], bl=0.15)
    if side == 'A': teeth = rot_gear(g, 180.0, A_C); c = A_C; angs = HOLE_ANG
    else: teeth = rot_gear(g, 180.0 / z, B_C); c = B_C; angs = {k: 180.0 - a for k, a in HOLE_ANG.items()}
    rr = root_r(m, z, FIN['x'])
    y_rim = (Y['R'][0], Y['R'][0] + FACE_A) if side == 'A' else (Y['R'][0], Y['R'][0] + FACE_B)
    s = rimmed(teeth, c, rr - 1.6, HUB_FIN, y_rim, (Y['R'][0], Y['R'][0] + WEB_FIN), (Y['R'][0], Y['R'][0] + 6.0), n=6, w=2.6)
    s = s + mcyl(c[0], c[1], 4.5, Y['R'][0] + 5.9, Y['R'][1])                     # stub-dowel boss to the aft face
    for k, a in angs.items():
        r = R_CRANK[k]; hx, hz = c[0] + r * math.cos(math.radians(a)), c[1] + r * math.sin(math.radians(a))
        s = s - mcyl(hx, hz, PIN_HOLE / 2, Y['R'][0] - 1, Y['R'][0] + 5.2, 40)      # blind 5.2 from the front face (hub is 6.0)
    s = s - mcyl(c[0], c[1], 3.9 / 2, Y['R'][1] - 6.0, Y['R'][1] + 1, 40)             # 4 mm stub dowel, blind 7 from the aft face
    for a in [90.0, 210.0, 330.0]:                                                   # hub lightening pockets between the pin holes (aft side, 1.0 floor)
        aa = (180.0 - a) if side == 'B' else a
        aa = aa + 60.0
        px, pz = c[0] + 7.6 * math.cos(math.radians(aa)), c[1] + 7.6 * math.sin(math.radians(aa))
        s = s - mcyl(px, pz, 2.2, Y['R'][0] + WEB_FIN + 0.01, Y['R'][0] + 6.1, 32)
    return s, teeth, angs
def compound2(teethA):
    a = GEARS['c2_big']; b = GEARS['c2_pin']
    gp, ang, ov = phase_align(teethA, gear_profile(b['m'], b['z'], b['x'], bl=0.15), C2, b['z'])
    gb = rot_gear(gear_profile(a['m'], a['z'], a['x'], bl=0.12), ang, C2)
    rr = root_r(a['m'], a['z'], a['x'])
    s = rimmed(gb, C2, rr - 2.0, 6.6, (Y['F'][1] - FACE_C2, Y['F'][1]), (Y['F'][1] - FACE_C2, Y['F'][1] - FACE_C2 + WEB_C), (Y['F'][0], Y['R'][0] + 0.01), n=6, w=2.4)   # web on the bed side
    s = s + mext(gp, Y['R'][0], Y['R'][0] + FACE_C2) + mcyl(C2[0], C2[1], 6.6, Y['R'][0], Y['R'][1])
    s = s - mcyl(C2[0], C2[1], 4.4 / 2, -40, 40, 40)
    for y0, y1 in ((Y['F'][0] - 1, Y['F'][0] + 4.0), (Y['R'][1] - 4.0, Y['R'][1] + 1)):
        s = s - mcyl(C2[0], C2[1], 9.05 / 2, y0, y1)                                  # 684ZZ each end
    s = s - mcyl(C2[0], C2[1], 4.2, Y['F'][0] + 4.6, Y['R'][1] - 4.6, 48)             # rev D: 8.4 bore relief between the bearing seats
    return s, gb, ov
def compound1(c2big):
    a = GEARS['c1_big']; b = GEARS['c1_pin']
    gp, ang, ov = phase_align(c2big, gear_profile(b['m'], b['z'], b['x'], bl=0.12), C1, b['z'])
    gb = rot_gear(gear_profile(a['m'], a['z'], a['x'], bl=0.12), ang, C1)
    rr = root_r(a['m'], a['z'], a['x'])
    s = rimmed(gb, C1, rr - 1.8, 5.2, (Y['FF'][1] - FACE_C1BIG, Y['FF'][1]), (Y['FF'][1] - FACE_C1BIG, Y['FF'][1] - FACE_C1BIG + WEB_C), (Y['FF'][0], Y['FF'][1]), n=6, w=2.0)   # web on the bed side
    s = s + mext(gp, Y['F'][1] - FACE_C2 - 0.5, Y['F'][1]) + mcyl(C1[0], C1[1], 4.4, Y['FF'][1] - 0.01, Y['F'][1] - FACE_C2 - 0.4)
    s = s - mcyl(C1[0], C1[1], 3.4 / 2, -40, 40, 40)
    for y0, y1 in ((Y['FF'][0] - 1, Y['FF'][0] + 2.5), (Y['F'][1] - 2.5, Y['F'][1] + 1)):
        s = s - mcyl(C1[0], C1[1], 6.05 / 2, y0, y1, 48)                               # MR63ZZ each end
    return s, ov
def save(m, name):
    mm = m.to_mesh(); t = trimesh.Trimesh(np.asarray(mm.vert_properties)[:, :3], np.asarray(mm.tri_verts), process=True)
    parts = [b for b in t.split(only_watertight=False) if abs(b.volume) > 1.0]
    t = trimesh.util.concatenate(parts) if len(parts) > 1 else parts[0]
    t.export(os.path.join(STL, name + '.stl')); return t
if __name__ == '__main__':
    rep = {}
    gA, tA, angA = final_gear('A'); gB, tB, angB = final_gear('B')
    print('A-B overlap area (should be 0):', round(tA.intersection(tB).area, 4))
    c2, c2big, ov2 = compound2(tA); c1, ov1 = compound1(c2big)
    print('mesh overlap areas c2pin/A, c1pin/c2big:', round(ov2, 4), round(ov1, 4))
    for n, m in (('gear_final_A', gA), ('gear_final_B', gB), ('compound_2', c2), ('compound_1', c1)):
        t = save(m, n)
        rep[n] = dict(material='PAHT-CF', mass_g=round(t.volume * RHO, 2), volume_mm3=round(t.volume, 1), watertight=bool(t.is_watertight),
                      bodies=len(t.split(only_watertight=False)), bbox=np.round(t.bounds, 2).tolist())
        print(n, rep[n])
    json.dump(dict(parts=rep, hole_angles_A=angA, hole_angles_B=angB), open(os.path.join(HERE, '..', 'cad_gears_report.json'), 'w'), indent=1)
