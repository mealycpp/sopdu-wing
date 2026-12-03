"""SOPDU flapping drive rev D1 -- printable CAD (cadquery).  All STLs in the DRIVE frame:
X lateral (+ right wing), Y fore-aft (+ aft, = wing Y), Z up, origin = body centreline at wing-pivot height.
Print-ready copies (on the bed, P1S 256 mm) go to ../print/.  Run: python3 cad.py"""
import math, json, os, sys, numpy as np, shapely, trimesh
from shapely.geometry import Point, Polygon, LineString, box
from shapely import affinity
import cadquery as cq
from gears import gear_profile, tip_r, root_r
from design import *
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
STL = os.path.join(OUT, 'stl'); PRN = os.path.join(OUT, 'print'); os.makedirs(STL, exist_ok=True); os.makedirs(PRN, exist_ok=True)
PRINT = {}
RHO_PAHT = 1.06e-3; RHO_PETG = 1.25e-3        # g/mm^3, Bambu TDS
BETA, GAMMA, DELTA = 26, 93, -160
C2, C1, MO = layout(BETA, GAMMA, DELTA)
# ------------------------------------------------------------ helpers
def ext(poly, y0, y1):
    """shapely polygon in drive (X, Z) -> solid occupying drive Y in [y0, y1] (built in local frame, see to_world)."""
    polys = list(poly.geoms) if poly.geom_type == 'MultiPolygon' else [poly]
    solid = None
    for p in polys:
        p = shapely.geometry.polygon.orient(p, 1.0)
        wp = cq.Workplane('XY').workplane(offset=-y1).polyline(list(p.exterior.coords)[:-1]).close().extrude(y1 - y0)
        for h in p.interiors:
            hw = cq.Workplane('XY').workplane(offset=-y1 - 1).polyline(list(h.coords)[:-1]).close().extrude(y1 - y0 + 2)
            wp = wp.cut(hw)
        solid = wp if solid is None else solid.union(wp)
    return solid
def cyl(cx, cz, r, y0, y1):
    return cq.Workplane('XY').workplane(offset=-y1).center(cx, cz).circle(r).extrude(y1 - y0)
def to_world(wp):
    return wp.rotate((0, 0, 0), (1, 0, 0), 90)       # local (x, y, z) -> world (x, -z, y)
def export(wp, name):
    p = os.path.join(STL, name)
    cq.exporters.export(to_world(wp), p, tolerance=0.01, angularTolerance=0.1)
    m = trimesh.load(p)
    return m
def rot_gear(poly, deg, c): return affinity.translate(affinity.rotate(poly, deg, origin=(0, 0)), c[0], c[1])
def phase_align(fixed, prof, c, z, step=0.25):
    """rotate a gear profile (centred at origin) about its own axis so it meshes with 'fixed' (min overlap area)."""
    best = None
    for a in np.arange(0, 360.0 / z, step):
        p = rot_gear(prof, a, c); ov = p.intersection(fixed).area
        if best is None or ov < best[0]: best = (ov, a, p)
    return best[2], best[1], best[0]
def rimmed(teeth, c, rim_in, hub_r, y_rim, y_web, n_spokes=5, spoke_w=3.0, hub_y=None):
    """teeth ring full face (y_rim), web with windows (y_web), hub (hub_y or y_rim)."""
    rim = teeth.difference(Point(*c).buffer(rim_in, 128))
    disk = Point(*c).buffer(rim_in + 0.3, 128)
    ring = disk.difference(Point(*c).buffer(hub_r, 128))
    spokes = shapely.union_all([affinity.rotate(LineString([tuple(c), (c[0] + rim_in + 1, c[1])]).buffer(spoke_w / 2), a, origin=tuple(c))
                                for a in np.arange(0, 360, 360 / n_spokes) + 18])
    web = disk.difference(ring.difference(spokes).buffer(-0.8).buffer(0.8))
    s = ext(rim, *y_rim).union(ext(web.difference(Point(*c).buffer(hub_r - 0.3, 64)), *y_web))
    s = s.union(cyl(c[0], c[1], hub_r, *(hub_y or y_rim)))
    return s
# ------------------------------------------------------------ final gears A / B (+ crank webs)
FIN = GEARS['final']
HOLE_ANG = {20: 90.0, 25: 210.0, 30: 330.0}       # drive-frame angle of each crank-pin hole on gear A at TDC (all pins up = wings DOWN? see note)
PIN_HOLE = 3.95                                    # press fit for a 4 mm steel dowel (crank pin)
def final_gear(side):
    """side 'A' (right, centre A_C) or 'B' (left).  Teeth: A tooth 0 on the line of centres (towards B);
    B = mirror with a half-pitch shift so the pair meshes; pin holes mirrored -> exact mirror crank motion."""
    m, z = FIN['m'], FIN['z']
    g = gear_profile(m, z, FIN['x'], bl=0.15)
    if side == 'A':
        teeth = rot_gear(g, 180.0, A_C); c = A_C; angs = HOLE_ANG
    else:
        teeth = rot_gear(g, 180.0 / z, B_C); c = B_C; angs = {k: 180.0 - a for k, a in HOLE_ANG.items()}
    rr = root_r(m, z, FIN['x'])
    y_rim = (Y['R'][0], Y['R'][1]) if side == 'A' else (Y['R'][0], Y['R'][0] + 7.0)     # B only meshes A: 7 wide
    s = rimmed(teeth, c, rr - 2.4, 13.5, y_rim, (Y['R'][0], Y['R'][0] + 3.5), hub_y=(Y['R'][0], Y['R'][1]))
    # hub boss on the aft face towards the aft plate bearing (684ZZ inner race shoulder): r 4, Y 14.5..14.8 spacer is separate
    for k, a in angs.items():
        r = R_CRANK[k]; hx, hz = c[0] + r * math.cos(math.radians(a)), c[1] + r * math.sin(math.radians(a))
        s = s.cut(cyl(hx, hz, PIN_HOLE / 2, Y['R'][0] - 1, Y['R'][0] + 9.0))      # blind 9 mm from the front face
    s = s.cut(cyl(c[0], c[1], 3.9 / 2, Y['R'][1] - 9.0, Y['R'][1] + 1))            # 4 mm stub dowel, blind 9 from aft face
    return s, teeth, angs
def crank_web(side, angs):
    c = A_C if side == 'A' else B_C
    disk = Point(*c).buffer(WEB_R, 128)
    s = ext(disk, Y['web'][0], Y['web'][1])
    s = s.union(cyl(c[0], c[1], 4.5, Y['FF'][1] + 0.5, Y['web'][0]))             # hub forward to Y -14.5 (stub dowel socket)
    for k, a in angs.items():
        r = R_CRANK[k]; hx, hz = c[0] + r * math.cos(math.radians(a)), c[1] + r * math.sin(math.radians(a))
        s = s.cut(cyl(hx, hz, PIN_HOLE / 2, Y['web'][0] - 1, Y['web'][1] + 1))
    s = s.cut(cyl(c[0], c[1], 3.9 / 2, Y['FF'][1] - 1, Y['web'][0] + 2.2))
    # rev D lightening: three through-pockets between the pin holes
    for a in (150.0, 270.0, 30.0):
        aa = a if side == 'A' else 180.0 - a
        px, pz = c[0] + 7.0 * math.cos(math.radians(aa)), c[1] + 7.0 * math.sin(math.radians(aa))
        s = s.cut(cyl(px, pz, 2.0, Y['web'][0] - 1, Y['web'][1] + 1))
    return s
# ------------------------------------------------------------ compound gears
def compound1():
    a = GEARS['c1_big']; b = GEARS['c1_pin']
    gp, ang, ov = phase_align(C2BIG, gear_profile(b['m'], b['z'], b['x'], bl=0.12), C1, b['z'])
    gb = rot_gear(gear_profile(a['m'], a['z'], a['x'], bl=0.12), ang, C1)
    rr = root_r(a['m'], a['z'], a['x'])
    s = rimmed(gb, C1, rr - 2.0, 5.5, (Y['FF'][0], Y['FF'][1]), (Y['FF'][1] - 2.5, Y['FF'][1]), spoke_w=2.4)
    s = s.union(ext(gp, Y['FF'][1] - 0.01, Y['F'][1]))                            # pinion Y -15 .. -2.5
    s = s.cut(cyl(C1[0], C1[1], 3.4 / 2, -40, 40))
    for y0, y1 in ((Y['FF'][0] - 1, Y['FF'][0] + 2.5), (Y['F'][1] - 2.5, Y['F'][1] + 1)):
        s = s.cut(cyl(C1[0], C1[1], 6.05 / 2, y0, y1))                          # MR63ZZ 3x6x2.5 each end
    return s
def compound2():
    a = GEARS['c2_big']; b = GEARS['c2_pin']
    global C2BIG
    gp, ang, ov = phase_align(TEETH_A, gear_profile(b['m'], b['z'], b['x'], bl=0.15), C2, b['z'])
    gb = rot_gear(gear_profile(a['m'], a['z'], a['x'], bl=0.12), ang, C2)
    C2BIG = gb
    rr = root_r(a['m'], a['z'], a['x'])
    s = rimmed(gb, C2, rr - 2.2, 7.0, (Y['F'][0], Y['F'][1]), (Y['F'][1] - 3.0, Y['F'][1]), spoke_w=3.0, hub_y=(Y['F'][0], Y['R'][0] + 0.01))
    s = s.union(ext(gp, Y['R'][0], Y['R'][1]))
    s = s.cut(cyl(C2[0], C2[1], 4.4 / 2, -40, 40))
    for y0, y1 in ((Y['F'][0] - 1, Y['F'][0] + 4.0), (Y['R'][1] - 4.0, Y['R'][1] + 1)):
        s = s.cut(cyl(C2[0], C2[1], 9.05 / 2, y0, y1))                          # 684ZZ 4x9x4 each end
    return s
# ------------------------------------------------------------ pushrod (printed on edge; see REPORT)
HORN_W = 10.0
def pushrod(side, stroke=20):
    """straight link L_ROD c-c, drawn vertical at mid-stroke. Prints ON EDGE: every feature shares the flat face
    x = -6.5 (inboard for A, mirrored for B) -> no supports. Body 13 x 4, clevis arms 2.2 thick straddle the 10 mm horn."""
    x = A_C[0] if side == 'A' else B_C[0]; sx = 1 if side == 'A' else -1
    top, bot = (x, 0.0), (x, -L_ROD)
    X = lambda a, b: (x + sx * a, x + sx * b) if sx > 0 else (x + sx * b, x + sx * a)
    xa, xb = X(-4.0, 4.0)      # rev D: 8 wide body (Euler SF re-checked in loads_revD)
    # link top slants down on the pivot side so the horn (wing down, eye up) clears it at +-35 deg
    P = lambda a, z: (x + sx * a, z)
    link = box(xa, -L_ROD, xb, -18.0).union(Polygon([P(-4.0, -18.0), P(4.0, -18.0), P(1.0, -9.0), P(-6.5, -9.0), P(-6.5, -14.0)])).union(Point(*bot).buffer(6.5, 64))
    s = ext(link, Y['rod'][0], Y['rod'][1])
    s = s.cut(ext(box(x - 1.25, -L_ROD + 9.0, x + 1.25, -19.0), Y['rod'][0] - 1, Y['rod'][1] + 1))   # rev D lightening slot (weak-axis I unchanged)
    xa2, xb2 = X(-6.5, 4.0)
    arm = box(xa2, -12.5, xb2, 4.0)
    for sgn in (-1, 1):
        y0, y1 = sorted((sgn * (HORN_W / 2 + 0.2), sgn * (HORN_W / 2 + 0.2 + 2.2)))
        s = s.union(ext(arm, y0, y1))
    xa3, xb3 = X(-6.5, 1.0)
    s = s.union(ext(box(xa3, -12.5, xb3, -9.0), -(HORN_W / 2 + 2.4), HORN_W / 2 + 2.4))      # bridge under the horn (outboard edge at +1.0)
    s = s.cut(cyl(*top, 2.1 / 2, -10, 10))                                       # 2 mm pin / M2 through the horn eye
    seat = Point(*bot).buffer(9.05 / 2, 64).union(Polygon([(bot[0] - 9.05 / 2 * 0.7071, bot[1] + 9.05 / 2 * 0.7071 * 0),
                                                           (bot[0] + 9.05 / 2 * 0.7071, bot[1]), (bot[0], bot[1] + 9.05 / 2 * 1.30)]).buffer(0))
    s = s.cut(ext(Point(*bot).buffer(9.05 / 2, 64), -3, 3))                     # 684ZZ 4x9x4, full eye width
    return s
# ------------------------------------------------------------ frame
PIV = [np.array([P_HALF, 0.0]), np.array([-P_HALF, 0.0])]
BOSS_R = 5.0      # rev D: 10 mm pivot boss (pin bending/boss stress in loads_revD)
STANDOFFS = None
def frame_points():
    pts = [A_C, B_C, C1, C2, PIV[0], PIV[1]]
    return pts
def standoff_positions():
    """M2 through-bolt + printed tube (OD 5) positions: clear of every gear tip circle and pushrod sweep by >= 1.5."""
    circles = [(A_C, tip_r(1.25, 40, 0)), (B_C, tip_r(1.25, 40, 0)), (C1, tipR('c1_big')), (C2, tipR('c2_big')),
               (C2, tipR('c2_pin')), (C1, tipR('c1_pin')), (MO, 2.0), (A_C, WEB_R), (B_C, WEB_R)]
    keep = []
    cand = [np.array(p) for p in [(47, -22), (-47, -22), (40, -78), (-44, -70), (-12, -102), (25, -100), (0, -24)]]
    for p in cand:
        # also clear the pushrod/clevis sweep: |x - +-25| > 9 for z > -60 and the root-fitting sweep (z > -14 near pivots)
        ok = all(np.hypot(*(p - c)) > r + 2.5 + 1.5 for c, r in circles)
        ok = ok and not (abs(abs(p[0]) - A_C[0]) < 12.5 and p[1] > -58)
        if ok: keep.append(p)
    return keep
def plate(which):
    so = standoff_positions()
    pts = [A_C, B_C, C1, C2] + list(so)
    hull = shapely.MultiPoint([tuple(p) for p in pts]).convex_hull.buffer(6.0, 24)
    # pivot ears: band from the hull up to each pivot boss
    ears = [LineString([tuple(PIV[i]), (PIV[i][0] * 0.62, -40.0)]).buffer(6.0).union(LineString([tuple(PIV[i]), (PIV[i][0] * 1.0, -28.0)]).buffer(5.0)) for i in (0, 1)]
    outline = shapely.union_all([hull] + ears + [Point(*p).buffer(BOSS_R + 1, 64) for p in PIV])
    if which == 'front':
        outline = outline.union(Point(*MO).buffer(19.0, 64))                     # motor-cage standoff ring
    # lightening: everything inside, minus 7 mm lands around bearings/bosses/standoffs and 5 mm perimeter
    lands = [Point(*c).buffer(6.6, 64) for c in (A_C, B_C, C1, C2)] + [Point(*p).buffer(4.2, 32) for p in so] + [Point(*p).buffer(BOSS_R + 1.5, 64) for p in PIV]
    if which == 'front':
        lands += [Point(*MO).buffer(6.0, 64)] + [Point(MO[0] + 17.0 * math.cos(math.radians(a)), MO[1] + 17.0 * math.sin(math.radians(a))).buffer(4.0, 32) for a in (90, 210, 330)]
    ribs = [LineString([tuple(a), tuple(b)]).buffer(1.25) for a, b in [(A_C, B_C), (A_C, C2), (C2, C1), (C1, B_C), (A_C, PIV[0]), (B_C, PIV[1]), (C2, B_C), (C1, A_C)]]
    ribs += [LineString([tuple(p), tuple(q)]).buffer(1.1) for p in so for q in (A_C, B_C, C1, C2) if np.hypot(*(p - q)) < 45]
    inner = outline.buffer(-3.6)
    pockets = inner.difference(shapely.union_all(lands + ribs)).buffer(-0.6).buffer(0.6)
    pockets = shapely.MultiPolygon([g for g in getattr(pockets, 'geoms', [pockets]) if g.area > 12]) if not pockets.is_empty else pockets
    face = outline.difference(pockets).simplify(0.05)
    y0, y1 = Y['plate_front'] if which == 'front' else Y['plate_aft']
    s = ext(face, y0, y1)
    inward = 1 if which == 'front' else -1               # direction of the box interior in Y
    yin = y1 if which == 'front' else y0
    yout = y0 if which == 'front' else y1
    # bearing bosses (684ZZ, 4 wide) on the OUTER face for the crank stubs; axle bosses for c1 (3 mm) and c2 (4 mm)
    for c in (A_C, B_C):
        yb = sorted((yin, yin + 2.4 * inward))
        s = s.union(cyl(c[0], c[1], 7.0, *yb))                                   # bearing boss on the INNER face (outer face stays flat)
        ys = sorted((yin + 2.4 * inward, yout - 0.6 * inward))
        s = s.cut(cyl(c[0], c[1], 9.05 / 2, *ys))                                # 684ZZ seat, 0.6 mm lip on the outer face
        s = s.cut(cyl(c[0], c[1], 6.5 / 2, -60, 60))                             # dowel / inner-race clearance through the lip
    for c, d in ((C1, 2.95), (C2, 3.95)):                                         # fixed axles (light press + retaining compound)
        s = s.cut(cyl(c[0], c[1], d / 2, -60, 60))
    # pivot bosses reach the knuckle faces (Y -+5.2)
    yk = -(HORN_W / 2 + Y['boss_gap']) if which == 'front' else (HORN_W / 2 + Y['boss_gap'])
    for p in PIV:
        s = s.union(cyl(p[0], p[1], BOSS_R, min(yin, yk), max(yin, yk)))
        s = s.cut(cyl(p[0], p[1], 3.05 / 2, -60, 60))
    for p in so:
        s = s.cut(cyl(p[0], p[1], 2.2 / 2, -60, 60))
    if which == 'front':
        s = s.cut(cyl(MO[0], MO[1], 7.0 / 2, -60, 60))                           # motor shaft / pinion hub pass
        for a in (90, 210, 330):
            s = s.cut(cyl(MO[0] + 17.0 * math.cos(math.radians(a)), MO[1] + 17.0 * math.sin(math.radians(a)), 2.2 / 2, -60, 60))
    return s, so
def standoff_tube(p, y0, y1, name):
    s = cyl(p[0], p[1], 2.6, y0, y1).cut(cyl(p[0], p[1], 1.15, y0 - 1, y1 + 1))
    return s
def motor_cage_plate():
    """motor base plate in front of the front plate: AS2303 base mounts here (M2, slotted 12-19 mm cross pattern);
    joined to the front plate by 3 tubes on R 17 (lengths set by the measured shaft protrusion, see REPORT)."""
    y1 = Y['plate_front'][0] - 1.0 - 16.5 - 0.5; y0 = y1 - 2.0      # bell 1 mm off the plate, 16.5 motor length
    disk = shapely.union_all([Point(*MO).buffer(11.5, 96)] + [LineString([tuple(MO), (MO[0] + 17.0 * math.cos(math.radians(a)), MO[1] + 17.0 * math.sin(math.radians(a)))]).buffer(3.6) for a in (90, 210, 330)]
                             + [Point(MO[0] + 17.0 * math.cos(math.radians(a)), MO[1] + 17.0 * math.sin(math.radians(a))).buffer(3.6, 32) for a in (90, 210, 330)])   # rev D spider
    lands = [Point(*MO).buffer(6.0)] + [Point(MO[0] + 17.0 * math.cos(math.radians(a)), MO[1] + 17.0 * math.sin(math.radians(a))).buffer(4.0) for a in (90, 210, 330)]
    slots = shapely.union_all([LineString([(MO[0] + 6.0 * math.cos(math.radians(a)), MO[1] + 6.0 * math.sin(math.radians(a))),
                                           (MO[0] + 9.5 * math.cos(math.radians(a)), MO[1] + 9.5 * math.sin(math.radians(a)))]).buffer(1.1) for a in (45, 135, 225, 315)])
    face = disk.difference(slots).difference(Point(*MO).buffer(3.0))
    s = ext(face, y0, y1)
    for a in (90, 210, 330):
        s = s.cut(cyl(MO[0] + 17.0 * math.cos(math.radians(a)), MO[1] + 17.0 * math.sin(math.radians(a)), 2.2 / 2, y0 - 1, y1 + 1))
    return s, (y0, y1)
# ------------------------------------------------------------ build
if __name__ == '__main__':
    parts = {}
    angA = HOLE_ANG; angB = {k: 180.0 - a for k, a in HOLE_ANG.items()}   # gears: cad_gears.py (manifold3d)
    parts['crank_web_A'] = (crank_web('A', angA), 'PAHT-CF', 'web')
    parts['crank_web_B'] = (crank_web('B', angB), 'PAHT-CF', 'web')
    parts['pushrod_A'] = (pushrod('A'), 'PAHT-CF', 'rod')
    parts['pushrod_B'] = (pushrod('B'), 'PAHT-CF', 'rod')
    fp, so = plate('front'); ap, _ = plate('aft')
    parts['plate_front'] = (fp, 'PAHT-CF', 'plate')
    parts['plate_aft'] = (ap, 'PAHT-CF', 'plate')
    mc, (my0, my1) = motor_cage_plate()
    parts['motor_plate'] = (mc, 'PAHT-CF', 'plate')
    for i, p in enumerate([]):  # rev D: standoffs are 4/2 CF tubes (hardware list)
        parts[f'standoff_{i}'] = (standoff_tube(p, Y['plate_front'][1], Y['plate_aft'][0], ''), 'PETG-CF', 'tube')   # inner face to inner face
    for i, a in enumerate(()):   # rev D: motor tubes are 4/2 CF tubes (hardware list)
        q = (MO[0] + 17.0 * math.cos(math.radians(a)), MO[1] + 17.0 * math.sin(math.radians(a)))
        parts[f'motor_tube_{i}'] = (standoff_tube(q, my1, Y['plate_front'][0], ''), 'PETG-CF', 'tube')
    rep = {}
    meshes = {}
    only = sys.argv[1:]
    for name, (wp, mat, kind) in parts.items():
        if only and not any(name.startswith(o) for o in only): continue
        m = export(wp, name + '.stl'); meshes[name] = m
        rho = RHO_PAHT if mat == 'PAHT-CF' else RHO_PETG
        rep[name] = dict(print_note=PRINT.get(name.split('_')[0], ''),material=mat, kind=kind, mass_g=round(m.volume * rho, 2), volume_mm3=round(m.volume, 1), watertight=bool(m.is_watertight),
                         bodies=len(m.split(only_watertight=False)), bbox=np.round(m.bounds, 2).tolist())
        print(name, rep[name], flush=True)
    if only:
        old = json.load(open(os.path.join(OUT, 'cad_report.json')))['parts']; old.update(rep); rep = old
    json.dump(dict(parts=rep, layout=dict(C1=C1.tolist(), C2=C2.tolist(), MO=MO.tolist(), A=A_C.tolist(), B=B_C.tolist(), P_HALF=P_HALF,
                                          standoffs=[p.tolist() for p in so], motor_plate_Y=[my0, my1], hole_angles_A=angA, hole_angles_B=angB)),
              open(os.path.join(OUT, 'cad_report.json'), 'w'), indent=1)
