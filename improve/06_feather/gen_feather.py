"""SOPDU wing -- active root FEATHERING mechanism (optional), CadQuery, GLOBAL wing frame (wingspec.py).
Replaces root_fitting.stl when feathering is fitted. Interface kept: flap pin 3.0 (bore 3.2) along Y at X 0, Z 4.4;
pushrod eye 2.0 at X -16, Z 4.4; spar 6 mm doubler on the axis Y 0, Z 4.4 from X 8; root rib X 40..43.6 untouched.

Parts
  feather_yoke.stl       flaps with the wing, does NOT feather. Knuckle + drive horn + tube carrying two 6x10x3 ball
                         bearings (X 8.5..11.5 and 36.6..39.6) in which the spar doubler turns about its own axis.
                         Print standing on the outboard tube face (X 39.6 on the bed, build toward -X), no supports:
                         pin and eye bores are teardrops pointing -X, bore floor is a 45 deg cone.
  feather_horn.stl       bonded (epoxy) to the doubler at X 11.8..17.5, exits through the yoke window on +Y; finger
                         runs inboard at Y 15 to a boss whose M2 ball stud puts the ball centre ON the flap axis
                         (X 0, Y 15, Z 4.4) -> flapping does not feed into feathering. Print on its X 17.5 face.
  feather_eccentric.stl  body side, on the flap crank shaft (bore param, D-flat, M2 set screw); three ball-stud holes
                         for feather amplitude 15 / 20 / 25 deg (radii from linkage_kin.json); phase set at assembly.
"""
import sys, math, json, os
sys.path.insert(0, '/home/rscl/sopdu-wing')
import cadquery as cq
import trimesh, numpy as np
import shapely
from shapely.geometry import Point, Polygon, box
import wingspec as W

H = '/home/rscl/sopdu-wing/improve/06_feather'
RHO = W.PETG_CF_DENSITY
Zs = W.SPAR_Z                     # 4.4
PIN_B = W.PIVOT_PIN_D + 0.2       # 3.2
EYE_X, EYE_B = W.DRIVE_ARM_X, W.PUSHROD_HOLE_D   # -16, 2.0
SPAR_X0 = W.SPAR_X0               # 8
RIB_X = W.ROOT_RIB_X              # 40

# bearings: 6x10x3 (NMB L-1060ZZ class), outer race glued in the yoke, inner race glued on the doubler
BR_ID, BR_OD, BR_W = 6.0, 10.0, 3.0
SEAT_D = 10.05                    # glued seat (Loctite 638 / epoxy), not a press fit in a print
PASS_D = 10.4                     # bearing 1 passes through to its seat
B1 = (8.5, 11.5)
YOKE_X1 = RIB_X - 0.4             # 39.6
B2 = (YOKE_X1 - BR_W, YOKE_X1)    # 36.6 .. 39.6
TUBE_R = 7.0
BLOCK_X1 = 5.5                    # 10-wide knuckle block ends; tube (R7) starts outboard of the clevis tines
WIN = (12.3, 17.7)                # window for the horn arm, +Y side
WIN_HALF = 50.0                   # deg about +Y (horn arm +-16.6 deg + feather +-25 deg + margin)
# horn
COL = (11.8, 17.5); COL_OD = 9.4; COL_ID = W.ROOT_SOCKET_BORE    # 6.1 on the 6.0 doubler (epoxy)
ARM_X = (13.0, 17.5)
RB = 15.0                         # ball radius from the feather (spar) axis
FIN_W, FIN_H = 5.0, 6.0
BOSS_X0 = 4.5                     # boss face; ball centre 4.5 mm from it -> X 0 (shim the stud to suit)


def x_extrude_profile(poly_xz, y0, y1):
    """shapely polygon in (X, Z) -> solid between Y y0..y1 (workplane XZ normal is -Y)."""
    pts = list(poly_xz.exterior.coords)[:-1]
    wp = cq.Workplane('XZ', origin=(0, y1, 0)).polyline(pts).close().extrude(y1 - y0)
    for hole in poly_xz.interiors:
        h = cq.Workplane('XZ', origin=(0, y1, 0)).polyline(list(hole.coords)[:-1]).close().extrude(y1 - y0)
        wp = wp.cut(h)
    return wp


def teardrop_xz(cx, cz, r, n=48):
    """hole profile with its point toward -X (= up in print)."""
    pts = []
    for k in range(n + 1):
        a = math.radians(225) - math.radians(270) * k / n       # skip the -X quadrant
        pts.append((cx + r * math.cos(a), cz + r * math.sin(a)))
    pts.append((cx - r * math.sqrt(2), cz))
    return Polygon(pts).buffer(0)


def yoke():
    # --- 2.5D knuckle/horn block, Y -5..5 ---
    web = shapely.union_all([
        Point(EYE_X, Zs).buffer(2.6 + 1.0, 64),
        box(EYE_X, Zs - 6.0, BLOCK_X1 + 1.0, Zs + 6.0),
    ]).convex_hull
    slot = shapely.union_all([Point(-11.5, Zs).buffer(2.5, 48), Point(-5.5, Zs).buffer(2.5, 48),
                              box(-11.5, Zs - 2.5, -5.5, Zs + 2.5)])           # lightening slot, flanges 3.5
    web = web.difference(slot)
    blk = x_extrude_profile(web, -5.0, 5.0)
    # --- tube R7 from X 5.5 to 39.6 ---
    tube = cq.Workplane('YZ', origin=(BLOCK_X1, 0, Zs)).circle(TUBE_R).extrude(YOKE_X1 - BLOCK_X1)
    body = blk.union(tube)
    # chamfer block corners that overhang the tube footprint in print (radius 7.8 > 7): trim to R 7.4 cylinder
    # (only the block X 0..5.5 region; the horn tail inboard of X 0 is inside the print column anyway)
    # --- bores ---
    bore_pass = cq.Workplane('YZ', origin=(B1[1], 0, Zs)).circle(PASS_D / 2).extrude(B2[0] - B1[1])
    seat1 = cq.Workplane('YZ', origin=(B1[0], 0, Zs)).circle(SEAT_D / 2).extrude(B1[1] - B1[0])
    seat2 = cq.Workplane('YZ', origin=(B2[0], 0, Zs)).circle(SEAT_D / 2).extrude(YOKE_X1 - B2[0] + 0.5)
    # 45 deg cone floor from R 5.03 at X 8.5 to R 3.5 at X 6.97 (self-supporting in print; clears the spar end at X 8)
    cone = cq.Workplane('YZ', origin=(B1[0] - (SEAT_D / 2 - 3.5), 0, Zs)).circle(3.5) \
        .workplane(offset=SEAT_D / 2 - 3.5).circle(SEAT_D / 2).loft()
    body = body.cut(bore_pass).cut(seat1).cut(seat2).cut(cone)
    # --- window for the horn arm (+Y), X 12.3..17.7, +-42 deg about +Y ---
    a = math.radians(WIN_HALF); R = TUBE_R + 1
    wedge = Polygon([(0, 0), (R * 2 * math.cos(a), -R * 2 * math.sin(a)), (R * 2, 0), (R * 2 * math.cos(a), R * 2 * math.sin(a))])
    wpts = [(y, Zs + z) for y, z in list(wedge.exterior.coords)[:-1]]
    win = cq.Workplane('YZ', origin=(WIN[0], 0, 0)).polyline(wpts).close().extrude(WIN[1] - WIN[0])
    body = body.cut(win)
    # --- flap pin + pushrod eye: teardrops along Y ---
    for cx, r in ((0.0, PIN_B / 2), (EYE_X, EYE_B / 2)):
        td = teardrop_xz(cx, Zs, r)
        body = body.cut(x_extrude_profile(td, -6, 6))
    return body


def horn():
    col = cq.Workplane('YZ', origin=(COL[0], 0, Zs)).circle(COL_OD / 2).circle(COL_ID / 2).extrude(COL[1] - COL[0])
    # arm: thin (Z +-2) inside the yoke window, Z +-3 outside R 8.2
    arm_in = cq.Workplane('XY').box(ARM_X[1] - ARM_X[0], 8.6 - 3.5, 4.0, centered=False).translate((ARM_X[0], 3.5, Zs - 2.0))
    arm_out = cq.Workplane('XY').box(ARM_X[1] - ARM_X[0], RB + FIN_W / 2 - 8.2, FIN_H, centered=False).translate((ARM_X[0], 8.2, Zs - FIN_H / 2))
    fin = cq.Workplane('XY').box(ARM_X[1] - BOSS_X0, FIN_W, FIN_H, centered=False).translate((BOSS_X0, RB - FIN_W / 2, Zs - FIN_H / 2))
    boss = cq.Workplane('YZ', origin=(BOSS_X0, RB, Zs)).circle(3.4).extrude(6.0)
    h = col.union(arm_in).union(arm_out).union(fin).union(boss)
    # M2 ball-stud hole along X (1.6 tap drill, 7 deep) + keep the bore clean
    h = h.cut(cq.Workplane('YZ', origin=(BOSS_X0 - 0.1, RB, Zs)).circle(0.8).extrude(7.0))
    h = h.cut(cq.Workplane('YZ', origin=(COL[0] - 1, 0, Zs)).circle(COL_ID / 2).extrude(COL[1] - COL[0] + 2))
    return h


def eccentric(shaft_d=3.0, radii=None):
    """Body side. Local frame: crank-shaft axis = Z, disc in XY. Exported in its own frame (body is not in wingspec)."""
    radii = radii or {15: 3.29, 20: 4.32, 25: 5.33}
    disc = cq.Workplane('XY').circle(8.0).extrude(3.0)
    hub = cq.Workplane('XY').workplane(offset=3.0).circle(4.5).extrude(4.0)
    e = disc.union(hub)
    flat = shaft_d / 2 - 0.4
    shaft = cq.Workplane('XY').workplane(offset=-1).circle(shaft_d / 2 + 0.1).extrude(10) \
        .cut(cq.Workplane('XY').box(10, 10, 12, centered=(False, True, False)).translate((flat, 0, -1)))
    e = e.cut(shaft)
    e = e.cut(cq.Workplane('YZ', origin=(0, 0, 5.0)).circle(0.8).extrude(6))          # M2 set screw (tap 1.6) on the flat
    for k, (amp, r) in enumerate(sorted(radii.items())):
        ang = math.radians(90 + 120 * k)
        e = e.cut(cq.Workplane('XY').workplane(offset=-1).center(r * math.cos(ang), r * math.sin(ang)).circle(0.8).extrude(5))
        # engraved amplitude mark (shallow notch at the rim on the hole's radial line)
        e = e.cut(cq.Workplane('XY').workplane(offset=2.4).center(7.4 * math.cos(ang), 7.4 * math.sin(ang)).rect(0.8, 0.8).extrude(1))
    return e


def export(wp, name):
    p = f'{H}/{name}.stl'
    cq.exporters.export(wp, p, tolerance=0.01, angularTolerance=0.1)
    m = trimesh.load(p)
    return m, dict(volume_mm3=round(float(m.volume), 1), mass_g=round(float(m.volume) * RHO, 3), watertight=bool(m.is_watertight),
                   bodies=len(m.split(only_watertight=False)), bbox_min=[round(float(v), 3) for v in m.bounds[0]],
                   bbox_max=[round(float(v), 3) for v in m.bounds[1]])


def section_check():
    """Bending section modulus about Y (flapping moment) of the slotted tube at the window and of the block."""
    ann = Point(0, 0).buffer(TUBE_R, 256).difference(Point(0, 0).buffer(PASS_D / 2, 256))
    a = math.radians(WIN_HALF)
    wedge = Polygon([(0, 0), (20 * math.cos(a), -20 * math.sin(a)), (20, 0), (20 * math.cos(a), 20 * math.sin(a))])
    out = {}
    for tag, sec in (('tube between bearings', ann), ('tube at window', ann.difference(wedge))):
        # (y, z) coordinates; centroid z and I about the horizontal (Y) axis
        tri = shapely.delaunay_triangles(sec.segmentize(0.1)); A = 0; Iz = 0; Sz = 0
        for t in tri.geoms:
            if not sec.buffer(1e-6).contains(t.centroid): continue
            ar = t.area; cz = t.centroid.y; A += ar; Sz += ar * cz
        zc = Sz / A
        pts = np.array(sec.exterior.coords)
        # numeric I by fine grid
        ys, zs = np.meshgrid(np.arange(-TUBE_R, TUBE_R, 0.02), np.arange(-TUBE_R, TUBE_R, 0.02))
        inside = shapely.contains_xy(sec, ys.ravel(), zs.ravel())
        z = zs.ravel()[inside]; dA = 0.02 ** 2
        zc = z.mean(); I = float(((z - zc) ** 2).sum() * dA); c = float(np.max(np.abs(z - zc)))
        out[tag] = dict(area_mm2=round(float(inside.sum() * dA), 2), I_mm4=round(I, 1), Z_mm3=round(I / c, 1))
    blk = box(-5, -6, 5, 6).difference(Point(0, 0).buffer(PIN_B / 2, 64))
    I = 10 * 12 ** 3 / 12 - math.pi * PIN_B ** 4 / 64
    out['block at pin (Y 10 x Z 12, pin bore)'] = dict(I_mm4=round(I, 1), Z_mm3=round(I / 6, 1))
    I = 2 * (10 * 3.5 ** 3 / 12 + 10 * 3.5 * (6 - 1.75) ** 2)
    out['block at slot (2 flanges 3.5)'] = dict(I_mm4=round(I, 1), Z_mm3=round(I / 6, 1))
    return out


if __name__ == '__main__':
    kin = json.load(open(f'{H}/linkage_kin.json'))
    radii = {15: kin['th0 15']['geo']['ee'], 20: kin['nominal']['geo']['ee'], 25: kin['th0 25']['geo']['ee']}
    rep = {}
    y = yoke(); my, rep['feather_yoke'] = export(y, 'feather_yoke')
    hh = horn(); mh, rep['feather_horn'] = export(hh, 'feather_horn')
    ec = eccentric(3.0, radii); me, rep['feather_eccentric'] = export(ec, 'feather_eccentric')
    rep['feather_eccentric']['stud_radii_mm'] = {str(k): round(v, 3) for k, v in radii.items()}
    rep['feather_eccentric']['frame'] = 'local: crank-shaft axis Z, shaft 3.0 D-flat (parameter)'
    # interference check yoke vs horn over the feather range (+-25 deg about the spar axis)
    inter = {}
    for th in (-25, -20, 0, 20, 25):
        R = trimesh.transformations.rotation_matrix(math.radians(th), [1, 0, 0], [0, 0, Zs])
        m2 = mh.copy(); m2.apply_transform(R)
        try:
            v = trimesh.boolean.intersection([my, m2], engine='manifold').volume
        except Exception as ex:
            v = f'err {ex}'
        inter[th] = round(float(v), 4) if not isinstance(v, str) else v
    rep['yoke_horn_interference_mm3_vs_feather_deg'] = inter
    # ball centre check
    rep['ball_centre_target'] = [0.0, RB, Zs]
    rep['sections'] = section_check()
    # assembly preview: yoke + horn + bearings + doubler stub + root rib
    parts = [my, mh]
    for b in (B1, B2):
        ring = trimesh.creation.annulus(BR_ID / 2, BR_OD / 2, BR_W)
        ring.apply_transform(trimesh.transformations.rotation_matrix(math.pi / 2, [0, 1, 0]))
        ring.apply_translation([(b[0] + b[1]) / 2, 0, Zs]); parts.append(ring)
    sp = trimesh.creation.annulus(2.0, 3.0, 60 - SPAR_X0)
    sp.apply_transform(trimesh.transformations.rotation_matrix(math.pi / 2, [0, 1, 0])); sp.apply_translation([(SPAR_X0 + 60) / 2, 0, Zs]); parts.append(sp)
    rib = '/home/rscl/sopdu-wing/parts/root_rib.stl'
    if os.path.exists(rib): parts.append(trimesh.load(rib))
    asm = trimesh.util.concatenate(parts); asm.export(f'{H}/feather_assembly_preview.stl')
    m_bear = 2 * 7.8e-3 * math.pi / 4 * (BR_OD ** 2 - BR_ID ** 2) * BR_W * 0.75    # ~75 % solid steel, estimate
    rep['mass_summary_g'] = dict(yoke=rep['feather_yoke']['mass_g'], horn=rep['feather_horn']['mass_g'],
                                 bearings_2x_est=round(m_bear, 2), ball_stud_and_link_est=0.6, pushrod_2mm_carbon_60mm_est=0.3,
                                 eccentric_body_side=rep['feather_eccentric']['mass_g'])
    ms = rep['mass_summary_g']
    rep['mass_summary_g']['wing_side_total'] = round(ms['yoke'] + ms['horn'] + ms['bearings_2x_est'] + ms['ball_stud_and_link_est'], 2)
    rep['mass_summary_g']['replaces_root_fitting_g'] = 6.194
    json.dump(rep, open(f'{H}/feather_parts.json', 'w'), indent=1)
    print(json.dumps(rep, indent=1))
