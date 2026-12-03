"""
SOPDU bionic bird -- fuselage ("body") generator, improvement round agent 08.

BODY frame (mm): origin on the centreline at the wing-spar station, at the height of the flapping
pivots.  x = AFT, y = RIGHT, z = UP.  Pivot pins at (0, +-YP, 0), pin axis = wing chord direction,
tilted 6 deg nose-up (wing incidence) about y.

Pieces (each fits the P1S 256 bed, <= 240):
  body_chassis.stl   PETG-CF  structural shell x -108..98: clevis shelves + drive side-webs,
                              battery deck, FC deck, dorsal-hatch ledges, boom socket, couplers
  body_head.stl      PETG/PLA head + neck fairing (beak, eyes), slips on the front coupler
  body_tailcone.stl  PETG/PLA tail cone, slides over the boom onto the aft coupler
  body_hatch.stl     PETG/PLA dorsal hatch (drive access)
  clevis_R.stl / clevis_L.stl  PETG-CF 2.5D clevis blocks, 6 deg incidence built in
  shim.stl           2.0 mm shim washer (x4)
Run:  python gen_body.py   (writes STLs + body_geom.json in this folder)
"""
import json, math, os, sys
import numpy as np
import trimesh
import shapely
from shapely.geometry import Polygon, LineString, Point, box as sbox
from shapely import affinity
from manifold3d import Manifold, Mesh

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, "/home/rscl/sopdu-wing")
import wingspec as W  # noqa: E402  (read-only)

# ------------------------------------------------------------------ interface numbers
INC_DEG = 6.0                     # wing root incidence (SWEEP.md / BUILD_NOTES section 11)
YP = 22.0                         # pivot half-spacing: horn tips (18.6 inboard) clear by 2x3.4 mm
PIN_D = W.PIVOT_PIN_D             # 3.0 steel pin
KNUCKLE_T = 10.0                  # root fitting thickness along the pin (gen_root FT)
SHIM_T = 2.0                      # BUILD_NOTES rev C: two 2 mm shims
GAP = KNUCKLE_T + 2 * SHIM_T      # 14.0 between cheeks
CHEEK_T = 3.0
CHEEK_W = 10.0                    # clevis block width along y (YP +- 5)
PIN_HOLE = 2.9                    # printed, ream 3.0 -> press fit; CA one end
SHELF_Z = -15.5                   # clevis block bottom face = chassis shelf top
SHELF_T = 1.6
BOOM_OD = 6.0                     # 6/4 carbon tube (same stock as the wing doubler)
BOOM_BORE = 6.15
BOOM_Z = -12.0
SOCK_X0, SOCK_X1 = 62.0, 98.0     # 34.5 mm engagement in the chassis (1.5 end wall)
# payload envelopes (x0,x1, y half, z0,z1)
DRIVE = dict(x=(-30.0, 30.0), yh=20.0, z=(-42.0, -12.0))
BATT = dict(x=(-96.0, -32.0), yh=16.5, z=(-38.6, -22.0))      # fits 57x31x12 (650) and 62.5x16.2x14.7 (450 long)
BATT_DECK_Z = -38.6
FC = dict(x=(38.0, 74.0), yh=15.0, z=(-30.0, -21.0))          # 20x20 F4 stack on 4 mm standoffs
FC_DECK_Z = -31.6
# split stations
X_NOSE, X_HEAD1 = -197.0, -100.0
X_CH0, X_CH1 = -100.0, 90.0
X_TAIL1 = 180.0
CPL = 5.0                         # coupler engagement each side of a joint
HATCH_X = (-38.0, 44.0)
HATCH_Z = 6.0                     # hatch = skin above this plane in HATCH_X

T_CHASSIS = 0.5                   # PETG-CF skin (lattice-windowed, covered with ripstop)
T_FAIR = 0.42                     # 1 line (fairings: head, tail cone, hatch)
T_CPL = 0.5
CLR = 0.15

RHO = dict(petg_cf=1.30e-3, petg=1.27e-3, pla=1.24e-3, lwpla=0.75e-3)

# ------------------------------------------------------------------ outer shape (bird)
# x, half-width a, top half-height bt, bottom half-height bb, centre z0, exponent n
KEY = np.array([
    # x      a     bt    bb    z0     n
    [-197.0, 0.6, 0.6, 0.6, -4.0, 2.0],
    [-190.0, 3.2, 2.6, 2.4, -4.0, 2.0],     # beak
    [-181.0, 6.0, 4.6, 4.2, -3.5, 2.0],
    [-174.0, 9.5, 8.5, 7.5, -2.5, 2.2],     # head front
    [-163.0, 12.5, 12.0, 11.0, -2.5, 2.2],  # head (eyes)
    [-151.0, 11.5, 11.5, 12.0, -4.5, 2.2],
    [-140.0, 10.5, 9.5, 13.5, -9.5, 2.2],   # nape (neck narrow)
    [-124.0, 14.0, 10.5, 18.0, -15.5, 2.4],
    [-108.0, 22.0, 13.0, 23.0, -20.0, 2.8],  # neck base / crop
    [-92.0, 27.5, 16.5, 26.0, -20.5, 3.0],
    [-66.0, 30.5, 21.0, 28.0, -18.5, 3.1],   # breast
    [-36.0, 31.5, 25.0, 31.5, -16.0, 3.2],
    [0.0, 32.0, 28.5, 32.5, -14.0, 3.2],     # shoulder (pivots)
    [32.0, 30.5, 27.0, 32.0, -14.0, 3.2],
    [60.0, 26.5, 23.0, 25.0, -15.5, 2.8],
    [90.0, 19.5, 17.5, 18.0, -14.0, 2.5],
    [120.0, 13.0, 11.5, 11.5, -12.5, 2.3],
    [150.0, 8.0, 7.0, 7.5, -12.0, 2.2],
    [180.0, 5.0, 4.5, 4.5, -12.0, 2.0],     # tail cone end (boom exits)
])
from scipy.interpolate import PchipInterpolator  # noqa: E402
_IP = [PchipInterpolator(KEY[:, 0], KEY[:, j]) for j in range(1, 6)]


def sec_params(x):
    return [float(f(x)) for f in _IP]


NSEC = 120


def section_pts(x, off=0.0):
    """closed section polygon (y,z) at station x, offset inward by `off`; NSEC points on rays."""
    a, bt, bb, z0, n = sec_params(x)
    t = np.linspace(0, 2 * np.pi, 720, endpoint=False)
    c, s = np.cos(t), np.sin(t)
    y = a * np.sign(c) * np.abs(c) ** (2 / n)
    b = np.where(s >= 0, bt, bb)
    z = z0 + b * np.sign(s) * np.abs(s) ** (2 / n)
    P = Polygon(np.c_[y, z])
    if off > 0:
        P = P.buffer(-off, join_style=1)
        if P.is_empty or P.area < 1.0:
            return None
        if P.geom_type != "Polygon":
            P = max(P.geoms, key=lambda g: g.area)
    out = []
    R = 400
    for ang in np.linspace(0, 2 * np.pi, NSEC, endpoint=False):
        ray = LineString([(0, z0), (R * math.cos(ang), z0 + R * math.sin(ang))])
        ip = ray.intersection(P.exterior)
        pts = [ip] if ip.geom_type == "Point" else list(getattr(ip, "geoms", []))
        pts = [p for p in pts if p.geom_type == "Point"]
        d = max(pts, key=lambda p: (p.x) ** 2 + (p.y - z0) ** 2)
        out.append((d.x, d.y))
    return np.array(out)


def loft(x0, x1, off=0.0, step=2.0, scale=1.0):
    xs = np.unique(np.r_[np.arange(x0, x1, step), x1])
    rings, xk = [], []
    for x in xs:
        p = section_pts(x, off)
        if p is None:
            continue
        rings.append(np.c_[np.full(len(p), x), p])
        xk.append(x)
    return ring_mesh(rings)


def ring_mesh(rings):
    n = len(rings[0]); K = len(rings)
    V = np.vstack(rings + [rings[0].mean(0), rings[-1].mean(0)])
    F = []
    for k in range(K - 1):
        for i in range(n):
            a, b = k * n + i, k * n + (i + 1) % n
            c, d = a + n, b + n
            F += [(a, c, b), (b, c, d)]
    c0, c1 = K * n, K * n + 1
    for i in range(n):
        F.append((c0, i, (i + 1) % n))
        F.append((c1, (K - 1) * n + (i + 1) % n, (K - 1) * n + i))
    m = trimesh.Trimesh(V, np.array(F), process=False)
    if m.volume < 0:
        m.invert()
    return to_man(m)


def to_man(m):
    return Manifold(Mesh(vert_properties=np.asarray(m.vertices, np.float32),
                         tri_verts=np.asarray(m.faces, np.uint32)))


def to_tri(M):
    mm = M.to_mesh()
    return trimesh.Trimesh(np.asarray(mm.vert_properties)[:, :3], np.asarray(mm.tri_verts), process=False)


def cube(x0, x1, y0, y1, z0, z1):
    return Manifold.cube([x1 - x0, y1 - y0, z1 - z0]).translate([x0, y0, z0])


def cyl_x(x0, x1, y, z, r, seg=48):
    return Manifold.cylinder(x1 - x0, r, r, seg).rotate([0, 90, 0]).translate([x0, y, z])


def cyl_z(z0, z1, x, y, r, seg=32):
    return Manifold.cylinder(z1 - z0, r, r, seg).translate([x, y, z0])


def cyl_y(y0, y1, x, z, r, seg=32):
    return Manifold.cylinder(y1 - y0, r, r, seg).rotate([-90, 0, 0]).translate([x, y0, z])


def _cs(poly):
    from manifold3d import CrossSection
    from shapely.geometry.polygon import orient
    polys = list(poly.geoms) if poly.geom_type == "MultiPolygon" else [poly]
    loops = []
    for p in polys:
        p = orient(p, 1.0)
        loops.append(np.ascontiguousarray(np.asarray(p.exterior.coords)[:-1]))
        loops += [np.ascontiguousarray(np.asarray(h.coords)[:-1]) for h in p.interiors]
    return CrossSection(loops)


def extrude_xz(poly, y0, y1):
    """shapely polygon in (x,z) -> prism y0..y1."""
    from manifold3d import CrossSection
    cs = _cs(poly)
    # CrossSection is in (X,Y); extrude along Z, then map (X,Y,Z)->(x, y=Z, z=Y)
    M = Manifold.extrude(cs, y1 - y0)
    T = np.array([[1, 0, 0, 0], [0, 0, -1, y1], [0, 1, 0, 0]], float)  # x'=X, y'=y1-Z, z'=Y (proper rotation)
    return M.transform(T)


def extrude_xy(poly, z0, z1):
    from manifold3d import CrossSection
    cs = _cs(poly)
    return Manifold.extrude(cs, z1 - z0).translate([0, 0, z0])


# ------------------------------------------------------------------ pin frame (incidence)
ci, si = math.cos(math.radians(INC_DEG)), math.sin(math.radians(INC_DEG))
U = np.array([ci, 0, -si])        # pin axis = chord direction, LE->TE (aft and down)
WV = np.array([si, 0, ci])        # wing "up"


def uw_to_xz(u, w):
    return (u * ci + w * si, -u * si + w * ci)


def clevis_profile():
    """x-z profile of one clevis block (2.5D, extruded along y), incidence built in."""
    parts = []
    for s in (-1, 1):
        u0, u1 = (GAP / 2, GAP / 2 + CHEEK_T) if s > 0 else (-GAP / 2 - CHEEK_T, -GAP / 2)
        # cheek in pin frame: from w = -20 (below base) up to the pin, round top R 4.6
        cheek = sbox(u0, -20.0, u1, 0.0).union(sbox(u0, 0.0, u1, 4.6))
        pts = [uw_to_xz(u, w) for u, w in np.asarray(cheek.exterior.coords)]
        parts.append(Polygon(pts))
    base = sbox(-16.0, SHELF_Z, 16.0, SHELF_Z + 2.0)
    # 45-deg gussets from base to cheek outer faces
    prof = shapely.union_all(parts + [base])
    prof = prof.intersection(sbox(-40, SHELF_Z, 40, 20))
    # gussets: triangle at the outer side of each cheek
    g = []
    for s in (-1, 1):
        xo = uw_to_xz(s * (GAP / 2 + CHEEK_T), SHELF_Z + 2.0)[0]
        g.append(Polygon([(xo, SHELF_Z + 2.0), (xo + s * 5.0, SHELF_Z + 2.0), (xo, SHELF_Z + 7.0)]))
    prof = shapely.union_all([prof] + g)
    return prof


def teardrop_along(u_axis, center, r, length, apex_dir):
    """cylinder along unit vector u_axis through center, with a 45-deg teardrop point toward apex_dir."""
    from manifold3d import CrossSection
    th = np.linspace(0, 2 * np.pi, 48, endpoint=False)
    circ = Polygon(np.c_[r * np.cos(th), r * np.sin(th)])
    tri = Polygon([(-r / math.sqrt(2), r / math.sqrt(2)), (r / math.sqrt(2), r / math.sqrt(2)), (0, r * math.sqrt(2))])
    td = circ.union(tri)
    cs = _cs(td)
    M = Manifold.extrude(cs, length).translate([0, 0, -length / 2])   # along Z, apex +Y
    ez = np.asarray(u_axis, float); ez /= np.linalg.norm(ez)
    ey = np.asarray(apex_dir, float); ey = ey - ey.dot(ez) * ez; ey /= np.linalg.norm(ey)
    ex = np.cross(ey, ez)
    T = np.c_[ex, ey, ez, center]
    return M.transform(T)


def make_clevis(side=+1):
    prof = clevis_profile()
    yc = side * YP
    M = extrude_xz(prof, yc - CHEEK_W / 2, yc + CHEEK_W / 2)
    # pin hole along U through (0, yc, 0); printed with y vertical -> teardrop apex toward +y(print up)
    M = M - teardrop_along(U, np.array([0, yc, 0.0]), PIN_HOLE / 2, 40.0, [0, side, 0])
    # 2 x M2 mounting holes (vertical) through the base at x = +-13.5
    for xs in (-13.0, 13.0):
        M = M - teardrop_along([0, 0, 1], np.array([xs, yc, SHELF_Z]), 1.1, 20.0, [0, side, 0])
    return M


# ------------------------------------------------------------------ chassis
def inner_halfwidth(x, z, off):
    P = Polygon(section_pts(x, off))
    ln = LineString([(-200, z), (200, z)]).intersection(P)
    if ln.is_empty:
        return 0.0
    return min(abs(ln.bounds[0]), abs(ln.bounds[2]))


def band(x0, x1, off_out, off_in, step=1.0):
    """skin-hugging band between two inward offsets (a ring), x0..x1."""
    return loft(x0, x1, off_out, step=step) - loft(x0 - 1, x1 + 1, off_in, step=step)


def deck(xa, xb, ztop, thick, windows=True, extra_holes=()):
    """plate normal z, full inner width; aft end cut as a 45-deg V (apex forward) so the tail-down
    print grows it from the skin inward; diamond lightening windows."""
    hw = inner_halfwidth(xb, ztop - thick, T_CHASSIS) + 0.5
    P = sbox(xa, -60, xb, 60)
    P = P.difference(Polygon([(xb - hw, 0), (xb, hw), (xb + 60, hw), (xb + 60, -hw), (xb, -hw)]))
    if windows:
        xs = np.linspace(xa + 2.5, xb - hw - 1, 25)
        yw = [inner_halfwidth(x, ztop, T_CHASSIS) - 2.5 for x in xs]
        reg = Polygon([(x, y) for x, y in zip(xs, yw)] + [(x, -y) for x, y in zip(xs[::-1], yw[::-1])])
        for d in diamond_grid(reg, h=7.0, rib=1.8, x0=xa, z0=0.0):
            P = P.difference(d)
    for h in extra_holes:
        P = P.difference(h)
    return extrude_xy(P, ztop - thick, ztop)


def make_chassis():
    outer = loft(X_CH0, X_CH1, 0.0)
    inner = loft(X_CH0 - 2, X_CH1 + 2, T_CHASSIS)
    skin = outer - inner
    skin = skin - lattice_windows()
    inside = loft(X_CH0 - 12, X_CH1 + 12, T_CHASSIS - 0.3)     # clip region for internal plates (fuses into skin)
    feats = []
    # couplers: inside the skin, protruding beyond each end; fairings slip over them (0.10 radial clearance)
    feats.append(band(X_CH0 - CPL, X_CH0 + CPL, T_FAIR + 0.10, T_FAIR + 0.10 + T_CPL))
    feats.append(band(X_CH1 - CPL, SOCK_X1, T_FAIR + 0.10, T_FAIR + 0.10 + T_CPL))
    # clevis shelves + drive side webs (one load loop: pin -> clevis -> shelf -> web -> drive frame)
    for s in (1, -1):
        yi, yo = YP - 7.0, 40.0
        P = Polygon([(-17.0, yi), (17.0, yi), (17.0 + (yo - yi), yo), (-17.0, yo)])
        sh = extrude_xy(P, SHELF_Z - SHELF_T, SHELF_Z)
        y0 = DRIVE["yh"] + 0.2
        zf, zs = -46.0, SHELF_Z - SHELF_T
        wp = Polygon([(-17.0, zf), (17.0 + (zs - zf), zf), (17.0, zs), (-17.0, zs)])
        for xc in (-8.5, 8.5):
            wp = wp.difference(Polygon([(xc, -36.0), (xc + 6.0, -30.0), (xc, -24.0), (xc - 6.0, -30.0)]))
        wp = wp.difference(Polygon([(0.0, -42.5), (5.5, -37.0), (0.0, -31.5), (-5.5, -37.0)]))
        wp = wp.difference(Polygon([(0.0, -28.5), (5.5, -23.0), (0.0, -17.5 - SHELF_T - 1.5), (-5.5, -23.0)]))
        wp = wp.difference(Polygon([(25.0, -43.0), (31.0, -37.0), (25.0, -31.0), (19.0, -37.0)]))
        web = extrude_xz(wp, y0, y0 + 1.6)
        if s < 0:
            sh, web = sh.mirror([0, 1, 0]), web.mirror([0, 1, 0])
        feats += [sh ^ inside, web ^ inside]
    # battery deck (windowed) + side rails
    feats.append(deck(BATT["x"][0] - 3, BATT["x"][1] + 1, BATT_DECK_Z, 0.8) ^ inside)
    for s in (1, -1):
        y0 = BATT["yh"] + 0.2
        r = cube(BATT["x"][0], BATT["x"][1], y0, y0 + 1.2, BATT_DECK_Z - 0.5, BATT_DECK_Z + 3.0)
        r = r if s > 0 else r.mirror([0, 1, 0])
        feats.append(r ^ inside)
    # FC deck (centre opening for wiring) + 20x20 M2 pads
    xfc = 0.5 * (FC["x"][0] + FC["x"][1])
    fcd = deck(FC["x"][0] - 2, FC["x"][1] + 4, FC_DECK_Z, 1.0, windows=False,
               extra_holes=[Polygon([(xfc, -8.5), (xfc + 8.5, 0), (xfc, 8.5), (xfc - 8.5, 0)])])
    for s_ in (1, -1):   # side diamonds outboard of the 20x20 pattern
        for xc in (xfc - 9.0, xfc + 9.0):
            fcd = fcd - extrude_xy(Polygon([(xc, s_ * 14.5), (xc + 6.5, s_ * 21.0), (xc, s_ * 27.5), (xc - 6.5, s_ * 21.0)]), -60, 0)
    feats.append(fcd ^ inside)
    for dx in (-10, 10):
        for dy in (-10, 10):
            feats.append(cyl_z(FC_DECK_Z - 1.2, FC_DECK_Z + 1.0, xfc + dx, dy, 2.4))
    # hatch ledges: 4 mm skin-hugging band under the hatch edges
    led = band(HATCH_X[0] - 3, HATCH_X[1] + 3, T_CHASSIS - 0.2, T_CHASSIS + 3.0) ^ cube(-200, 200, -60, 60, HATCH_Z - 2.0, HATCH_Z - 1.0)
    led = led - cube(-200, 200, -9.0, 9.0, -60, 60)
    feats.append(led)
    # boom socket (sits on the bed at x = SOCK_X1) + dorsal and belly webs
    feats.append(cyl_x(SOCK_X0, SOCK_X1, 0, BOOM_Z, BOOM_BORE / 2 + 1.2, 48))
    for zz in ((BOOM_Z, 30.0), (-60.0, BOOM_Z)):
        wp = Polygon([(SOCK_X0 + 6, zz[0]), (SOCK_X1, zz[0]), (SOCK_X1, zz[1]), (SOCK_X0 + 6, zz[1])])
        zc = BOOM_Z + 12.0 if zz[1] > BOOM_Z + 1 else BOOM_Z - 14.0
        for xc in (SOCK_X0 + 16.0, SOCK_X0 + 28.0):
            wp = wp.difference(Polygon([(xc, zc - 5.5), (xc + 5.5, zc), (xc, zc + 5.5), (xc - 5.5, zc)]))
        feats.append(extrude_xz(wp, -0.5, 0.5) ^ inside)
    if os.environ.get("BODY_DEBUG"):
        print("skin", round(skin.volume() * 1.3e-3, 2))
        for k, f in enumerate(feats):
            print("feat", k, round(f.volume() * 1.3e-3, 2), np.round(f.bounding_box(), 1))
    body = Manifold.batch_boolean([skin] + feats, __import__("manifold3d").OpType.Add)
    # ---- cuts
    cuts = [cyl_x(SOCK_X0 + 1.5, SOCK_X1 + 5, 0, BOOM_Z, BOOM_BORE / 2, 48),      # bore, 1.5 end wall
            cyl_x(SOCK_X0 - 3, SOCK_X0 + 2, 0, BOOM_Z, 0.6, 16)]                  # glue vent
    cuts += fitting_slots()
    cuts.append(hatch_region())
    for s in (1, -1):
        for xs in (-13.0, 13.0):                     # clevis M2
            cuts.append(cyl_z(SHELF_Z - 5, SHELF_Z + 1, xs, s * YP, 1.0, 16))
        for xs in (-14.0, 14.0):                     # drive side-mount M2 (4 per side)
            for zs in (-38.0, -20.0):
                cuts.append(cyl_y(10, 60, xs, zs, 1.1, 16) if s > 0 else cyl_y(-60, -10, xs, zs, 1.1, 16))
        cuts.append(cube(-71.0, -59.0, s * 12.0 - 1.0, s * 12.0 + 1.0, -60, BATT_DECK_Z + 0.01))   # strap slots
    for xs in (xfc - 10, xfc + 10):
        for dy in (-10, 10):
            cuts.append(cyl_z(FC_DECK_Z - 5, FC_DECK_Z + 3, xs, dy, 1.0, 16))   # M2 self-tap 2.0 -> 1.0 r
    cuts.append(cyl_z(-80, -20, X_CH0 - CPL / 2, 0, 0.8, 12))   # head retaining screw (M2 self-tap)
    cuts.append(cyl_z(-80, -20, X_CH1 + CPL / 2, 0, 0.8, 12))   # tail cone retaining screw
    body = body - Manifold.batch_boolean(cuts, __import__("manifold3d").OpType.Add)
    # drop slivers from coincident faces
    parts = sorted(body.decompose(), key=lambda m: -m.volume())
    return parts[0] if len(parts) == 1 else Manifold.batch_boolean([p for p in parts if p.volume() > 5.0],
                                                                       __import__("manifold3d").OpType.Add)


BRIDGE_MAX = 8.0   # longest constant-x window edge (a bridge in the upright print)
DIA_H = 9.0        # diamond window half-diagonal
DIA_RIB = 1.4      # rib width between windows (perpendicular)


def diamond_grid(region, h=DIA_H, rib=DIA_RIB, x0=0.0, z0=0.0):
    """45-deg diamonds whose x-extent is fully inside `region`; clipped in the 2nd coordinate only,
    so no window edge is normal to x (horizontal in the upright print)."""
    s = 2 * h + rib * math.sqrt(2)
    minx, minz, maxx, maxz = region.bounds
    out = []
    for i in range(int((minx - x0) / s) - 2, int((maxx - x0) / s) + 3):
        for j in range(int((minz - z0) / s) - 2, int((maxz - z0) / s) + 3):
            for off in (0.0, 0.5):
                cx, cz = x0 + (i + off) * s, z0 + (j + off) * s
                d = Polygon([(cx - h, cz), (cx, cz - h), (cx + h, cz), (cx, cz + h)])
                c = d.intersection(region)
                if c.is_empty or c.geom_type != "Polygon" or c.area < 15.0:
                    continue
                cb = np.asarray(c.exterior.coords)
                # reject windows that the x-limits of the region clipped (constant-x edges)
                ok = True
                for p, q in zip(cb[:-1], cb[1:]):
                    if abs(p[0] - q[0]) < 1e-6 and abs(p[1] - q[1]) > BRIDGE_MAX:
                        ok = False
                if ok:
                    out.append(c)
    return out


def lattice_windows(xa=X_CH0 + CPL + 2.0, xb=X_CH1 - CPL - 2.0, keep_boxes=None, top_frac=0.66, top_cap=HATCH_Z - 2.5,
                    belly=True, side_frac=0.78, belly_frac=0.66, top=True):
    xs = np.linspace(xa, xb, 80)
    pr = [sec_params(x) for x in xs]
    lo = [(x, p[3] - side_frac * p[2]) for x, p in zip(xs, pr)]
    hi = [(x, min(p[3] + top_frac * p[1], top_cap)) for x, p in zip(xs, pr)]  # noqa
    side = Polygon(lo + hi[::-1]).buffer(0)
    if keep_boxes is None:
        keep_boxes = [sbox(-13.0, -22.0, 13.0, 60)]        # fitting slot + clevis shelf attachment
    if keep_boxes:
        side = side.difference(shapely.union_all(keep_boxes))
    cuts = []
    for d in diamond_grid(side, x0=0.0, z0=-14.0):
        cuts.append(extrude_xz(d, 4.0, 60.0))
        cuts.append(extrude_xz(d, -60.0, -4.0))
    if belly:
        bel = Polygon([(x, belly_frac * p[0]) for x, p in zip(xs, pr)] +
                      [(x, -belly_frac * p[0]) for x, p in zip(xs[::-1], pr[::-1])])
        bel = bel.difference(shapely.union_all([sbox(-73.0, -60, -57.0, 60), sbox(SOCK_X0 + 4, -60, 300, 60)]))
        for d in diamond_grid(bel, x0=0.0, z0=0.0):
            cuts.append(extrude_xy(d, -70.0, -25.0))
    if top:
        for (ta, tb) in ((xa, HATCH_X[0] - 4.0), (HATCH_X[1] + 4.0, min(xb, SOCK_X0 + 4.0))):
            if tb - ta < 12:
                continue
            tx = np.linspace(ta, tb, 30)
            tr = Polygon([(x, 0.55 * sec_params(x)[0]) for x in tx] + [(x, -0.55 * sec_params(x)[0]) for x in tx[::-1]])
            for d in diamond_grid(tr, x0=0.0, z0=0.0):
                cuts.append(extrude_xy(d, -8.0, 40.0))
    return Manifold.batch_boolean(cuts, __import__("manifold3d").OpType.Add)


def fitting_slots():
    """side slots for the root fittings: pin frame |u| <= 6.6, |w| <= 12.5, from y = YP+1.5 outboard.
    The forward edge is a chevron (apex at w = 0) so the skin above the slot in the tail-down print
    closes at <= 45 deg instead of bridging 25 mm."""
    out = []
    pu = [(6.6, -12.5), (6.6, 12.5), (-6.6, 12.5), (-6.6 - 12.5 * 1.25, 0.0), (-6.6, -12.5)]
    P = Polygon([uw_to_xz(u, w) for u, w in pu])
    for s in (1, -1):
        sl = extrude_xz(P, YP + 1.5, YP + 40.0)
        out.append(sl if s > 0 else sl.mirror([0, 1, 0]))
    return out


def hatch_region():
    """dorsal opening above HATCH_Z; forward end is a 45-deg chevron in plan (apex at y = 0) so the
    skin in front of it grows in from the sides in the tail-down print."""
    P = Polygon([(HATCH_X[1], -60), (HATCH_X[1], 60), (HATCH_X[0] + 60, 60), (HATCH_X[0], 0), (HATCH_X[0] + 60, -60)])
    return extrude_xy(P, HATCH_Z, 60)


def make_hatch():
    outer = loft(HATCH_X[0], HATCH_X[1], 0.0, step=1.5)
    inner = loft(HATCH_X[0] - 2, HATCH_X[1] + 2, T_FAIR, step=1.5)
    h = (outer - inner) ^ (hatch_region() - cube(HATCH_X[1] - CLR, 300, -60, 60, -60, 60)
                          - extrude_xy(Polygon([(HATCH_X[0] - 1, 0), (HATCH_X[0] + 60, 61), (HATCH_X[0] - 1, 61)]).union(
                              Polygon([(HATCH_X[0] - 1, 0), (HATCH_X[0] + 60, -61), (HATCH_X[0] - 1, -61)])).buffer(CLR), -60, 60))
    # top lattice (cut along z) within |y| < 0.55 a, covered with the body film
    xs = np.linspace(HATCH_X[0] + 5, HATCH_X[1] - 5, 60)
    reg = Polygon([(x, 0.55 * sec_params(x)[0]) for x in xs] + [(x, -0.55 * sec_params(x)[0]) for x in xs[::-1]])
    cuts = [extrude_xy(d, 0.0, 40.0) for d in diamond_grid(reg, x0=0.0, z0=0.0)]
    h = h - Manifold.batch_boolean(cuts, __import__("manifold3d").OpType.Add)
    # lips that hang 0.9 below the cut, hugging the inside of the chassis skin, rest on the ledges
    lip = (band(HATCH_X[0] + 3, HATCH_X[1] - 3, T_CHASSIS + 0.15, T_CHASSIS + 1.15) ^
           cube(-200, 200, -60, 60, HATCH_Z - 0.9, HATCH_Z + 2.0)) + \
          (band(HATCH_X[0] + 3, HATCH_X[1] - 3, T_FAIR - 0.1, T_CHASSIS + 1.15) ^
           cube(-200, 200, -60, 60, HATCH_Z + 0.01, HATCH_Z + 2.0))
    h = h + lip
    for sl in fitting_slots():
        h = h - sl
    # the slot cut detaches the forward lip segments: keep only the part joined to the shell
    return max(h.decompose(), key=lambda m: m.volume())


def make_head():
    outer = loft(X_NOSE, X_HEAD1, 0.0, step=1.5)
    inner = loft(X_NOSE, X_HEAD1 + 2, T_FAIR, step=1.5)
    h = outer - inner
    # eyes: raised rings with a pupil (decorative, 0.7 proud)
    for s in (1, -1):
        xe, ze = -165.0, 1.0
        yw = inner_halfwidth(xe, ze, 0.0)
        ring = cyl_y(0, 1.4, xe, ze, 3.4, 40) - cyl_y(-1, 2.4, xe, ze, 2.4, 40)
        e = ring + cyl_y(0, 1.4, xe, ze, 1.3, 24)
        e = e.translate([0, yw - 0.7, 0]) if s > 0 else e.mirror([0, 1, 0]).translate([0, -(yw - 0.7), 0])
        h = h + e
    h = h - cyl_z(-80, -20, X_CH0 - CPL / 2, 0, 1.1, 12)     # retaining screw clearance
    return h


def make_tailcone():
    x0 = X_CH1
    outer = loft(x0, X_TAIL1, 0.0, step=1.5)
    inner = loft(x0 - 2, X_TAIL1 - 2.0, T_FAIR, step=1.5)
    t = outer - inner
    t = t - lattice_windows(xa=x0 + 12.0, xb=X_TAIL1 - 14.0, keep_boxes=[], top_frac=0.55, top_cap=60.0,
                            belly=False, side_frac=0.55, top=False)
    t = t - cyl_x(x0 - 5, X_TAIL1 + 5, 0, BOOM_Z, BOOM_OD / 2 + 0.15, 40)
    t = t - cyl_z(-80, -20, X_CH1 + CPL / 2, 0, 1.1, 12)
    return t


def make_shim():
    return cyl_z(0, SHIM_T, 0, 0, 4.0, 40) - cyl_z(-1, SHIM_T + 1, 0, 0, 1.65, 24)


# ------------------------------------------------------------------ main
def export(M, name):
    m = to_tri(M)
    p = os.path.join(HERE, name)
    m.export(p)
    return m


if __name__ == "__main__":
    out = {}
    parts = {
        "body_chassis.stl": (make_chassis, "petg_cf"),
        "body_head.stl": (make_head, "petg"),
        "body_tailcone.stl": (make_tailcone, "petg"),
        "body_hatch.stl": (make_hatch, "petg"),
        "clevis_R.stl": (lambda: make_clevis(+1), "petg_cf"),
        "clevis_L.stl": (lambda: make_clevis(-1), "petg_cf"),
        "shim.stl": (make_shim, "petg"),
    }
    for name, (fn, mat) in parts.items():
        M = fn()
        m = export(M, name)
        ext = m.bounds[1] - m.bounds[0]
        out[name] = dict(material=mat, volume_mm3=round(m.volume, 1), mass_g=round(m.volume * RHO[mat], 2),
                         watertight=bool(m.is_watertight), bodies=len(m.split(only_watertight=False)),
                         bbox=np.round(m.bounds, 2).tolist(), extent=np.round(ext, 1).tolist(),
                         centroid=np.round(m.center_mass, 2).tolist())
        print(name, out[name])
    json.dump(dict(parts=out, YP=YP, INC_DEG=INC_DEG, DRIVE=DRIVE, BATT=BATT, FC=FC,
                   BOOM=dict(od=BOOM_OD, bore=BOOM_BORE, z=BOOM_Z, x=(SOCK_X0, SOCK_X1))),
              open(os.path.join(HERE, "body_geom.json"), "w"), indent=1)
