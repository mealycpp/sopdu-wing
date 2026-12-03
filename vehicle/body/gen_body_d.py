"""
SOPDU rev D body (vehicle integrator). BODY frame (mm): x AFT from the wing-spar/pivot station, y RIGHT, z UP,
origin on the centreline at the pivot height (same frame as improve/08_body). Reuses the 08 lofting/lattice primitives
(read-only import) with a new outer shape sized around the rev D drive (pivots +-40.09, drive pitched nose-up I_W about y).

Pieces (each <= 240 mm, P1S 256 bed):
  body_chassis.stl      PETG-CF lattice shell x -165..65, open on top over the drive bay (z > Z_CUT in x -58..30):
                        neck battery tray, avionics deck, drive-mount bands (windowless), boom socket, couplers.
  body_canopy.stl       PETG top cover over the drive bay (x -58..30, z > Z_CUT), wing-fitting slots.
  body_head.stl         PETG head + beak (x -215..-165), slides on the front coupler (battery access).
  body_tailcone.stl     PETG tail cone x 65..190 over the boom.
  drive_mount_front_iNN.stl / drive_mount_aft_iNN.stl   PETG-CF frames that carry the drive (4 frame bolts) at the wing
                        incidence I_W ("incidence clevis"): print the pair for the chosen incidence, bond + 4 M2 into the bands.
Run: python3 gen_body_d.py [I_W]
"""
import json, math, os, sys
import numpy as np, trimesh, shapely
from shapely.geometry import Polygon, LineString, Point, box as sbox
from manifold3d import Manifold, OpType
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, '/home/rscl/sopdu-wing/improve/08_body')
import gen_body as G   # read-only primitives
from scipy.interpolate import PchipInterpolator
sys.path.insert(0, '/home/rscl/sopdu-wing/vehicle/drive/scripts')
import design as DD
from design import layout

I_W = float(sys.argv[1]) if len(sys.argv) > 1 and __name__ == '__main__' else 9.0
YP = DD.P_HALF                      # 40.085 pivot half spacing (drive)
# x, half-width a, top bt, bottom bb, centre z0, exponent n
KEY = np.array([
    [-215.0, 0.6, 0.6, 0.6, -12.0, 2.0],
    [-207.0, 3.6, 3.0, 2.8, -12.0, 2.0],    # beak
    [-197.0, 9.0, 8.0, 8.0, -12.0, 2.1],
    [-186.0, 15.0, 13.0, 19.0, -16.0, 2.3],  # head (deep jaw/crop: battery nose)
    [-170.0, 20.0, 15.0, 29.0, -21.0, 2.5],
    [-150.0, 23.5, 19.0, 31.0, -24.0, 2.6],  # neck (battery + avionics shelf)
    [-125.0, 30.0, 24.0, 34.0, -27.0, 2.7],
    [-100.0, 39.0, 33.0, 42.0, -32.0, 2.8],
    [-76.0, 48.0, 45.0, 52.0, -38.0, 2.9],   # breast
    [-54.0, 55.0, 60.0, 61.0, -43.0, 3.0],
    [-30.0, 58.5, 66.0, 65.0, -45.5, 3.1],   # shoulder / drive bay
    [0.0, 58.5, 66.0, 65.0, -45.5, 3.1],
    [16.0, 56.0, 62.0, 58.0, -41.0, 3.0],
    [36.0, 47.0, 46.0, 45.0, -33.0, 2.8],
    [60.0, 34.0, 33.0, 31.0, -25.0, 2.6],
    [90.0, 22.0, 21.0, 19.0, -18.0, 2.4],
    [130.0, 12.0, 11.0, 10.0, -13.0, 2.2],
    [175.0, 5.6, 5.0, 5.0, -12.0, 2.0],
    [190.0, 4.6, 4.4, 4.4, -12.0, 2.0],
])
G.KEY = KEY
G._IP = [PchipInterpolator(KEY[:, 0], KEY[:, j]) for j in range(1, 6)]
sec = G.sec_params; loft = G.loft; to_tri = G.to_tri; cube = G.cube
X_NOSE, X_HEAD1, X_CH0, X_CH1, X_TAIL1 = -215.0, -165.0, -165.0, 65.0, 190.0
BAY_X = (-58.0, 30.0); Z_CUT = -25.0           # drive-bay opening (canopy) above Z_CUT
CPL = 5.0; T_CH = 0.42; T_FAIR = 0.42; CLR = 0.15
BOOM_Z = -12.0; BOOM_OD = 6.0; BOOM_BORE = 6.15; SOCK_X0, SOCK_X1 = 26.0, 60.0
BATT = dict(x=(-166.0, -88.0), deck_z=-46.0, yh=13.0, nose_x=-186.0)   # 3S 450 pack on the neck deck, may overhang into the head to x -186; CG trim by position
SHELF = dict(x=(-152.0, -104.0), z=-22.0)                  # avionics shelf above the pack: FC + RX + ESC
AV = dict(x=(-86.0, -58.0), deck_z=-56.0)                   # 2 tail servos + wiring
MOUNT_BAND = dict(front=(-46.0, -22.0), aft=(-1.0, 22.0))   # windowless skin bands that take the drive-mount frames
RHO = dict(petg_cf=1.30e-3, petg=1.27e-3)

def Rdb(i_w=I_W):
    c, s = math.cos(math.radians(i_w)), math.sin(math.radians(i_w))
    return np.array([[0, c, s, 0], [1, 0, 0, 0], [0, -s, c, 0]], float)   # drive (X,Y,Z) -> body (x,y,z)
def drive_to_body(M, i_w=I_W):
    """manifold in drive frame -> body frame (R has det -1: mirror fix by scaling X first)"""
    R = Rdb(i_w).copy()
    return M.mirror([1, 0, 0]).transform(R @ np.diag([-1, 1, 1, 1.0]))
def dcyl_y(X, Z, r, y0, y1, seg=32):  # cylinder along drive Y
    return Manifold.cylinder(y1 - y0, r, r, seg).rotate([-90, 0, 0]).translate([X, y0, Z])
def dprism(poly, y0, y1):  # shapely (X,Z) -> prism along drive Y
    return G.extrude_xz(poly, y0, y1)

def windows(region, cut_y=True, z0=0.0):
    out = []
    for d in G.diamond_grid(region, h=10.0, rib=1.4, x0=0.0, z0=z0):
        out += [G.extrude_xz(d, 4.0, 80.0), G.extrude_xz(d, -80.0, -4.0)]
    return out

def side_region(xa, xb, keep):
    xs = np.linspace(xa, xb, 90); pr = [sec(x) for x in xs]
    lo = [(x, p[3] - 0.90 * p[2]) for x, p in zip(xs, pr)]; hi = [(x, p[3] + 0.85 * p[1]) for x, p in zip(xs, pr)]
    reg = Polygon(lo + hi[::-1]).buffer(0)
    return reg.difference(shapely.union_all(keep)) if keep else reg

def belly_windows(xa, xb, keep):
    xs = np.linspace(xa, xb, 90)
    reg = Polygon([(x, 0.80 * sec(x)[0]) for x in xs] + [(x, -0.80 * sec(x)[0]) for x in xs[::-1]])
    reg = reg.difference(shapely.union_all(keep)) if keep else reg
    return [G.extrude_xy(d, -140.0, -30.0) for d in G.diamond_grid(reg, h=10.0, rib=1.4, x0=0.0, z0=0.0)]

def band(x0, x1, o_out, o_in, step=1.0):
    return loft(x0, x1, o_out, step=step) - loft(x0 - 1, x1 + 1, o_in, step=step)

def make_chassis():
    outer = loft(X_CH0, X_CH1, 0.0, step=2.0); inner = loft(X_CH0 - 2, X_CH1 + 2, T_CH, step=2.0)
    skin = outer - inner
    keep = [sbox(-500, 500, -499, 501), sbox(-500, 500, -499, 501),   # rev D: no windowless mount bands; the U-cradles bond to the lattice ribs
            sbox(AV['x'][1] - 2, -200, AV['x'][1] + 2, 200), sbox(SOCK_X0 + 2, BOOM_Z - 6, SOCK_X1 + 2, BOOM_Z + 6),
            sbox(X_CH0 - 10, -200, X_CH0 + CPL + 3, 200), sbox(X_CH1 - CPL - 3, -200, X_CH1 + 10, 200)]
    cuts = windows(side_region(X_CH0 + CPL + 3, X_CH1 - CPL - 3, keep))
    cuts += belly_windows(X_CH0 + CPL + 3, X_CH1 - CPL - 3, keep[:2] + keep[4:] + [sbox(-141, -200, -131, 200)])
    for (ta, tb) in ((X_CH0 + CPL + 3, BAY_X[0] - 4), (BAY_X[1] + 4, SOCK_X0 - 2), (SOCK_X1 + 2, X_CH1 - CPL - 3)):
        if tb - ta < 14: continue
        tx = np.linspace(ta, tb, 30)
        tr = Polygon([(x, 0.7 * sec(x)[0]) for x in tx] + [(x, -0.7 * sec(x)[0]) for x in tx[::-1]])
        cuts += [G.extrude_xy(d, -20.0, 80.0) for d in G.diamond_grid(tr, h=10.0, rib=1.4, x0=0.0, z0=0.0)]
    skin = skin - Manifold.batch_boolean(cuts, OpType.Add)
    inside = loft(X_CH0 - 12, X_CH1 + 12, T_CH - 0.25, step=2.0)
    feats = []
    feats.append(band(X_CH0 - CPL, X_CH0 + CPL, T_FAIR + 0.10, T_FAIR + 0.10 + 0.5))          # front coupler (head slips over)
    feats.append(band(X_CH1 - CPL, X_CH1 + CPL, T_FAIR + 0.10, T_FAIR + 0.10 + 0.5))          # aft coupler (tail cone)
    feats.append(band(X_CH0 + 0.4, X_CH0 + CPL - 0.3, T_CH - 0.05, T_FAIR + 0.7))                         # join couplers to the skin
    feats.append(band(X_CH1 - CPL + 0.3, X_CH1 - 0.4, T_CH - 0.05, T_FAIR + 0.7))
    # canopy ledges along the bay cut (skin-hugging 3 mm band just below Z_CUT) + bay end lips
    led = band(BAY_X[0] - 2, BAY_X[1] + 2, T_CH - 0.2, T_CH + 2.0) ^ cube(-300, 300, -90, 90, Z_CUT - 3.0, Z_CUT - 1.0)
    feats.append(led)
    # battery deck (neck) + side rails, avionics deck
    def deck(xa, xb, zt, th, win=True):
        hw = 70.0; P = sbox(xa, -hw, xb, hw)
        if win:
            xs = np.linspace(xa + 4, xb - 4, 30); yw = [max(G.inner_halfwidth(x, zt, T_CH) - 4.0, 2.0) for x in xs]
            reg = Polygon([(x, y) for x, y in zip(xs, yw)] + [(x, -y) for x, y in zip(xs[::-1], yw[::-1])])
            for d in G.diamond_grid(reg, h=7.0, rib=1.6, x0=xa, z0=0.0): P = P.difference(d)
        return G.extrude_xy(P, zt - th, zt) ^ inside
    feats.append(deck(BATT['x'][0] + 6, BATT['x'][1], BATT['deck_z'], 0.8))
    for s in (1, -1):
        r = cube(BATT['x'][0] + 10, BATT['x'][1], BATT['yh'] + 0.3, BATT['yh'] + 1.5, BATT['deck_z'] - 0.5, BATT['deck_z'] + 3.5)
        feats.append((r if s > 0 else r.mirror([0, 1, 0])) ^ inside)
    feats.append(deck(AV['x'][0], AV['x'][1], AV['deck_z'], 1.0))
    feats.append(deck(SHELF['x'][0], SHELF['x'][1], SHELF['z'], 0.8))
    # FC / RX / ESC / servos on the windowed av deck with 3M Dual Lock + zip ties (no printed pads)
    # boom socket + dorsal / belly webs to the skin
    feats.append(G.cyl_x(SOCK_X0, SOCK_X1, 0, BOOM_Z, BOOM_BORE / 2 + 1.2, 48))
    for zz in ((BOOM_Z, 40.0), (-110.0, BOOM_Z)):
        wp = Polygon([(SOCK_X0 + 4, zz[0]), (SOCK_X1, zz[0]), (SOCK_X1, zz[1]), (SOCK_X0 + 4, zz[1])])
        zc = BOOM_Z + (14.0 if zz[1] > BOOM_Z + 1 else -16.0)
        for xc in np.arange(SOCK_X0 + 13.0, SOCK_X1 - 4.0, 11.5):
            for dz in (0.0, -14.0 if zz[1] <= BOOM_Z else 12.0):
                wp = wp.difference(Polygon([(xc, zc + dz - 5.0), (xc + 5.0, zc + dz), (xc, zc + dz + 5.0), (xc - 5.0, zc + dz)]))
        feats.append(G.extrude_xz(wp, -0.6, 0.6) ^ inside)
    if os.environ.get('BODY_DEBUG'):
        print('skin', round(skin.volume() * 1.3e-3, 2)); [print('feat', k, round(f.volume() * 1.3e-3, 2)) for k, f in enumerate(feats)]
    body = Manifold.batch_boolean([skin] + feats, OpType.Add)
    cuts = [G.cyl_x(SOCK_X0 + 1.5, SOCK_X1 + 8, 0, BOOM_Z, BOOM_BORE / 2, 48),
            cube(BAY_X[0], BAY_X[1], -100, 100, Z_CUT, 120)]                       # drive bay opening (canopy)
    for s in (1, -1):
        cuts.append(cube(-139.0, -131.0, s * 9.0 - 1.0, s * 9.0 + 1.0, -90, BATT['deck_z'] + 0.01))    # battery strap slots
    for xs_ in (X_CH0 + CPL / 2, X_CH1 - CPL / 2):
        cuts.append(G.cyl_z(-120, -10, xs_, 0, 0.8, 12))                             # head / tail-cone retaining screws (M2 self-tap)
    body = body - Manifold.batch_boolean(cuts, OpType.Add)
    parts = sorted(body.decompose(), key=lambda m: -m.volume())
    if os.environ.get('BODY_DEBUG'): print('bodies', [(round(p.volume(), 1), np.round(p.bounding_box(), 0).tolist()) for p in parts[:6]])
    return parts[0]

def pin_slots():
    """wing root-fitting slots in the pin frame (u along the pivot axis, w normal to the wing at 0 flap): |u|<=6.6,
    |w|<=16 (flap +-30 deg at r 9..20 + fitting half-thickness 6); from |y| = 44 outboard."""
    ci, si = math.cos(math.radians(I_W)), math.sin(math.radians(I_W))
    P = Polygon([(u * ci + w * si, -u * si + w * ci) for u, w in [(6.8, -16.5), (6.8, 16.5), (-6.8, 16.5), (-6.8, -16.5)]])
    out = []
    for s in (1, -1):
        sl = G.extrude_xz(P, 44.0, 90.0)
        out.append(sl if s > 0 else sl.mirror([0, 1, 0]))
    return out

def make_canopy():
    outer = loft(BAY_X[0], BAY_X[1], 0.0, step=1.5); inner = loft(BAY_X[0] - 2, BAY_X[1] + 2, T_FAIR, step=1.5)
    c = (outer - inner) ^ cube(BAY_X[0] + CLR, BAY_X[1] - CLR, -100, 100, Z_CUT + 0.0, 120)
    reg = side_region(BAY_X[0] + 5, BAY_X[1] - 5, [sbox(-20, -200, 20, 200)])
    reg = reg.intersection(sbox(-300, Z_CUT + 4, 300, 300))
    cuts = windows(reg)
    xs = np.linspace(BAY_X[0] + 5, BAY_X[1] - 5, 40)
    top = Polygon([(x, 0.78 * sec(x)[0]) for x in xs] + [(x, -0.78 * sec(x)[0]) for x in xs[::-1]])
    cuts += [G.extrude_xy(d, 0.0, 120.0) for d in G.diamond_grid(top, h=10.0, rib=1.4, x0=0.0, z0=0.0)]
    c = c - Manifold.batch_boolean(cuts + pin_slots(), OpType.Add)
    lip = band(BAY_X[0] + 3, BAY_X[1] - 3, T_CH + 0.15, T_CH + 1.15) ^ cube(-300, 300, -100, 100, Z_CUT - 0.9, Z_CUT + 2.0)
    c = c + lip
    return max(c.decompose(), key=lambda m: m.volume())

def make_head():
    outer = loft(X_NOSE, X_HEAD1 + CPL, 0.0, step=1.2); inner = loft(X_NOSE, X_HEAD1 + CPL + 2, T_FAIR, step=1.2)
    h = outer - inner
    for s in (1, -1):    # eyes
        xe, ze = -184.0, -4.0
        yw = G.inner_halfwidth(xe, ze, 0.0)
        e = (G.cyl_y(0, 1.4, xe, ze, 3.6, 40) - G.cyl_y(-1, 2.4, xe, ze, 2.5, 40)) + G.cyl_y(0, 1.4, xe, ze, 1.4, 24)
        h = h + (e.translate([0, yw - 0.7, 0]) if s > 0 else e.mirror([0, 1, 0]).translate([0, -(yw - 0.7), 0]))
    h = h - G.cyl_z(-120, -10, X_CH0 + CPL / 2, 0, 1.1, 12)
    return h

def make_tailcone():
    outer = loft(X_CH1 - CPL, X_TAIL1, 0.0, step=1.5); inner = loft(X_CH1 - CPL - 2, X_TAIL1 - 2.0, T_FAIR, step=1.5)
    t = outer - inner
    reg = side_region(X_CH1 + 10, 150.0, [])
    tx = np.linspace(X_CH1 + 10, 140.0, 30)
    tr = Polygon([(x, 0.7 * sec(x)[0]) for x in tx] + [(x, -0.7 * sec(x)[0]) for x in tx[::-1]])
    tb = [G.extrude_xy(d, -120.0, 120.0) for d in G.diamond_grid(tr, h=8.0, rib=1.4, x0=0.0, z0=0.0)]
    t = t - Manifold.batch_boolean(windows(reg) + tb, OpType.Add)
    t = max(t.decompose(), key=lambda q: q.volume())
    t = t - G.cyl_x(X_CH1 - 10, X_TAIL1 + 5, 0, BOOM_Z, BOOM_OD / 2 + 0.15, 40)
    t = t - G.cyl_z(-120, -10, X_CH1 - CPL / 2, 0, 1.1, 12)
    return t

# ------------------------------------------------------------------ drive-mount frames (incidence "clevis")
C2, C1, MO = layout(26, 93, -160)
SO = [np.array(p) for p in [(47, -22), (-47, -22), (40, -78), (0, -24)]]   # frame standoff bolts (drive X, Z)
def make_mount(which, i_w=I_W):
    """U-cradle frame in the drive Y slab just outside the front (aft) drive plate: skin-hugging U below Z_CUT (bonded
    + 2 M2 into the chassis mount band) and spokes to 3 frame-bolt bosses. Incidence is built in (drive pitched i_w)."""
    y0, y1 = ((DD.Y['plate_front'][0] - 2.0, DD.Y['plate_front'][0]) if which == 'front' else (DD.Y['plate_aft'][1], DD.Y['plate_aft'][1] + 2.0))
    slab = drive_to_body(dprism(sbox(-90, -160, 90, 60), y0, y1), i_w)
    ring = (loft(-120, 80, T_CH + 0.05, step=1.0) - loft(-121, 81, T_CH + 3.6, step=1.0)) ^ slab ^ cube(-300, 300, -100, 100, -200, Z_CUT - 1.0)
    hub = [Point(*p).buffer(3.6, 32) for p in SO[:3]]
    for p, q in (((47, -22), (60, -30)), ((-47, -22), (-60, -30)), ((40, -78), (50, -96))):
        hub.append(LineString([p, q]).buffer(2.4))
    web = drive_to_body(dprism(shapely.union_all(hub), y0, y1), i_w) ^ loft(-120, 80, T_CH + 0.05, step=1.0)
    m = ring + web
    holes = [Point(*p).buffer(1.15, 24) for p in SO[:3]]
    if which == 'front':
        holes.append(Point(*MO).buffer(21.5, 64))
    else:
        for c in (DD.A_C, DD.B_C):
            holes.append(Point(*c).buffer(13.0, 64))
    m = m - drive_to_body(dprism(shapely.union_all(holes), y0 - 1, y1 + 1), i_w)
    return max(m.decompose(), key=lambda q: q.volume())

def export(M, name):
    m = to_tri(M); m.export(os.path.join(HERE, 'stl', name)); return m

if __name__ == '__main__':
    os.makedirs(os.path.join(HERE, 'stl'), exist_ok=True)
    tag = f'i{int(round(I_W)):02d}'
    parts = {'body_chassis.stl': (make_chassis, 'petg_cf'), 'body_canopy.stl': (make_canopy, 'petg'), 'body_head.stl': (make_head, 'petg'),
             'body_tailcone.stl': (make_tailcone, 'petg'), f'drive_mount_front_{tag}.stl': (lambda: make_mount('front'), 'petg_cf'),
             f'drive_mount_aft_{tag}.stl': (lambda: make_mount('aft'), 'petg_cf')}
    only = sys.argv[2:]
    out = json.load(open(os.path.join(HERE, 'body_geom.json')))['parts'] if only and os.path.exists(os.path.join(HERE, 'body_geom.json')) else {}
    for name, (fn, mat) in parts.items():
        if only and not any(name.startswith(o) for o in only): continue
        m = export(fn(), name)
        out[name] = dict(material=mat, volume_mm3=round(m.volume, 1), mass_g=round(m.volume * RHO[mat], 2), watertight=bool(m.is_watertight),
                         bodies=len(m.split(only_watertight=False)), bbox=np.round(m.bounds, 2).tolist(), centroid=np.round(m.center_mass, 2).tolist(),
                         area_m2=round(m.area / 2e6, 4))
        print(name, out[name], flush=True)
    json.dump(dict(parts=out, I_W=I_W, YP=YP, KEY=KEY.tolist(), BAY_X=BAY_X, Z_CUT=Z_CUT, BATT=BATT, AV=AV, SHELF=SHELF, BOOM=dict(z=BOOM_Z, od=BOOM_OD, socket=(SOCK_X0, SOCK_X1)),
                   MOUNT_BAND=MOUNT_BAND), open(os.path.join(HERE, 'body_geom.json'), 'w'), indent=1)
