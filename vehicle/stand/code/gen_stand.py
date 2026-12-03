"""SOPDU thrust/lift stand -- printable parts (CadQuery).  python3 code/gen_stand.py
Writes stl/*.stl, stl/stand_assembly.stl, stand_parts.json.  Read-only use of the shared tree
(root_fitting.stl is only loaded for the clearance check).

Frame (all parts, mm): origin on the crank axis.  x = forward (into the wind, +thrust),
y = left->right span (right wing +y), z = up.  Crank axis = y axis.  Wing hinge pins along x at
(0, +-22, 85).  Pushrod eyes (root-fitting horn, wing X = -16) at (0, +-6, 85).

Load path (top -> bottom):  root fittings -> HINGE_FRAME (+ motor, crank) -> trunnions on CRADLE_SADDLE
-> thrust cell (TAL220B 5 kg, vertical, senses x) -> BRACKET_LT -> lift cell (TAL220 10 kg,
horizontal, senses z) -> MAST_CAP -> 2020 extrusion mast.
Incidence: the hinge frame rotates on the cradle about the crank axis (so the crank/pushrod geometry
is unchanged; incidence only shifts the crank phase), -4..+16 deg, locked by an M4 in an arc slot
and a split clamp around the motor journal ring.
"""
import json, math, os, sys
import cadquery as cq
import numpy as np
import trimesh

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', 'stl')
ROOT_STL = '/home/rscl/sopdu-wing/parts/root_fitting.stl'
os.makedirs(OUT, exist_ok=True)

# ---------------- key dimensions ----------------
ZP = 85.0            # hinge pin height above crank axis (= pushrod length centre-to-centre)
YP = 40.085          # rev D (vehicle): hinge pin lateral offset = drive pivot half spacing P_HALF (was 22.0)
ARM = 16.0           # root-fitting horn (wingspec DRIVE_ARM_X = -16)
KN_GAP = 10.4        # knuckle is 10.0 thick (root_fitting.stl Y -5..5) -> 0.2 side clearance
RAIL_T = 6.0         # hinge rail thickness (x)
PIN_D = 2.95         # 3 mm dowel, light press (ream to fit)
CRANK_R = {20: ARM * math.sin(math.radians(20)), 25: ARM * math.sin(math.radians(25)), 30: ARM * math.sin(math.radians(30))}   # rev D: +-20/25/30 (drive throws)
DISK_R, DISK_T = 20.0, 6.0
LOCK_R = 16.0        # crank lock-pin radius
GB_D = 36.0          # goBILDA 5203 gearbox diameter
RING_OD, RING_Y = 50.0, (-40.0, -16.0)
LUG_Y = (11.5, 17.5)
CHEEK_R_Y = (18.5, 24.5)
CHEEK_L_Y = (-40.0, -32.0)
DECK_Z = (-50.0, -42.0)
SLOT_R = 30.0        # incidence lock arc radius
INC_RANGE = (-4.0, 16.0)
# load cells (SparkFun product pages: TAL220 10 kg 80x12.7x12.7, TAL220B 5 kg 55x12.7x12.7)
BAR = 12.7
LC_T_LEN, LC_L_LEN = 55.0, 80.0
MZ = 15.0            # mount zone length at each end of a bar cell
GAP = 3.0            # spacer height: keeps the flexure clear of the mounting parts
T_TOP = DECK_Z[0] - GAP              # thrust cell top  (-53)
T_BOT = T_TOP - LC_T_LEN             # (-108)
L_TOP = T_BOT - GAP - 8.0 - GAP      # lift cell top face (-122)
L_BOT = L_TOP - BAR
L_X = (-35.0, 45.0)                  # lift cell span along x (free end at -x, under the payload)

def box(x0, x1, y0, y1, z0, z1):
    return cq.Workplane('XY').box(x1 - x0, y1 - y0, z1 - z0).translate(((x0 + x1) / 2, (y0 + y1) / 2, (z0 + z1) / 2))

def cyl_y(r, y0, y1, x=0.0, z=0.0):
    return cq.Workplane('XZ').circle(r).extrude(-(y1 - y0)).translate((x, y0, z))

def cyl_x(r, x0, x1, y=0.0, z=0.0):
    return cq.Workplane('YZ').circle(r).extrude(x1 - x0).translate((x0, y, z))

def cyl_z(r, z0, z1, x=0.0, y=0.0):
    return cq.Workplane('XY').circle(r).extrude(z1 - z0).translate((x, y, z0))

def slot_z(x, y, z0, z1, w, along, a0, a1):
    """vertical (z-through) slot of width w, running along 'x' or 'y' from a0 to a1"""
    if along == 'x':
        return box(a0 - w / 2, a1 + w / 2, y - w / 2, y + w / 2, z0, z1).edges('|Z').fillet(w / 2 - 0.01)
    return box(x - w / 2, x + w / 2, a0 - w / 2, a1 + w / 2, z0, z1).edges('|Z').fillet(w / 2 - 0.01)

def slot_x(y, z, x0, x1, w, a0, a1):
    """x-through slot running along z from a0 to a1"""
    return box(x0, x1, y - w / 2, y + w / 2, a0 - w / 2, a1 + w / 2).edges('|X').fillet(w / 2 - 0.01)

# ======================= HINGE FRAME (metric, carries wings + drive) =======================
def hinge_frame():
    rx0, rx1 = KN_GAP / 2, KN_GAP / 2 + RAIL_T
    top = None
    for s in (1, -1):
        r = box(*(sorted((s * rx0, s * rx1))), -(YP + 9), YP + 9, ZP - 10, ZP + 10)   # rev D: rails to +-(YP+9)
        top = r if top is None else top.union(r)
    # right drop: rails down to the right lug, the lug itself (plate normal to y)
    right = box(-rx1, rx1, LUG_Y[0], 31, 22, ZP - 10)
    lug = cyl_y(36, *LUG_Y).union(box(-rx1 - 6, rx1 + 6, *LUG_Y, 0, ZP - 10))
    # left: posts from the rails down to the journal ring
    left = box(-rx1, rx1, -31, -20, 18, ZP - 10)          # rev D: posts unchanged; the rails cantilever to +-(YP+9)
    ring = cyl_y(RING_OD / 2, *RING_Y)
    clamp = box(-6, 6, RING_Y[1] - 14, RING_Y[1], -RING_OD / 2 - 9, -RING_OD / 2 + 4)      # clamp boss below
    body = top.union(right).union(lug).union(left).union(ring).union(clamp)
    # central slot for knuckles / horns / pushrods (x in +-KN_GAP/2) through the whole top
    body = body.cut(box(-KN_GAP / 2, KN_GAP / 2, -40, 40, 18, ZP + 11))
    # lug notch for the horn sweep (x +-6, z > 44)
    body = body.cut(box(-6.5, 6.5, LUG_Y[0] - 1, LUG_Y[1] + 1, ZP - 21, ZP + 11))
    # gearbox bore + clamp split
    body = body.cut(cyl_y(GB_D / 2 + 0.25, RING_Y[0] - 1, RING_Y[1] + 1))
    body = body.cut(box(-1.0, 1.0, RING_Y[1] - 15, RING_Y[1] + 1, -RING_OD / 2 - 10, -GB_D / 2 + 1))
    body = body.cut(cyl_x(1.7, -8, 8, y=RING_Y[1] - 7, z=-RING_OD / 2 - 3.5))                # M3 clamp bolt
    # hinge pin bores (x) at y = +-YP
    for s in (1, -1):
        body = body.cut(cyl_x(PIN_D / 2, -rx1 - 1, rx1 + 1, y=s * YP, z=ZP))
    # lug: M5 trunnion tap (4.2) on the crank axis, crank lock pin 3.1 at (0,-LOCK_R), incidence lock M4 tap (3.3) at (0,-SLOT_R)
    body = body.cut(cyl_y(2.1, LUG_Y[0] - 0.1, LUG_Y[1] + 0.1))
    body = body.cut(cyl_y(1.55, LUG_Y[0] - 0.1, LUG_Y[1] + 0.1, z=-LOCK_R))
    body = body.cut(cyl_y(1.65, LUG_Y[0] - 0.1, LUG_Y[1] + 0.1, z=-SLOT_R))
    # clearance for the crank disk + ball links (cylinder r 24 between y -12..11.5)
    body = body.cut(cyl_y(DISK_R + 4, -14, LUG_Y[0]))
    # index hall-sensor tab (sensor face at y 4.5, 1.5 mm from the disk face), lock-pin hole through it
    tab = box(-11, 5, 4.5, LUG_Y[0] + 0.1, -27, -12)
    tab = tab.cut(cyl_y(1.55, 4, LUG_Y[0] + 1, z=-LOCK_R))
    body = body.union(tab)
    # light lug window
    body = body.cut(cyl_y(9, LUG_Y[0] - 1, LUG_Y[1] + 1, z=22))
    # rev D: pushrods run inclined from the crank-pin balls (y +-6) to the horn eyes (y +-(YP-ARM) = +-24.1):
    # cut their swept envelope (r 8 throw, ball 4.5 + 1.0 clearance) through the lug / drop / posts
    import trimesh as _tm
    for sgn in (1, -1):
        pts = []
        for th in np.linspace(0, 2 * math.pi, 24, endpoint=False):
            for rr in (5.47, 8.0):
                pts += [(rr * math.sin(th), sgn * 6.0, rr * math.cos(th)), (0.0, sgn * (YP - ARM), ZP)]
        P = np.array(pts)
        sph = _tm.creation.icosphere(1, 5.5)
        cloud = np.vstack([sph.vertices + p for p in P])
        hull = _tm.convex.convex_hull(cloud)
        cut = cq.Workplane('XY').add(cq.Solid.makeSolid(cq.Shell.makeShell([cq.Face.makeFromWires(cq.Wire.makePolygon([cq.Vector(*hull.vertices[i]) for i in f], close=True)) for f in hull.faces])))
        body = body.cut(cut)
    return body

# ======================= CRANK DISK =======================
def crank_disk():
    d = cyl_y(DISK_R, -DISK_T / 2, DISK_T / 2)
    # hub patterns: 4 x M4 on 16 mm BC and 4 x M4 on 16 mm square (goBILDA "16 mm pattern" -- use what fits)
    for k in range(4):
        a = math.radians(90 * k)
        d = d.cut(cyl_y(2.2, -5, 5, x=8 * math.cos(a), z=8 * math.sin(a)))
        a = math.radians(45 + 90 * k)
        d = d.cut(cyl_y(2.2, -5, 5, x=8 * math.sqrt(2) * math.cos(a), z=8 * math.sqrt(2) * math.sin(a)))
    d = d.cut(cyl_y(4.2, -5, 5))                        # shaft / hub boss clearance
    pins = {}
    for i, (amp, r) in enumerate(sorted(CRANK_R.items())):
        th = math.radians(120 * i)                      # crank angle from +z
        x, z = r * math.sin(th), r * math.cos(th)
        d = d.cut(cyl_y(1.25, -5, 5, x=x, z=z))         # M3 tap (2.5) for the ball-stud bolt
        pins[amp] = dict(r=round(r, 2), theta_deg=120 * i)
        for dth in (90, -90):                           # lock holes at mid-stroke positions
            t2 = th + math.radians(dth)
            d = d.cut(cyl_y(1.6, -5, 5, x=LOCK_R * math.sin(t2), z=LOCK_R * math.cos(t2)))
    # index magnet pocket (6x2 disc magnet), axial, on the +y face at the 20-deg pin angle
    tm = math.radians(pins[20]['theta_deg'])
    d = d.cut(cyl_y(3.1, DISK_T / 2 - 2.2, DISK_T / 2 + 1, x=17.0 * math.sin(tm), z=17.0 * math.cos(tm)))   # 6x2 magnet, axial
    return d, pins

# ======================= CRADLE / SADDLE (metric, sits on the thrust cell) =======================
def cradle_saddle():
    deck = box(-45, 45, -46, 30, *DECK_Z)
    # right cheek (normal to y): pivot hole on the crank axis + arc slot r 30
    rc = box(-40, 40, *CHEEK_R_Y, DECK_Z[1] - 0.01, 6).union(cyl_y(16, *CHEEK_R_Y))
    rc = rc.cut(cyl_y(2.7, CHEEK_R_Y[0] - 1, CHEEK_R_Y[1] + 1))                  # M5 clearance
    for i in np.arange(INC_RANGE[0], INC_RANGE[1] + 0.01, 0.5):
        a = math.radians(i)
        rc = rc.cut(cyl_y(2.2, CHEEK_R_Y[0] - 1, CHEEK_R_Y[1] + 1, x=SLOT_R * math.sin(a), z=-SLOT_R * math.cos(a)))
    rc = rc.cut(box(-40, 40, CHEEK_R_Y[0] - 1, CHEEK_R_Y[1] + 1, 7, 40))
    # left cheek: split ring around the journal ring
    lc = cyl_y(RING_OD / 2 + 7, *CHEEK_L_Y).union(box(-RING_OD / 2 - 7, RING_OD / 2 + 7, *CHEEK_L_Y, DECK_Z[1] - 0.01, 0))
    lc = lc.union(box(-5, 5, *CHEEK_L_Y, RING_OD / 2, RING_OD / 2 + 12))           # clamp ears on top
    lc = lc.cut(cyl_y(RING_OD / 2 + 0.25, CHEEK_L_Y[0] - 1, CHEEK_L_Y[1] + 1))
    lc = lc.cut(box(-1, 1, CHEEK_L_Y[0] - 1, CHEEK_L_Y[1] + 1, RING_OD / 2 - 2, RING_OD / 2 + 13))
    lc = lc.cut(cyl_x(1.7, -6, 6, y=(CHEEK_L_Y[0] + CHEEK_L_Y[1]) / 2, z=RING_OD / 2 + 7))
    s = deck.union(rc).union(lc)
    # wall down to the thrust cell's upper mount zone (bolted to the cell's +x face)
    wx0 = BAR / 2 + GAP
    wall = box(wx0, wx0 + 8, -12, 12, T_TOP - MZ - 2, DECK_Z[0] + 0.01)
    pad = box(BAR / 2, wx0 + 0.01, -BAR / 2, BAR / 2, T_TOP - MZ, T_TOP)
    s = s.union(wall).union(pad)
    s = s.cut(slot_x(0, 0, BAR / 2 - 1, wx0 + 9, 5.3, T_TOP - MZ + 3, T_TOP - 3))     # M5/M4 slot (hole spacing per your cell)
    # thrust overload fork (two prongs straddling the bracket's stop post at y 12..20)
    for x0, x1 in ((-30.0, -24.0), (-4.0, 2.0)):
        s = s.union(box(x0, x1, 12, 20, -80, DECK_Z[0] + 0.01))
        s = s.cut(cyl_x(1.25, x0 - 1, x1 + 1, y=16, z=-72))                         # M3 tap stop screws
    s = s.cut(box(-45.1, 45.1, -12, 12, DECK_Z[0] - 0.1, DECK_Z[1] + 0.1).intersect(cyl_z(5, DECK_Z[0] - 1, DECK_Z[1] + 1, x=-25)))  # cable hole
    return s

# ======================= BRACKET lift->thrust (metric for lift only) =======================
def bracket_lt():
    px0, px1 = L_X[0] - 5, 15.0
    plate = box(px0, px1, -12, 20, L_TOP + GAP, L_TOP + GAP + 8)
    pad = box(L_X[0], L_X[0] + MZ, -BAR / 2, BAR / 2, L_TOP, L_TOP + GAP + 0.01)
    wx1 = -BAR / 2 - GAP
    wall = box(wx1 - 8, wx1, -12, 12, L_TOP + GAP + 7.99, T_BOT + MZ + 2)
    tpad = box(wx1 - 0.01, -BAR / 2, -BAR / 2, BAR / 2, T_BOT, T_BOT + MZ)
    post = box(-17.35, -9.35, 12, 20, L_TOP + GAP + 7.99, -64)                          # thrust stop post
    tab = box(-15, -5, 12, 20, L_BOT + 1, L_TOP + GAP + 0.01)                           # lift down-stop tab
    b = plate.union(pad).union(wall).union(tpad).union(post).union(tab)
    b = b.cut(slot_z(0, 0, L_TOP - 1, L_TOP + GAP + 9, 5.3, 'x', L_X[0] + 3, L_X[0] + MZ - 3))
    b = b.cut(slot_x(0, 0, wx1 - 9, -BAR / 2 + 1, 5.3, T_BOT + 3, T_BOT + MZ - 3))
    return b

# ======================= MAST CAP (ground) =======================
def mast_cap():
    pz1 = L_BOT - GAP
    plate = box(-40, 60, -20, 22, pz1 - 8, pz1)
    pad = box(L_X[1] - MZ, L_X[1], -BAR / 2, BAR / 2, pz1 - 0.01, L_BOT)
    sock = box(-14.2, 14.2, -14.2, 14.2, pz1 - 8 - 30, pz1 - 7.99)
    c = plate.union(pad).union(sock)
    c = c.cut(box(-10.2, 10.2, -10.2, 10.2, pz1 - 8 - 31, pz1 - 8 - 2))     # 2020 pocket (20.4)
    c = c.cut(cyl_z(2.7, pz1 - 11, pz1 + 1))                                          # M5 into the extrusion end tap
    c = c.cut(cyl_z(4.6, pz1 - 5, pz1 + 1))                                           # counterbore (head below the cell)
    for (x, y) in ((14.2, 0), (0, 14.2), (0, -14.2), (-14.2, 0)):                     # side M5 into T-nuts
        if x != 0:
            c = c.cut(cyl_x(2.7, x - 5, x + 5, y=0, z=pz1 - 8 - 15))
        else:
            c = c.cut(cyl_y(2.7, y - 5, y + 5, x=0, z=pz1 - 8 - 15))
    c = c.cut(slot_z(0, 0, pz1 - 9, L_BOT + 1, 5.3, 'x', L_X[1] - MZ + 3, L_X[1] - 3))
    c = c.cut(cyl_z(1.25, pz1 - 9, pz1 + 1, x=-10, y=16))                             # M3 tap: lift down-stop screw
    return c

# ======================= wing dummy (inertia-matched) clamp + 2020 foot =======================
def dummy_clamp():
    """slides on a 6 mm carbon tube in the root-fitting socket in place of the spar; holds a 15 mm brass
    slug (36 g) at r 361 mm -> matches S1 and I_flap of one wing (predictions.json)."""
    c = cyl_x(11, -12, 12).union(box(-12, 12, -4, 4, 0, 14))
    c = c.cut(cyl_x(7.6, -13, 13))                       # 15 mm slug, 0.1 clearance (radial 7.6)
    c = c.cut(cyl_y(3.1, -6, 6, z=10.5))                 # 6 mm tube
    c = c.cut(box(-0.8, 0.8, -6, 6, 8, 15))              # pinch slit
    c = c.cut(cyl_x(1.7, -13, 13, z=6.8).intersect(box(-13, 13, -2, 2, 4, 9)))
    return c

def export(wp, name):
    p = os.path.join(OUT, name + '.stl')
    cq.exporters.export(wp, p, tolerance=0.02, angularTolerance=0.15)
    m = trimesh.load(p)
    return m

if __name__ == '__main__':
    parts = {}
    hf = hinge_frame(); parts['hinge_frame'] = export(hf, 'hinge_frame')
    cd, pins = crank_disk(); parts['crank_disk'] = export(cd, 'crank_disk')
    cs = cradle_saddle(); parts['cradle_saddle'] = export(cs, 'cradle_saddle')
    bl = bracket_lt(); parts['bracket_lift_thrust'] = export(bl, 'bracket_lift_thrust')
    mc = mast_cap(); parts['mast_cap'] = export(mc, 'mast_cap')
    dc = dummy_clamp(); parts['dummy_mass_clamp'] = export(dc, 'dummy_mass_clamp')
    info = {}
    for k, m in parts.items():
        info[k] = dict(watertight=bool(m.is_watertight), volume_cm3=round(m.volume / 1000, 2),
                       mass_g_PETG_CF_100pct=round(m.volume / 1000 * 1.30, 1), bounds=m.bounds.round(2).tolist())
    json.dump(dict(parts=info, crank_pins=pins, frame=__doc__.split('Frame')[1][:400],
                   key=dict(ZP=ZP, YP=YP, T_TOP=T_TOP, T_BOT=T_BOT, L_TOP=L_TOP, L_BOT=L_BOT, L_X=L_X)),
              open(os.path.join(HERE, '..', 'stand_parts.json'), 'w'), indent=1)
    for k, v in info.items():
        print(k, v)
    print('crank pins', pins)
