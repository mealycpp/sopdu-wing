"""Shared REV C/D geometry kernel for the SOPDU feather panels P1..P4.

Everything is in the GLOBAL wing frame (X span, Y chord aft, Z up, bed Z=0) and every
number comes from wingspec.py. Each gen_Pn.py builds its own planform / special
features and hands a PanelSpec to build_panel().

Rev C panel anatomy
  * ENCLOSED rod channels: every primary vein / finger rachis is a constant section
    rod+1.0 wide (0.45 walls) with a closed channel rod+0.10 wide, floor at Z 0.4 (pause 1,
    fabric) and top at the panel's pause-2 height (largest rod of the panel, depth rounded
    up to whole layers). Rods drop in at pause 2, then 2 roof layers close the channel.
    All veins of a panel share that top (pause2 + 0.4).
  * Channels run into the vein's root boss (rod root captured under the boss foot; on
    the 4 mm tube the channel passes under the bore) and stop 3 mm before the rim.
  * Skewed panel joints parallel to the vein centerlines (pivot at the spar at the PANELS
    X values) -> every primary vein lies whole on one panel and is rooted on that panel's
    boss (P1: two veins are rooted on the rigid root-rib snap band instead).
  * keyhole bosses (rev B.2) only at vein roots (+ P4 tip boss and 2 finger-0 support bosses);
    foot height = vein top so veins fuse over their full height.
  * rims 0.9 (2 lines) x 0.8, LE strip 2.0 x 0.8, no cross-veins (vein spacing <= 30 mm),
    collar-peg pads with 1.5 holes in the shingle overlap.
Rev D merges (wingspec REV D): 01 open-top saddle bosses + aft gusset, centred on the channel (boss_solid,
rooted_boss); 02 'rec' rims (rim_split: joint/LE edges 0.45, free edges 0.9; LE strip 0.9; lowered vein
stubs); D2 rod-root BOND WINDOWS (channel unroofed + slot into the bore, rod root bonded to the spar);
14 root ramp (vein widens to the boss length aft of the gusset); generic boss for any rod path
(boss_on_path, used by the gull-tip P4).
"""
import sys, math, json
sys.path.insert(0, '/home/rscl/sopdu-wing')
import numpy as np
import shapely
import trimesh
import manifold3d as m3
from shapely.geometry import Polygon, LineString, box, Point, MultiPolygon
from shapely.ops import unary_union
from shapely.geometry.polygon import orient
import wingspec as W

PARTS = '/home/rscl/sopdu-wing/parts'
TAN = math.tan(math.radians(W.VEIN_SWEEP_DEG))
ZC = W.SPAR_Z
GRID = [40.0 + W.VEIN_PITCH * k for k in range(-3, 26)]      # global vein roots (Y=0)
RIM_W = W.RIM_WIDTH_C
FLOOR = W.FABRIC_Z                                         # groove floor = fabric level


# ------------------------------------------------------------------ vein centerlines
def vein_x(xr, y):
    return xr + TAN * y + W.VEIN_CURVE * (np.asarray(y) / W.VEIN_CURVE_REF) ** 2


def centerline(xr, y0=-4.0, y1=260.0, n=264):
    ys = np.linspace(y0, y1, n)
    return np.c_[vein_x(xr, ys), ys]


def vein_tip_x(xr):
    """X where the (unscalloped) trailing edge is crossed by vein xr."""
    y = W.trailing_edge_y(xr)
    for _ in range(60):
        y = W.trailing_edge_y(float(vein_x(xr, y)))
    return float(vein_x(xr, y))


TIP_NODES = sorted(vein_tip_x(r) for r in GRID          # scallop peaks at the rod-carrying vein tips (rev C.1)
                   if r in getattr(W, 'RODDED_ROOTS', GRID) or r < 18.0)
SCALLOP = 2.0


def te_scalloped(x):
    """Global scalloped trailing edge: full chord at the feather tips (vein ends),
    SCALLOP mm shallower midway between them. Continuous across panel joints."""
    x = float(x)
    i = int(np.clip(np.searchsorted(TIP_NODES, x) - 1, 0, len(TIP_NODES) - 2))
    a, b = TIP_NODES[i], TIP_NODES[i + 1]
    s = (x - a) / (b - a)
    return W.trailing_edge_y(x) - SCALLOP * math.sin(math.pi * s) ** 2


def band(pts, w, cap=2):
    """Constant-width strip along a polyline (flat caps)."""
    return LineString(pts).buffer(w / 2, cap_style=cap, join_style=2)


# ------------------------------------------------------------------ geometry -> manifold
def polys(g):
    if g is None or g.is_empty:
        return []
    if g.geom_type == 'Polygon':
        return [g]
    return [p for p in getattr(g, 'geoms', []) if p.geom_type == 'Polygon']


def clean(g, min_area=0.02):
    g = shapely.set_precision(g.buffer(0), 1e-3)
    out = []
    for p in polys(g):
        p = p.simplify(4e-3)
        if p.area > min_area:
            out.append(orient(p, 1.0))
    return out


def to_cs(g):
    rings = []
    for p in clean(g):
        rings.append(np.asarray(p.exterior.coords)[:-1])
        rings += [np.asarray(r.coords)[:-1] for r in p.interiors]
    return m3.CrossSection(rings, m3.FillRule.EvenOdd)


def extrude(g, z0, z1):
    if g is None or g.is_empty:
        return m3.Manifold()
    return m3.Manifold.extrude(to_cs(g), z1 - z0).translate([0, 0, z0])


def yz_extrude(profile, x0, x1):
    """Extrude a (Y,Z) profile along +X from x0 to x1."""
    m = m3.Manifold.extrude(to_cs(profile), x1 - x0)
    return m.transform([[0, 0, 1, x0], [1, 0, 0, 0], [0, 1, 0, 0]])


def d_profile(R, n=96, foot_h=None, front_h=None):
    """Boss cross-section (Y,Z). Rev B: D = ring + full-width pedestal to Z=0.
    Rev B.2 (W.BOSS_KEYHOLE): keyhole = ring + 45-deg V tangent to the ring + a
    full-width foot 0..foot_h (veins / LE strip fuse into it). Support-free."""
    th = np.linspace(0, 2 * np.pi, n, endpoint=False)
    circ = Polygon(np.c_[R * np.cos(th), ZC + R * np.sin(th)])
    if not getattr(W, 'BOSS_KEYHOLE', False) or foot_h is None:
        return unary_union([circ, box(-R, 0.0, R, ZC)]).intersection(box(-20, 0, 20, 40))
    s = R / math.sqrt(2.0)
    tz = ZC - s                       # tangent points (+-s, tz); flanks run down-in at 45 deg
    if tz - s >= 0:
        v = Polygon([(-s, tz), (s, tz), (0.0, tz - s)])
    else:
        v = Polygon([(-s, tz), (s, tz), (s - tz, 0.0), (-(s - tz), 0.0)])
    v = unary_union([v, box(-s, tz, s, ZC)])
    if front_h is None:
        foot = box(-R, 0.0, R, foot_h)
    else:   # rev C: full-height foot only aft of the spar axis (veins / LE strip side)
        foot = unary_union([box(-R, 0.0, R, front_h), box(0.0, 0.0, R, foot_h)])
    return unary_union([circ, v, foot]).intersection(box(-20, 0, 20, 40))


def boss_solid(x0, x1, foot_h, front_h=None):
    xm = 0.5 * (x0 + x1)
    R = W.boss_r(xm)
    prof = d_profile(R, foot_h=foot_h, front_h=front_h)
    g = W.boss_gusset(xm) if hasattr(W, 'boss_gusset') else 0.0
    if g > 0:   # rev C.4 aft gusset: foot to R + g at full height + 45-deg ramp up to the spar axis
        prof = unary_union([prof, Polygon([(0, 0), (R + g, 0), (R + g, foot_h), (R + g - (ZC - foot_h), ZC), (0, ZC)])])
        prof = prof.difference(bore_profile(W.sleeve_bore(xm) / 2))
    if getattr(W, 'BOSS_SADDLE', False):   # rev C.4 open-top saddle (snaps over the spar)
        prof = prof.intersection(box(-20, -1, 20, ZC + W.boss_saddle_c(xm)))
    return yz_extrude(prof, x0, x1)


def bore_profile(r, n=96):
    """Bore cross-section (Y,Z): circle, or (W.BORE_TEARDROP) a truncated teardrop
    with 45-deg roof flanks and a flat 0.83 r bridge at Z = ZC + r."""
    th = np.linspace(0, 2 * np.pi, n, endpoint=False)
    circ = Polygon(np.c_[r * np.cos(th), ZC + r * np.sin(th)])
    if not getattr(W, 'BORE_TEARDROP', False):
        return circ
    s = r / math.sqrt(2.0)
    k = r * (math.sqrt(2.0) - 1.0)
    roof = Polygon([(-s, ZC + s), (s, ZC + s), (k, ZC + r), (-k, ZC + r)])
    return unary_union([circ, roof, box(-s, ZC, s, ZC + s)])


def bore_solid(x0, x1):
    xm = 0.5 * (x0 + x1)
    r = W.sleeve_bore(xm) / 2
    return yz_extrude(bore_profile(r), x0 - 0.1, x1 + 0.1)




def groove_runs(path, gw, zone, min_len=8.0, step=0.1):
    """Contiguous runs of the centerline where the WHOLE perpendicular groove section
    (width gw) lies inside zone -> groove ends are square to the rod, never slanted."""
    p = np.asarray(path, float)
    seg = np.r_[0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]
    s = np.arange(0, seg[-1], step)
    pts = np.c_[np.interp(s, seg, p[:, 0]), np.interp(s, seg, p[:, 1])]
    t = np.gradient(pts, axis=0)
    t /= np.linalg.norm(t, axis=1)[:, None]
    n = np.c_[-t[:, 1], t[:, 0]]
    a = pts + n * gw / 2
    b = pts - n * gw / 2
    lines = shapely.linestrings(np.stack([a, b], 1))
    shapely.prepare(zone)
    ok = shapely.contains(zone, lines)
    runs = []
    i = 0
    while i < len(ok):
        if ok[i]:
            j = i
            while j + 1 < len(ok) and ok[j + 1]:
                j += 1
            if (j - i) * step >= min_len:
                # keep the original polyline vertices inside the run for a smooth path
                r = pts[i:j + 1]
                idx = np.linspace(0, len(r) - 1, max(2, int((j - i) * step / 2.0) + 1)).round().astype(int)
                runs.append(r[np.unique(idx)])
            i = j + 1
        else:
            i += 1
    return runs


def finalize(man):
    """manifold -> clean float32-safe trimesh that reloads watertight."""
    man = man.simplify(0.003)
    mesh = man.to_mesh()
    v = np.asarray(mesh.vert_properties)[:, :3].astype(np.float32).astype(np.float64)
    tm = trimesh.Trimesh(v, np.asarray(mesh.tri_verts), process=False)
    tm.merge_vertices()
    tm.update_faces(tm.unique_faces() & tm.nondegenerate_faces(height=0.0))
    tm.remove_unreferenced_vertices()
    if not tm.is_watertight:
        trimesh.repair.fill_holes(tm)
    trimesh.repair.fix_normals(tm)
    return tm



# ------------------------------------------------------------------ rev C helpers
def s_edge(y):
    """X offset of a skewed joint edge / vein centerline at chord station y (pivot Y=0)."""
    return float(W.joint_edge_x(0.0, y))


def side_region(xp, right=True, y0=-20.0, y1=320.0, n=170, far=400.0):
    """Half-plane bounded by the skewed line x = xp + s(y): right (outboard) or left side."""
    ys = np.linspace(y0, y1, n)
    line = [(xp + s_edge(y), y) for y in ys]
    if right:
        return Polygon(line + [(xp + far, y1), (xp + far, y0)]).buffer(0)
    return Polygon(line + [(xp - far, y1), (xp - far, y0)]).buffer(0)


def panel_rods(name):
    return W.PANEL_MAX_ROD[name]


def panel_levels(name):
    d = W.PANEL_MAX_ROD[name]
    return W.pause2_z(d), W.vein_top_z(d)


def y_channel_start(R, p2):
    """Y where a channel may start inside its root boss (rod root captured by the boss).
    On the 4 mm tube the roof top (p2+0.4) stays >= 0.45 below the bore -> the channel runs
    under the spar to 0.6 behind the boss front face. On the 6 mm doubler the bore bottom
    (Z 1.275) is below pause 2 -> keep the channel's top corner >= 0.5 from the bore."""
    r = W.SPAR_OD / 2 + 0.125 if R < 4.0 else W.SPAR_DOUBLER_OD / 2 + 0.125
    if getattr(W, 'ROD_WINDOW', False) and R >= 4.0:      # rev D bond window: rod front end just clears the 6/4
        return W.WINDOW_Y0_DBL
    if ZC - r >= p2 + W.ROOF_LAYERS * W.LAYER + 0.2:     # roof complete below the bore (>= 0.675 solid over the channel)
        return -R + 0.6
    dz = ZC - p2
    return math.ceil(math.sqrt(max(0.0, (r + 0.5) ** 2 - dz ** 2)) * 20) / 20


def rooted_boss(r, name):
    """Root boss of grid vein r on panel `name` (None if its root is off the panel spar)."""
    a, b = W.PANEL_SPAR[name]
    R = W.boss_r(r)
    if getattr(W, 'BOSS_CENTER_ON_CHANNEL', False):     # rev C.4: centre on the swept channel inside the boss
        xc = r + TAN * 0.5 * (y_channel_start(R, W.pause2_z(W.ROD_D)) + R)
    else:
        xc = r + TAN * R * 0.5
    if not (a <= xc <= b):
        return None
    BL = W.boss_len(r) if hasattr(W, 'boss_len') else W.BOSS_LEN
    return (max(a, xc - BL / 2), min(b, xc + BL / 2))


def boss_on_path(path, name):
    """Rev D: boss centred on an arbitrary rod path (gull-tip fan rods) at Y = (y_ch0 + R)/2."""
    a, b = W.PANEL_SPAR[name]
    p = np.asarray(path, float)
    xr = float(np.interp(0.0, p[:, 1], p[:, 0]))
    R = W.boss_r(xr)
    sw = path_sweep(p)
    if sw > W.FAN_SWEEP_MIN:          # fan rod: channel from FAN_CH_Y0, boss contains the swept channel
        ym = 0.5 * (W.FAN_CH_Y0 + R); BL = W.fan_boss_len(sw, R)
    else:
        ym = 0.5 * (y_channel_start(R, W.pause2_z(W.ROD_D)) + R)
        BL = W.boss_len(xr) if hasattr(W, 'boss_len') else W.BOSS_LEN
    xc = float(np.interp(ym, p[:, 1], p[:, 0]))
    if not (a <= xc <= b):
        return None
    return (max(a, xc - BL / 2), min(b + 1e-6, xc + BL / 2))


def path_sweep(p):
    """sweep of a rod path from the chord line (deg), measured over its first 20 mm"""
    p = np.asarray(p, float)
    q = p[np.argmin(np.abs(p[:, 1] - 20.0))]
    return math.degrees(math.atan2(q[0] - p[0][0], q[1] - p[0][1]))


def merge_iv(iv):
    iv = sorted(iv)
    merged = [list(iv[0])]
    for lo, hi in iv[1:]:
        if lo <= merged[-1][1] + 0.5:
            merged[-1][1] = max(merged[-1][1], hi)
        else:
            merged.append([lo, hi])
    return [tuple(m) for m in merged]


def peg_holes_dict():
    """Collar-peg holes (global frame): 2 per collar at the centre of the skewed 5 mm overlap,
    y = W.PEG_Y. Written to parts/collar_peg_holes.json by gen_P1.py (hardware agent reads it)."""
    joints = [(('P1', 'P2'), 177.5), (('P2', 'P3'), 312.5), (('P3', 'P4'), 447.5)]
    out = dict(rev=W.REV, frame='global wing frame (X span, Y chord aft, Z up); panels print flat with bed-side face at Z=0',
               peg_hole_d=W.COLLAR_PEG_D, peg_d=1.6, pad_r=W.PEG_PAD_R, pad_top_z=W.PEG_PAD_H,
               tab_top_z=0.0, tab_bottom_z=-1.0, note='Both pegs of each collar pass up through the 5 mm shingle overlap, which is skewed parallel to the veins: tab top (Z=0) -> outboard panel pad (its Z 0..0.8, bottom of stack) -> inboard panel pad (rides on top, Z 0.8..1.6 in the assembled stack; modelled at Z 0..0.8 because both panels are modelled on Z=0). Each panel has its own 1.5 hole + 1.65 R solid pad (2 lines round the hole) at each peg. Peg should reach Z>=1.6 above the tab top (1.6 dia, press fit, CA). Hole x positions follow the skewed overlap centre x = Xjoint + 0.2493*y + 6*(y/190)^2, so the tab must reach outboard of the 6 mm collar ring at y=9.5 on collars 1 and 3 (parallelogram tab).', collars=[])
    for i, ((pi, po), xj) in enumerate(joints):
        holes = [dict(x=round(xj + s_edge(y), 3), y=y, d=W.COLLAR_PEG_D, panels=[po, pi]) for y in W.PEG_Y]
        xs = [h['x'] for h in holes]
        out['collars'].append(dict(collar=i + 1, collar_x=W.COLLAR_X[i],
                                   collar_x_range=[W.COLLAR_X[i] - 3, W.COLLAR_X[i] + 3],
                                   inboard_panel=pi, outboard_panel=po, holes=holes,
                                   tab_must_cover_x=[round(min(xs) - 1.6, 2), round(max(xs) + 1.6, 2)],
                                   tab_must_cover_y=[W.PEG_Y[0] - 1.6, W.PEG_Y[-1] + 1.6]))
    out['pad'] = {'shape': "per joint and per panel: one 0.8-tall TPU plate = convex hull of two R1.65 discs round the holes, extended to that panel's own skewed edge rim", 'top_z_each_panel': 0.8, 'hole_wall_min': 0.9, 'assembled_stack': 'tab top Z 0 | outboard panel plate Z 0..0.8 | inboard panel plate Z 0.8..1.6 (assembled; both modelled at Z 0..0.8)', 'min_peg_length_above_tab': 1.6}
    out['status'] = 'final (rev C panels built with these holes)'
    return out


def write_peg_holes():
    json.dump(peg_holes_dict(), open(f'{PARTS}/collar_peg_holes.json', 'w'), indent=1)


def wrap_flap(name, bosses, y_fold):
    """Rev C.3 leading-edge wrap flap (global frame): the fabric strip forward of the fold line
    y_fold (= front of the LE strip) over the panel's spar span, flap width W.wrap_flap_w, with a
    notch (boss length + 1 mm each side / collar length + 1 mm each side) at every boss and collar."""
    X0, X1 = W.PANELS[name]
    xa = (W.P1_SPAR_START_X + W.WRAP_NOTCH_CLEAR) if name == 'P1' else X0 + s_edge(y_fold)
    xb = min(X1 + s_edge(y_fold), W.SPAR_X1)
    od = W.spar_od(0.5 * (xa + xb))
    fw = W.wrap_flap_w(od, y_fold)
    flap = box(xa, y_fold - fw, xb, y_fold)
    notches = [(a - W.WRAP_NOTCH_CLEAR, b + W.WRAP_NOTCH_CLEAR, 'boss') for a, b in bosses]
    for xc in W.COLLAR_X:
        a, b = xc - W.COLLAR_L / 2 - W.WRAP_NOTCH_CLEAR, xc + W.COLLAR_L / 2 + W.WRAP_NOTCH_CLEAR
        if b > xa and a < xb:
            notches.append((a, b, 'collar'))
    for a, b, _ in notches:
        flap = flap.difference(box(a, y_fold - fw - 1, b, y_fold))
    segs = [p for p in polys(flap) if p.area > 1.0]
    return dict(spar_od=od, y_fold=round(y_fold, 3), flap_w=round(fw, 2), loop_len=round(fw - W.WRAP_BOND_LAND, 2),
                x_range=[round(xa, 2), round(xb, 2)],
                notches=[[round(a, 2), round(b, 2), k] for a, b, k in notches if b > xa and a < xb],
                segments=[np.round(np.asarray(p.exterior.coords), 3).tolist() for p in segs],
                area_mm2=round(sum(p.area for p in segs), 0))


def add_peg_pads(spec, name):
    """Collar-peg pads: per joint, one 0.8 plate = hull of the 2 pad discs, extended to this
    panel's own edge rim so it is fused to the panel; plus the 1.5 through-holes."""
    X0, X1 = W.PANELS[name]
    for c in peg_holes_dict()['collars']:
        hs = [h for h in c['holes'] if name in h['panels']]
        if not hs:
            continue
        xe = (lambda y: X1 + s_edge(y) - 0.3) if c['inboard_panel'] == name else (lambda y: X0 + s_edge(y) + 0.3)
        pts = [Point(h['x'], h['y']).buffer(W.PEG_PAD_R, 48) for h in hs]
        pts += [Point(xe(h['y']), h['y']).buffer(0.45, 16) for h in hs]
        plate = unary_union(pts).convex_hull.intersection(spec.outline)
        spec.feats.append((plate, W.PEG_PAD_H))
        for h in hs:
            spec.holes.append((h['x'], h['y'], h['d']))


# ------------------------------------------------------------------ rev D helpers
def rim_split(outline, te_fn=None, free_line=None):
    """02 'rec': perimeter rim W.RIM_WIDTH_JOINT everywhere, W.RIM_WIDTH_FREE along the free (trailing) edge.
    free_line: optional shapely line of the free edge (default: the scalloped TE)."""
    wj, wf = W.RIM_WIDTH_JOINT, W.RIM_WIDTH_FREE
    rim = outline.difference(outline.buffer(-wj, join_style=2))
    if abs(wf - wj) > 1e-9:
        if free_line is None:
            te_fn = te_fn or te_scalloped
            lo, hi = outline.bounds[0] - 5, outline.bounds[2] + 5
            xs = np.linspace(lo, hi, int((hi - lo) * 4) + 1)
            free_line = LineString([(x, te_fn(x)) for x in xs])
        fz = free_line.buffer(wf + 0.3)
        free = outline.difference(outline.buffer(-wf, join_style=2)).intersection(fz)
        rim = unary_union([rim.difference(fz), free])
    return rim


def lower_stub(spec, body, g, idx=None):
    """02: the solid vein body aft of (channel end + VEIN_STUB_CAP) carries nothing (TPU EI ~0.5 % of the
    rod, no rod there): print it at rim height 0.8 instead of the full vein top."""
    if not getattr(W, 'VEIN_STUB_LOW', False) or g is None:
        return
    p = np.asarray(g['path'])
    t = p[-1] - p[-2]; t = t / np.linalg.norm(t)
    n = np.array([-t[1], t[0]])
    c = p[-1] + t * W.VEIN_STUB_CAP
    hp = Polygon([c + n * 50, c + n * 50 + t * 80, c - n * 50 + t * 80, c - n * 50])
    lo = body.intersection(hp)
    if lo.is_empty or lo.area < 0.05:
        return
    k = idx if idx is not None else max(i for i, (gg, h) in enumerate(spec.feats) if gg is body)
    spec.feats[k] = (body.difference(hp), spec.vtop)
    spec.feats.append((lo, W.RIM_HEIGHT))
    spec.notes['stub_lowered_mm2'] = round(spec.notes.get('stub_lowered_mm2', 0.0) + lo.area, 1)


def _pt_at_y(path, y):
    p = np.asarray(path, float)
    return np.array([float(np.interp(y, p[:, 1], p[:, 0])), y])


def root_ramp(spec, path, iv, clip):
    """14 strain relief (rev D form): trapezoid at full vein height from the gusset end (Y = R + g), boss
    length wide, tapering to the vein width over W.ROOT_RAMP_L along the rod."""
    if not getattr(W, 'ROOT_RAMP_L', 0):
        return
    xm = 0.5 * (iv[0] + iv[1]); R = W.boss_r(xm)
    ya = R + (W.boss_gusset(xm) if hasattr(W, 'boss_gusset') else 0.0)
    yb = ya + W.ROOT_RAMP_L
    A = _pt_at_y(path, ya); B = _pt_at_y(path, yb)
    wa = (iv[1] - iv[0]) / 2; wb = (W.ROD_D + W.CHANNEL_CLEAR + 2 * W.CHANNEL_WALL) / 2
    ramp = Polygon([(A[0] - wa, ya), (A[0] + wa, ya), (B[0] + wb, yb), (B[0] - wb, yb)]).intersection(clip)
    if not ramp.is_empty:
        spec.feats.append((ramp, spec.vtop))


def add_window(spec, g, iv):
    """D2 bond window over a boss-rooted channel: unroofed + slot up into the bore, Y y0 .. R + WINDOW_AFT."""
    if not getattr(W, 'ROD_WINDOW', False) or g is None:
        return
    xm = 0.5 * (iv[0] + iv[1]); R = W.boss_r(xm)
    y0 = W.WINDOW_Y0_DBL if R >= 4.0 else W.WINDOW_Y0_TUBE
    gus = W.boss_gusset(xm) if hasattr(W, 'boss_gusset') else 0.0
    if y0 < 0:     # tube: the slot runs out through the ring front -> extend the channel band forward to y0
        p = np.asarray(g['path']); t = p[1] - p[0]; t = t / np.linalg.norm(t)
        ext = band([p[0] + t * (y0 - p[0][1]) / t[1], p[0]], W.ROD_D + W.CHANNEL_CLEAR)
        poly = unary_union([g['poly'], ext])
    else:
        poly = g['poly']
    win = poly.intersection(box(-1e3, y0, 1e4, R + gus + W.WINDOW_AFT))
    if not win.is_empty:
        spec.windows.append(win)


# ------------------------------------------------------------------ panel build
class PanelSpec:
    def __init__(self, name):
        self.name = name
        self.feats = []        # (shapely geom, z_top) printed from Z=0
        self.grooves = []      # channels: dicts poly, d, path(Nx2), length, label, root
        self.holes = []        # (x, y, d) vertical through-holes
        self.bosses = []       # (x0, x1)
        self.windows = []      # rev D bond windows (XY polygons): no roof, slot from pause 2 up into the bore
        self.fabric = None
        self.outline = None
        self.notes = {}
        self.pause1 = W.FABRIC_Z
        self.pause2, self.vtop = panel_levels(name)


def add_channel(spec, path, d, zone, label, root, min_len=20.0):
    cw = d + W.CHANNEL_CLEAR
    runs = groove_runs(path, cw, zone, min_len)
    if not runs:
        return None
    run = runs[0] if root != 'finger' else max(runs, key=len)
    L_ = float(np.sum(np.linalg.norm(np.diff(run, axis=0), axis=1)))
    g = dict(poly=band(run, cw), d=d, path=run, length=L_, label=label, root=root)
    spec.grooves.append(g)
    return g


def add_vein(spec, path, d, clip, label):
    """Primary vein body (constant section rod + 0.10 + 2 x 0.45, top = panel vein top)."""
    body = band(path, d + W.CHANNEL_CLEAR + 2 * W.CHANNEL_WALL).intersection(clip)
    if body.is_empty or body.area < 2.0:
        return None
    spec.feats.append((body, spec.vtop))
    return body


def build_panel(spec):
    parts = []
    by_h = {}
    for g, h in spec.feats:
        by_h.setdefault(round(h, 3), []).append(g)
    for h, gs in by_h.items():
        parts.append(extrude(unary_union(gs), 0.0, h))
    for x0, x1 in spec.bosses:
        # channel starts aft of the axis (doubler bosses) -> front half of the foot only 0.8 tall
        R = W.boss_r(0.5 * (x0 + x1))
        front = W.RIM_HEIGHT if y_channel_start(R, spec.pause2) > 0 else None
        parts.append(boss_solid(x0, x1, spec.vtop, front))
    solid = m3.Manifold.batch_boolean(parts, m3.OpType.Add)
    cuts = []
    if spec.grooves:
        gp = unary_union([g['poly'] for g in spec.grooves])
        cuts.append(extrude(gp, FLOOR, spec.pause2))          # closed channel: roof above pause 2
    for x0, x1 in spec.bosses:
        cuts.append(bore_solid(x0, x1))
    if getattr(spec, 'windows', None):
        cuts.append(extrude(unary_union(spec.windows), spec.pause2, ZC + 0.01))
    for (x, y, d) in spec.holes:
        cuts.append(m3.Manifold.cylinder(40, d / 2, d / 2, 48).translate([x, y, -5]))
    if cuts:
        solid = solid - m3.Manifold.batch_boolean(cuts, m3.OpType.Add)
    return finalize(solid)


def write_panel(spec, tm):
    name = spec.name
    tm.export(f'{PARTS}/{name}.stl')
    tm2 = trimesh.load(f'{PARTS}/{name}.stl')
    # cut length: channel length - 0.5 end clearance; finger rods also lose the 0.35 by which their
    # channel overlaps the base channel (finger rod butts on the base rod's side)
    rods = [dict(label=g['label'], d=g['d'], length=round(g['length'], 1), root=g['root'],
                 cut_length=round(g['length'] - 0.5 - (g['d'] / 2 if g['root'] == 'finger' else 0.0), 1),
                 z=FLOOR + g['d'] / 2, path=np.round(g['path'], 3).tolist()) for g in spec.grooves]
    json.dump(dict(name=name, rev=W.REV, pause1_z=spec.pause1, pause2_z=spec.pause2, vein_top_z=spec.vtop,
                   rods=rods, bosses=spec.bosses, holes=spec.holes, windows=[np.round(np.asarray(w.exterior.coords), 3).tolist() for w in getattr(spec, 'windows', []) for w in polys(w)],
                   fabric_area_mm2=round(spec.fabric.area, 0) if spec.fabric is not None else None,
                   wrap=getattr(spec, 'wrap', None),
                   notes=spec.notes),
              open(f'{PARTS}/{name}_rods.json', 'w'), indent=1)
    lo, hi = tm2.bounds
    info = dict(watertight=bool(tm2.is_watertight), bodies=len(tm2.split(only_watertight=False)),
                bbox=[lo.round(2).tolist(), hi.round(2).tolist()],
                volume_mm3=round(tm2.volume, 1), mass_g=round(tm2.volume * W.TPU_DENSITY, 2),
                n_rods=len(rods), rod_len_total=round(sum(r['length'] for r in rods), 0),
                bosses=[(round(a, 2), round(b, 2)) for a, b in spec.bosses])
    print(name, json.dumps(info))
    return tm2, info


def preview(spec, tm, path, title):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection
    fig, ax = plt.subplots(figsize=(7, 9))
    if spec.fabric is not None:
        for p in polys(spec.fabric):
            ax.fill(*p.exterior.xy, color='#efe9d8', lw=0)
    for seg in (getattr(spec, 'wrap', None) or {}).get('segments', []):
        q = np.asarray(seg); ax.fill(q[:, 0], q[:, 1], color='#d8cfb4', lw=0.3, ec='k')
    tri = tm.vertices[tm.faces]
    up = tm.face_normals[:, 2] > 0.5
    z = tri[up][:, :, 2].mean(1)
    pc = PolyCollection(tri[up][:, :, :2], array=z, cmap='viridis', edgecolors='none')
    ax.add_collection(pc)
    fig.colorbar(pc, ax=ax, label='Z top (mm)', shrink=0.6)
    for g in spec.grooves:
        ax.plot(g['path'][:, 0], g['path'][:, 1], color='r', lw=0.6)
    for (x, y, d) in spec.holes:
        ax.add_patch(plt.Circle((x, y), d / 2, color='k'))
    lo, hi = tm.bounds
    ax.set_xlim(lo[0] - 5, hi[0] + 5); ax.set_ylim(hi[1] + 5, lo[1] - 5)
    ax.set_aspect('equal'); ax.set_xlabel('X span (mm)'); ax.set_ylabel('Y chord (mm, LE top)')
    ax.set_title(title, fontsize=9)
    fig.savefig(path, dpi=130, bbox_inches='tight')
    plt.close(fig)


# ------------------------------------------------------------------ standard (P1..P3) panel
def skew_outline(name, y_le):
    X0, X1 = W.PANELS[name]
    ys = np.linspace(y_le, 300.0, 200)
    xin = (lambda y: X0) if name == 'P1' else (lambda y: X0 + s_edge(y))
    band_ = Polygon([(xin(y), y) for y in ys] + [(X1 + s_edge(y), y) for y in ys[::-1]]).buffer(0)
    xs = np.linspace(X0 - 2, X1 + 90, int((X1 + 92 - X0) * 4) + 1)
    te_reg = Polygon([(xs[0], y_le), (xs[-1], y_le)] + [(x, te_scalloped(x)) for x in xs[::-1]]).buffer(0)
    return orient(band_.intersection(te_reg).buffer(0), 1.0)


def standard_panel(name, inboard_veins_from=None, rib_rooted=()):
    """Skewed-joint feather panel with enclosed rod channels and scalloped TE.
    inboard_veins_from: (P1) X where vein bodies may begin (root snap band inboard of it).
    rib_rooted: grid roots of P1 veins rooted on the root-rib snap band (not on a boss)."""
    X0, X1 = W.PANELS[name]
    a, b = W.PANEL_SPAR[name]
    R = W.boss_r(0.5 * (a + b))
    y_le = R - 0.8
    spec = PanelSpec(name)
    outline = skew_outline(name, y_le)
    spec.outline = outline
    if name == 'P1':
        vreg = box(inboard_veins_from, -50, X1 + 200, 400)
    else:
        vreg = side_region(X0 + W.OVERLAP + W.OVERLAP_VEIN_GAP, True)   # no veins in the overlap
    vclip = outline.intersection(vreg)
    # rim (perimeter, 2 lines x 0.8)
    spec.feats.append((rim_split(outline), W.RIM_HEIGHT))      # 02: free-edge / joint-edge widths
    # leading-edge strip (outboard panels: not inside the shingle overlap)
    strip = box(X0 - 5, y_le, X1 + 10, y_le + W.LE_STRIP_W_C).intersection(outline)
    if name != 'P1':
        strip = strip.intersection(vreg)
    spec.feats.append((strip, W.RIM_HEIGHT))
    # channel zone: 3 mm clear of every rim
    gz = outline.buffer(-(RIM_W + W.ROD_END_CLEAR), join_style=2)
    if name == 'P1':      # rib-rooted veins: channel end 0.45 outboard of the vein's inboard end
        gz = unary_union([gz, box(inboard_veins_from + W.CHANNEL_WALL, y_le + 6, 60.0, 190.0)])
    p2 = spec.pause2
    yc0 = y_channel_start(R, p2)
    spec.notes['channel_start_y_in_boss'] = yc0
    bosses = []
    veins = []
    for r in GRID:
        if r not in W.RODDED_ROOTS:          # rev C.1: unrodded grid veins are removed entirely
            continue
        iv = rooted_boss(r, name)
        if iv is None and r not in rib_rooted:
            continue
        d = W.vein_rod_d(r)
        path = centerline(r)
        body = add_vein(spec, path, d, vclip, f'{name}-v{r:.0f}')
        if body is None:
            continue
        if iv is not None:
            bosses.append(iv)
            zone = unary_union([gz.intersection(body.buffer(1e-3)),
                                body.buffer(1e-3).intersection(box(X0 - 5, y_le - 1, X1 + 200,
                                                                   y_le + RIM_W + W.ROD_END_CLEAR + 2.0)),
                                box(iv[0] + W.CHANNEL_WALL, yc0, iv[1] - W.CHANNEL_WALL, R + 0.2)])
            g = add_channel(spec, path, d, zone, f'{name}-v{r:.0f}', 'boss')
            add_window(spec, g, iv)
            root_ramp(spec, path, iv, vclip)
        else:
            g = add_channel(spec, path, d, gz.intersection(body.buffer(1e-3)), f'{name}-v{r:.0f}', 'rib')
        lower_stub(spec, body, g)
        veins.append(r)
    spec.bosses = merge_iv(bosses)
    spec.notes['vein_roots'] = veins
    # collar-peg pads + holes (shingle overlap)
    add_peg_pads(spec, name)
    spec.notes['n_cross_veins'] = 0
    spec.fabric = outline.intersection(box(X0 - 5, y_le, X1 + 200, 400))     # rev C.3: fabric from the fold line aft
    spec.wrap = wrap_flap(name, spec.bosses, y_le)
    spec.R, spec.y_le, spec.vclip, spec.gz = R, y_le, vclip, gz
    return spec


# ------------------------------------------------------------------ rev D: L/R emboss tag (20 #12 / D9)
def tag_polys(text, cx, cy, size=None):
    """shapely polygons of `text` (DejaVu Sans Bold), cap height ~size, centred at (cx, cy), readable from +Z."""
    from matplotlib.textpath import TextPath
    from matplotlib.font_manager import FontProperties
    size = size or getattr(W, 'EMBOSS_SIZE', 5.0)
    tp = TextPath((0, 0), text, size=size * 1.37, prop=FontProperties(family='DejaVu Sans', weight='bold'))
    geoms = []
    for poly in tp.to_polygons(closed_only=True):
        if len(poly) >= 3:
            geoms.append(Polygon(poly).buffer(0))
    g = geoms[0]
    for q in geoms[1:]:
        g = g.symmetric_difference(q)
    g = g.buffer(0)
    b = g.bounds
    from shapely import affinity
    return affinity.translate(g, cx - 0.5 * (b[0] + b[2]), cy - 0.5 * (b[1] + b[3]))


def tag_spot(name, J=None):
    """tag centre: midpoint of the widest gap between neighbouring rods at a station clear of the solar frame."""
    J = J or json.load(open(f'{PARTS}/{name}_rods.json'))
    y = 120.0 if name == 'P1' else 55.0
    xs = sorted(float(np.interp(y, np.asarray(r['path'])[:, 1], np.asarray(r['path'])[:, 0]))
                for r in J['rods'] if np.asarray(r['path'])[:, 1].max() > y + 10 and np.asarray(r['path'])[:, 1].min() < y)
    gaps = [(b - a, 0.5 * (a + b)) for a, b in zip(xs[:-1], xs[1:])]
    return max(gaps)[1], y


def tag_manifold(text, cx, cy, size=None, z1=None):
    return extrude(tag_polys(text, cx, cy, size), 0.0, z1 or getattr(W, 'EMBOSS_H', 0.8))
