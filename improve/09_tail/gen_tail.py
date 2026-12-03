"""SOPDU V-fan tail: printable parts (rev C method: TPU 95A on ripstop, pause 1 Z 0.4 fabric,
pause 2 Z 1.6 rods (uxcell 1.0 x 305 solid carbon), roof to Z 2.0) + PETG-CF hub and tube couplers.
Writes STLs, tail_parts.json (masses, rod cut list, transforms), previews.
Panel CAD frame (wing-like, so panel_lib's boss/bore profiles apply unchanged):
  X = spanwise along the hinge tube (0 at panel root edge), Y = chordwise aft of the hinge line,
  Z = up from the bed (fabric side down = lower/inner side of the V)."""
import sys, math, json
sys.path.insert(0, '/home/rscl/sopdu-wing'); sys.path.insert(0, '/home/rscl/sopdu-wing/parts')
sys.path.insert(0, '/home/rscl/sopdu-wing/improve/09_tail')
import numpy as np, trimesh, manifold3d as m3
from shapely.geometry import Polygon, LineString, Point, box
from shapely.ops import unary_union
import wingspec as W
import panel_lib as L
import final_design as FD

HERE = '/home/rscl/sopdu-wing/improve/09_tail'
T = FD.TAIL
mm = 1000.0
CR, CT, S, SW = T['cr'] * mm, T['ct'] * mm, T['s'] * mm, T['sweep_le']
XH = T['hf'] * CR                     # hinge line, mm aft of the root LE
YCUT, XCUT = T['y_cut'] * mm, T['x_cut'] * mm
GAM = T['gam']
TL = math.tan(math.radians(SW))

# ---------------- rev C section constants (from wingspec) ----------------
ROD = W.ROD_D                                   # 1.0
CH_W = ROD + W.CHANNEL_CLEAR                    # 1.2 channel
VEIN_W = CH_W + 2 * W.CHANNEL_WALL              # 2.1 vein
P1Z, P2Z, VTOP = W.FABRIC_Z, W.pause2_z(ROD), W.vein_top_z(ROD)   # 0.4 / 1.6 / 2.0
RIM_W, RIM_H = W.RIM_WIDTH_C, W.RIM_HEIGHT       # 0.9 x 0.8
LE_W = W.LE_STRIP_W_C                            # 2.0
TUBE_OD, TUBE_ID = W.SPAR_OD, W.SPAR_ID          # hinge tube = wing spar stock 4/2.5
BORE_R = W.SLEEVE_BORE / 2                       # 2.125
BOSS_R = BORE_R + W.BOSS_WALL                    # 3.325
ZC = W.SPAR_Z                                    # 4.4: rods pass under the bore (bore floor 2.275 > roof 2.0)
assert ZC - BORE_R > VTOP + 0.2

# ---------------- planform (panel frame: Xp chord aft of root LE, Yp span) -> CAD (X=Yp, Y=Xp-XH) ----------------
def te_x(y): return CR + (S * TL + CT - CR) * y / S
def le_x(y): return y * TL
LE_CHAMFER = (13.0, 12.0)      # (chord mm behind the root LE on the root edge, span mm along the LE): clears the other half's LE corner at +-25 deg
pent = Polygon([(LE_CHAMFER[0], 0), (le_x(LE_CHAMFER[1]), LE_CHAMFER[1]), (le_x(S), S), (te_x(S), S), (te_x(YCUT), YCUT), (XH + XCUT, 0)])
def rounded(p, r):   # round convex corners only
    return p.buffer(-r, join_style=1).buffer(r, join_style=1)
outline_p = unary_union([rounded(pent, 14.0), pent.intersection(box(-1, -1, XH + XCUT + 40, YCUT + 20))]).buffer(0)
outline_p = outline_p.intersection(pent)       # keep root & notch edges sharp, tip corners rounded
to_cad = lambda g: __import__('shapely').affinity.affine_transform(g, [0, 1, 1, 0, 0, -XH])   # (xp,yp)->(yp, xp-XH)
OUT = to_cad(outline_p)

# ---------------- rays (rectrix rachises) ----------------
import ray_layout
FOCUS = (-60.0, -140.0)        # CAD frame: inboard of the root and ahead of the root LE (the "pygostyle" the rays fan from)
RAY_SPACING = 40.0             # boundary spacing of the ray tips -> max membrane span ~30 mm (tail pressure <= 1/3 of the wing)
_r, _spans = ray_layout.layout(OUT, XH, S, FOCUS, RAY_SPACING)
rays = [dict(k=k, path=p, length=float(np.sum(np.linalg.norm(np.diff(p, axis=0), axis=1)))) for k, p in enumerate(_r)]

# ---------------- hinge tube bosses ----------------
X_TIP_LE = (XH) / TL                          # where the hinge line meets the LE (X span)
tube_x1 = min(S - 6.0, X_TIP_LE - 4.0)        # outboard end of the tube inside the panel
boss_x = [(0.0, 6.0)]                           # root boss (servo side)
for r in rays:
    ln = LineString(r['path']); ip = ln.intersection(LineString([(-5, 0), (S + 5, 0)]))
    if not ip.is_empty and 0 < ip.x < tube_x1 - 3:
        boss_x.append((ip.x - 3.0, ip.x + 3.0)); r['x_cross'] = ip.x
boss_x.append((tube_x1 - 4.0, tube_x1))
boss_x = sorted(boss_x)
merged = []
for a, b in boss_x:
    if merged and a <= merged[-1][1] + 1.0: merged[-1] = (merged[-1][0], max(b, merged[-1][1]))
    else: merged.append((a, b))
boss_x = merged

def boss_solid(x0, x1):
    return L.yz_extrude(L.d_profile(BOSS_R, foot_h=VTOP), x0, x1)
def bore_solid(x0, x1):
    return L.yz_extrude(L.bore_profile(BORE_R), x0 - 0.1, x1 + 0.1)

def build_half():
    feats = []
    rim = OUT.difference(OUT.buffer(-RIM_W))
    feats.append((rim, RIM_H))
    # LE strip along the leading edge (panel-frame LE line from root to tip)
    le = to_cad(LineString([(LE_CHAMFER[0], 0), (le_x(LE_CHAMFER[1]), LE_CHAMFER[1]), (le_x(S), S)])).buffer(LE_W, cap_style=2).intersection(OUT)
    feats.append((le, RIM_H))
    # hinge strip under the tube (joins the bosses), 3 wide, vein-top tall
    feats.append((box(0, -1.5, tube_x1, 1.5).intersection(OUT), VTOP))
    def ext(p, e=12.0):      # vein runs on to the rim; the channel (rod) stops 3 mm inside it -> closed ends
        p = np.asarray(p); d0 = p[0] - p[1]; d1 = p[-1] - p[-2]
        return np.r_[[p[0] + d0 / np.linalg.norm(d0) * e], p, [p[-1] + d1 / np.linalg.norm(d1) * e]]
    veins = unary_union([L.band(ext(r['path']), VEIN_W) for r in rays]).intersection(OUT)
    feats.append((veins, VTOP))
    parts = [L.extrude(g, 0.0, h) for g, h in feats]
    parts += [boss_solid(a, b) for a, b in boss_x]
    solid = m3.Manifold.batch_boolean(parts, m3.OpType.Add)
    ch = unary_union([L.band(r['path'], CH_W) for r in rays])
    cuts = [L.extrude(ch, P1Z, P2Z)] + [bore_solid(a, b) for a, b in boss_x]
    solid = solid - m3.Manifold.batch_boolean(cuts, m3.OpType.Add)
    # tube bore open at the root end (tube enters from the hub): extend the bore through x<0
    solid = solid - L.yz_extrude(L.bore_profile(BORE_R), -2.0, 1.0)
    return L.finalize(solid)

# ---------------- hub ("pygostyle") and couplers, PETG-CF, BODY frame (mm): x aft of wing spar, y right, z up ----------------
SERVO = dict(L=20.2, W=9.3, H=16.5, ear_L=28.4, ear_t=1.6, ear_z=12.0, shaft_off=5.2)   # ES9051 + 0.2-0.4 clearance; MEASURE
BOOM_OD, BOOM_ID = W.SPAR_DOUBLER_OD, W.SPAR_DOUBLER_ID      # boom = wing doubler stock 6/4
XA = T['xa'] * mm; YR = T['yr'] * mm
HX = XA + XH                     # hinge x in the body frame

def frame(side):
    g = math.radians(GAM)
    es = np.array([0, side * math.cos(g), math.sin(g)])
    ex = np.array([1.0, 0, 0]); en = np.cross(ex, es) * side      # panel normal, upper side
    return ex, es, en

def place(man, side, origin, cols):
    """man built in a local frame (u, v, w) -> body: origin + u*cols[0] + v*cols[1] + w*cols[2]"""
    Mx = np.c_[cols[0], cols[1], cols[2], origin]
    return man.transform(Mx[:3].tolist())

SLEEVE = dict(gap=1.5, length=7.0, od=8.4, bore=4.2)   # bearing sleeve on each hinge axis, 1.5 mm axial gap to the panel root boss
HORN = dict(t=3.0, arm=10.0, hole=1.0, gap=0.5)        # printed horn clamped (CA) on the tube root, inboard of the sleeve

def hub():
    """Boom socket + two bearing sleeves on the +-GAM hinge axes. Servos live in the fuselage and drive the
    horns through 0.8 mm music-wire pushrods along the boom (moves 8.6 g of servo forward, ~2.6 g m less nose ballast)."""
    parts, cuts = [], []
    x0 = HX - 30.0
    rot_x = [[0, 0, 1, 0], [0, 1, 0, 0], [-1, 0, 0, 0]]
    parts.append(m3.Manifold.cylinder(36.0, BOOM_OD / 2 + 1.6, BOOM_OD / 2 + 1.6, 48).transform([[0, 0, 1, x0], [0, 1, 0, 0], [-1, 0, 0, 0]]))
    cuts.append(m3.Manifold.cylinder(25.0, (BOOM_OD + 0.1) / 2, (BOOM_OD + 0.1) / 2, 48).transform([[0, 0, 1, x0 - 0.01], [0, 1, 0, 0], [-1, 0, 0, 0]]))
    for side in (1, -1):
        ex, es, en = frame(side)
        hp = np.array([HX, side * YR, 0.0])
        o = hp - es * (SLEEVE['gap'] + SLEEVE['length'])
        cols = [ex, en, es]
        parts.append(place(m3.Manifold.cylinder(SLEEVE['length'], SLEEVE['od'] / 2, SLEEVE['od'] / 2, 48), side, o, cols))
        cuts.append(place(m3.Manifold.cylinder(SLEEVE['length'] + 2, SLEEVE['bore'] / 2, SLEEVE['bore'] / 2, 40).translate([0, 0, -1]), side, o, cols))
        # web from the boom socket to the sleeve (3 mm thick, in the plane of the sleeve axis and the boom)
        c_mid = o + es * SLEEVE['length'] / 2
        for dx in (-9.0, 3.0):
            a = np.array([HX + dx, 0.0, 0.0]); b_ = c_mid + ex * dx
            dvec = b_ - a; Ld = np.linalg.norm(dvec); dz = dvec / Ld
            ux = ex if abs(dz @ ex) < 0.9 else en
            ux = ux - dz * (ux @ dz); ux /= np.linalg.norm(ux); uy = np.cross(dz, ux)
            parts.append(place(m3.Manifold.cube([6.0, 3.0, Ld]).translate([-3.0, -1.5, 0]), side, a, [ux, uy, dz]))
    solid = m3.Manifold.batch_boolean(parts, m3.OpType.Add)
    solid = solid - m3.Manifold.batch_boolean(cuts, m3.OpType.Add)
    return L.finalize(solid)

def coupler():
    """horn: hub OD 8 x 3 with a 4.05 bore (CA on the tube), arm 10 mm to a 1.0 hole for a Z-bend 0.8 wire pushrod."""
    hubc = m3.Manifold.cylinder(HORN['t'], 4.0, 4.0, 48)
    arm = m3.Manifold.cube([HORN['arm'] + 2.5, 4.4, HORN['t']]).translate([0, -2.2, 0])
    tip = m3.Manifold.cylinder(HORN['t'], 2.2, 2.2, 32).translate([HORN['arm'], 0, 0])
    bore = m3.Manifold.cylinder(HORN['t'] + 2, 2.025, 2.025, 40).translate([0, 0, -1])
    hole = m3.Manifold.cylinder(HORN['t'] + 2, HORN['hole'] / 2, HORN['hole'] / 2, 20).translate([HORN['arm'], 0, -1])
    return L.finalize(hubc + arm + tip - bore - hole)

def to_body(tm, side):
    """panel CAD frame -> body frame (mm). CAD X = span along es, CAD Y = chord aft of hinge, CAD Z = along the upper normal."""
    ex, es, en = frame(side)
    hp = np.array([HX, side * YR, 0.0])
    zoff = -ZC     # tube axis on the hinge axis
    v = tm.vertices.copy()
    if side < 0:      # left half is printed mirrored (CAD X -> -X? no: mirror the chord frame) -> mirror Y of body
        pass
    pts = hp + np.outer(v[:, 0], es) + np.outer(v[:, 1], ex) + np.outer(v[:, 2] + zoff, en)
    out = trimesh.Trimesh(pts, tm.faces.copy(), process=False)
    if np.linalg.det(np.c_[es, ex, en]) < 0: out.invert()
    return out

if __name__ == '__main__':
    half = build_half()
    half.export(f'{HERE}/tail_half_R.stl')
    Mh = m3.Manifold(m3.Mesh(vert_properties=np.asarray(half.vertices, np.float32), tri_verts=np.asarray(half.faces, np.uint32)))
    left = L.finalize(Mh.mirror([1, 0, 0]))
    left.apply_translation([-left.bounds[0][0], 0, 0]); left.export(f'{HERE}/tail_half_L.stl')
    hb = hub(); hb.export(f'{HERE}/tail_hub.stl')
    cp = coupler(); cp.export(f'{HERE}/tail_horn.stl')
    # fabric & rods
    fab_area = OUT.area
    rods = [dict(label=f'T-r{r["k"]}', length=round(r['length'], 1), cut=round(r['length'] - 0.5, 1)) for r in rays]
    rod_g = sum(r['length'] for r in rays) * math.pi / 4 * ROD ** 2 * W.CARBON_DENSITY
    tube_len = tube_x1 + SLEEVE['gap'] + SLEEVE['length'] + HORN['gap'] + HORN['t']   # panel + sleeve + horn
    tube_g = tube_len * math.pi / 4 * (TUBE_OD ** 2 - TUBE_ID ** 2) * W.CARBON_DENSITY
    # membrane spans between adjacent rays (max gap at the aft edge)
    ends = sorted([r['path'][-1] if r['path'][-1][1] > r['path'][0][1] else r['path'][0] for r in rays], key=lambda p: (p[1], p[0]))
    info = {}
    for nm, tm in (('tail_half_R', half), ('tail_half_L', left), ('tail_hub', hb), ('tail_horn', cp)):
        t2 = trimesh.load(f'{HERE}/{nm}.stl')
        dens = W.TPU_DENSITY if 'half' in nm else W.PETG_CF_DENSITY
        info[nm] = dict(watertight=bool(t2.is_watertight), bodies=len(t2.split(only_watertight=False)),
                        bbox=(t2.bounds[1] - t2.bounds[0]).round(1).tolist(), volume_mm3=round(t2.volume, 1),
                        mass_g=round(t2.volume * dens, 2), com=t2.center_mass.round(1).tolist())
    # body-frame assembly (both halves + hub + couplers) for preview / CG
    asm_parts = [to_body(trimesh.load(f'{HERE}/tail_half_R.stl'), 1)]
    hl = to_body(trimesh.load(f'{HERE}/tail_half_R.stl'), 1); hl.vertices[:, 1] *= -1; hl.invert(); asm_parts.append(hl)
    asm_parts.append(trimesh.load(f'{HERE}/tail_hub.stl'))
    asm = trimesh.util.concatenate(asm_parts); asm.export(f'{HERE}/tail_assembly_body_frame.stl')
    gaps = []
    for a, b in zip(rays[:-1], rays[1:]):
        gaps.append(LineString(a['path']).distance(Point(b['path'][-1])) if True else 0)
    cells = OUT.buffer(-RIM_W).difference(unary_union([L.band(r['path'], VEIN_W) for r in rays] + [box(0, -1.5, tube_x1, 1.5)]))
    from shapely import maximum_inscribed_circle
    spans = sorted([2 * maximum_inscribed_circle(c, 0.05).length for c in getattr(cells, 'geoms', [cells])], reverse=True)
    res = dict(planform=dict(CR=CR, CT=CT, S=S, sweep_le=SW, hinge_x=XH, y_cut=YCUT, x_cut=XCUT, gam=GAM,
                             area_half_mm2=round(outline_p.area, 0), outline_cad=np.round(np.asarray(OUT.exterior.coords), 2).tolist()),
               section=dict(pause1=P1Z, pause2=P2Z, vein_top=VTOP, channel=CH_W, vein=VEIN_W, rim=[RIM_W, RIM_H], tube_axis_z=ZC),
               rays=[dict(label=r['label'] if 'label' in r else f'T-r{r["k"]}', length=round(r['length'], 1), cut=round(r['length'] - 0.5, 1),
                          path=np.round(r['path'], 2).tolist()) for r in rays],
               bosses=boss_x, tube=dict(stock='4/2.5 carbon (wing spar stock)', length_mm=round(tube_len, 1), mass_g=round(tube_g, 2)),
               fabric=dict(area_mm2=round(fab_area, 0), mass_g=round(fab_area * 1e-6 * W.FABRIC_GSM, 2)),
               rod_mass_g_per_half=round(rod_g, 2), membrane_max_span_mm=[round(s_, 1) for s_ in spans[:3]],
               parts=info, hub_hinge_x_mm=HX, yr_mm=YR)
    json.dump(res, open(f'{HERE}/tail_parts.json', 'w'), indent=1, default=float)
    print(json.dumps({k: res[k] for k in ('planform', 'tube', 'fabric', 'rod_mass_g_per_half', 'membrane_max_span_mm', 'parts', 'bosses')}, default=float)[:3000])
    print('rays', [(r['k'], round(r['length'], 1)) for r in rays])
