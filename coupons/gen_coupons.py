"""SOPDU wing REV D -- process-validation test coupons (Bambu P1S, < 20 min each).
Rev D (wing integrator) from improve/18_coupons: saddle + gusset bosses (01), D2 bond windows, 02 rims /
0.9 LE strip, collar clamp ladder around the new 0.03 spec (14), and the NEW C6 G1 root-stiffness coupon
(red-team gate G1: 10 g hung 100 mm aft of Y0 on a rod rooted in a bonded window: deflection <= 7.0 mm).
Outputs go to out/coupons/ (stl/, fabric/, png/, coupons.json); scripts live in coupons/.

Read-only use of wingspec.py / parts/panel_lib.py / parts/gen_hardware.py: every dimension below
comes from wingspec (rev C.3 values) and the boss / bore / channel geometry is built with the
panel_lib kernel functions (d_profile, bore_profile, yz_extrude, extrude, band, finalize,
y_channel_start), so a coupon prints exactly like the same feature on a panel.

Coupon frame = wing frame (X span, Y chord aft, Z up, spar axis at Y 0, Z SPAR_Z); every plate is
then translated (never rotated or mirrored, except the PETG-CF collars which get the same
"inboard face down" rotation as out/print/collar_*.stl) so that the coupon AND its fabric sheet
are centred on the 256 mm bed.

Writes into this folder: stl/*.stl (plate-ready), fabric/*.json (fabric sheet outlines, bed frame),
coupons.json (geometry + checks + time estimates), png/*.png (previews).
"""
import sys, os, json, math
sys.path.insert(0, '/home/rscl/sopdu-wing')
sys.path.insert(0, '/home/rscl/sopdu-wing/parts')
import numpy as np
import trimesh
import manifold3d as m3
from shapely.geometry import Polygon, box, Point, LineString, MultiPolygon
from shapely.ops import unary_union
import wingspec as W
import panel_lib as PL

HERE = '/home/rscl/sopdu-wing/out/coupons'
for d in ('stl', 'fabric', 'png'):
    os.makedirs(f'{HERE}/{d}', exist_ok=True)

ZC = W.SPAR_Z                                  # 4.4
P1Z = W.FABRIC_Z                               # 0.4  pause 1 (fabric)
P2Z = W.pause2_z(W.ROD_D)                      # 1.6  pause 2 (rods)
VTOP = W.vein_top_z(W.ROD_D)                   # 2.0  vein top
CW = W.ROD_D + W.CHANNEL_CLEAR                 # 1.2  channel width
VW = CW + 2 * W.CHANNEL_WALL                   # 2.1  vein width
RIMW, RIMH = W.RIM_WIDTH_FREE, W.RIM_HEIGHT    # 0.9 x 0.8 (free edges; rev D joint rims 0.45 do not occur on coupons)
STRIPW = W.LE_STRIP_W_C                        # rev D 0.9
BED, MARGIN = 256.0, W.WRAP_NOTCH_CLEAR * 0 + 10.0   # 10 mm tape margin, as the panel templates
SAMPLE_ROD = 60.0
CH_LEN = SAMPLE_ROD + 0.5                      # panel_lib cut_length = channel length - 0.5
assert (P1Z, P2Z, VTOP, CW, VW) == (0.4, 1.6, 2.0, 1.2, 2.1)

R4, R6 = W.boss_r(400.0), W.boss_r(200.0)      # 3.325 (4 mm tube), 4.325 (6 mm doubler)
B4, B6 = W.sleeve_bore(400.0), W.sleeve_bore(200.0)   # 4.25, 6.25


# ------------------------------------------------------------------ kernel wrappers
def boss(xc, R, bore, foot_h=VTOP, front_h='auto', L=None):
    """rev D panel boss = panel_lib.boss_solid recipe with an explicit size: keyhole profile + aft gusset
    (2.0 doubler / 1.0 tube) + open-top saddle cut at Z SPAR_Z + c (1.2 / 1.0), length 3.5 / 4.0 (01).
    front_h 'auto' = panel_lib.build_panel rule (doubler: 0.8 front foot)."""
    dbl = R > 4.0
    L = L or (W.BOSS_LEN_DBL if dbl else W.BOSS_LEN_TUBE)
    if front_h == 'auto':
        front_h = RIMH if PL.y_channel_start(R, P2Z) > 0 else None
    x0, x1 = xc - L / 2, xc + L / 2
    prof = PL.d_profile(R, foot_h=foot_h, front_h=front_h)
    g = 2.0 if dbl else 1.0
    prof = unary_union([prof, Polygon([(0, 0), (R + g, 0), (R + g, foot_h), (R + g - (ZC - foot_h), ZC), (0, ZC)])])
    prof = prof.difference(PL.bore_profile(bore / 2)).intersection(box(-20, -1, 20, ZC + (1.2 if dbl else 1.0)))
    s = PL.yz_extrude(prof, x0, x1)
    c = PL.yz_extrude(PL.bore_profile(bore / 2), x0 - 0.1, x1 + 0.1)
    return s, c


def window(xr, R, c0):
    """D2 bond window over a straight (chordwise) channel at x = xr: no roof, slot up into the bore."""
    y0 = W.WINDOW_Y0_DBL if R > 4.0 else W.WINDOW_Y0_TUBE
    g = 2.0 if R > 4.0 else 1.0
    return (PL.band([(xr, y0 if R < 4.0 else max(c0, y0)), (xr, R + g + W.WINDOW_AFT)], CW, cap=2), P2Z, ZC + 0.01)


def ring(outline, w=RIMW):
    return outline.difference(outline.buffer(-w, join_style=2))


def build(feats, cuts_extra=(), solids_extra=(), cuts_solid=()):
    """feats: [(shapely, z0, z1)] additive prisms; cuts_extra: [(shapely, z0, z1)] subtractive
    prisms; solids_extra / cuts_solid: manifolds."""
    parts = [PL.extrude(g, z0, z1) for g, z0, z1 in feats] + list(solids_extra)
    s = m3.Manifold.batch_boolean(parts, m3.OpType.Add)
    cuts = [PL.extrude(g, z0, z1) for g, z0, z1 in cuts_extra] + list(cuts_solid)
    if cuts:
        s = s - m3.Manifold.batch_boolean(cuts, m3.OpType.Add)
    return s


def holes(pts, d, z0=-1, z1=10):
    return [m3.Manifold.cylinder(z1 - z0, d / 2, d / 2, 48).translate([x, y, z0]) for x, y in pts]


def dots(cx, cy, n, z0, h=0.4, d=1.6, pitch=3.0, axis='x'):
    """n ID dots (vertical cylinders) on a top face."""
    out = []
    for k in range(n):
        o = (k - (n - 1) / 2) * pitch
        x, y = (cx + o, cy) if axis == 'x' else (cx, cy + o)
        out.append(m3.Manifold.cylinder(h, d / 2, d / 2, 32).translate([x, y, z0]))
    return out


# ------------------------------------------------------------------ coupon 1: channels
def coupon1():
    """3 veins, 22 mm pitch, 1.2 x 1.2 closed channels (floor Z 0.4, pause 2 Z 1.6, roof to 2.0)
    for 60 mm sample rods. Vein A is rooted in a 6 mm-doubler boss (P1/P2 type: channel starts
    aft of the spar axis), veins B and C in 4 mm-tube bosses (P3/P4 type: channel runs under the
    bore). Rim / LE strip / fabric exactly as a panel bay."""
    veins = [(0.0, R6, B6, 'A (6 mm doubler boss, P1/P2 type)'),
             (22.0, R4, B4, 'B (4 mm tube boss, P3/P4 type)'),
             (44.0, R4, B4, 'C (4 mm tube boss, P3/P4 type)')]
    y_le = R4 - 0.8                                     # 2.525: strip fuses with both boss feet
    yc = [(PL.y_channel_start(R, P2Z), PL.y_channel_start(R, P2Z) + CH_LEN) for _, R, _, _ in veins]
    y_rim_in = max(b for _, b in yc) + W.ROD_END_CLEAR
    y_te = y_rim_in + RIMW
    outline = box(-12.0, y_le, 56.0, y_te)
    feats = [(ring(outline), 0, RIMH),
             (box(-12.0, y_le, 56.0, y_le + STRIPW), 0, RIMH)]
    solids, cuts_s, chans, info = [], [], [], []
    for (xr, R, bore, lab), (c0, c1) in zip(veins, yc):
        feats.append((PL.band([(xr, -4.0), (xr, y_te - 0.1)], VW).intersection(outline), 0, VTOP))
        s, c = boss(xr, R, bore)                         # front foot per panel_lib.build_panel rule
        solids.append(s); cuts_s.append(c)
        chans.append((PL.band([(xr, c0), (xr, c1)], CW), P1Z, P2Z))
        chans.append(window(xr, R, c0))
        info.append(dict(vein=lab, x=xr, boss_R=R, bore=bore, channel_y=[round(c0, 3), round(c1, 3)],
                         channel_len=round(c1 - c0, 2), rod_captured_under_boss_mm=round(R - c0, 2),
                         channel_end_to_rim_inner_mm=round(y_rim_in - c1, 2)))
    man = build(feats, chans, solids, cuts_s)
    fabric_tpu = outline
    # panel rule: sheet starts at the fold line (front of the LE strip); forward of it only a 10 mm
    # tape tongue, notched round each boss foot (boss + 1 mm each side) like the C.3 flap
    aft = box(-12.0 - MARGIN, y_le, 56.0 + MARGIN, y_te + MARGIN)
    front = box(-12.0 - MARGIN, y_le - MARGIN, 56.0 + MARGIN, y_le)
    for xr, R_, *_ in veins:
        BL = W.BOSS_LEN_DBL if R_ > 4.0 else W.BOSS_LEN_TUBE
        front = front.difference(box(xr - BL / 2 - W.WRAP_NOTCH_CLEAR, y_le - MARGIN - 1,
                                     xr + BL / 2 + W.WRAP_NOTCH_CLEAR, y_le + 1e-6))
    fabric = unary_union([aft, front]).buffer(1e-4).buffer(-1e-4)
    return dict(name='C1_channels', man=man, fabric=fabric, footprint=fabric_tpu, fold_y=y_le, flap=front,
                pauses=[P1Z, P2Z], material='TPU 95A', info=dict(veins=info, sample_rod_mm=SAMPLE_ROD,
                channel=f'{CW:.2f} wide x {P2Z-P1Z:.2f} deep, roof {VTOP-P2Z:.1f} (2 layers) except over the D2 bond window', vein_w=VW, vein_top=VTOP,
                windows=dict(doubler_y=[W.WINDOW_Y0_DBL, round(R6 + 2.0 + W.WINDOW_AFT, 3)], tube_y=[W.WINDOW_Y0_TUBE, round(R4 + 1.0 + W.WINDOW_AFT, 3)])))


# ------------------------------------------------------------------ coupon 2: peel strips
PEEL_W, PEEL_TAB, PEEL_BOND, PEEL_TAIL = 25.0, 10.0, 40.0, 70.0


def coupon2():
    """Two 25 mm peel strips, the panel rim/LE-strip section: 0.4 base | fabric at Z 0.4 | 0.4 top.
    Strip X 0..50 (10 mm clamp tab + 40 mm test length); the fabric runs on as a 70 mm free tail
    beyond X 50 (nothing printed on it). Strip 1 = 1 ID dot, strip 2 = 2 dots (on the tab)."""
    L = PEEL_TAB + PEEL_BOND
    strips = [box(0, 0, L, PEEL_W), box(0, PEEL_W + 6, L, 2 * PEEL_W + 6)]
    feats = [(s, 0, RIMH) for s in strips]
    idd = dots(PEEL_TAB / 2, PEEL_W / 2, 1, RIMH - 0.01, axis='y') + \
        dots(PEEL_TAB / 2, PEEL_W + 6 + PEEL_W / 2, 2, RIMH - 0.01, pitch=4.0, axis='y')
    man = build(feats, (), idd)
    fp = unary_union(strips)
    fabric = box(-MARGIN, -MARGIN, L + PEEL_TAIL, 2 * PEEL_W + 6 + MARGIN)
    return dict(name='C2_peel', man=man, fabric=fabric, footprint=fp, fold_y=None, pauses=[P1Z],
                material='TPU 95A', info=dict(strip_w=PEEL_W, tab=PEEL_TAB, test_len=PEEL_BOND, tail=PEEL_TAIL,
                                              section='0..0.4 TPU | fabric | 0.4..0.8 TPU (= rim / LE strip)'))


# ------------------------------------------------------------------ coupon 3: bosses / bores
def boss_row(y0, R, bore, xs=(0.0, 22.0, 44.0), stub=16.0):
    """coaxial bosses at 22 mm pitch on one axis, joined by LE strip, vein stubs and a back bar
    (the panel's own load path between bosses)."""
    y_le = R - 0.8
    feats = [(box(xs[0] - 3, y0 + y_le, xs[-1] + 3, y0 + y_le + STRIPW), 0, RIMH),
             (box(xs[0] - 3, y0 + stub, xs[-1] + 3, y0 + stub + RIMW), 0, RIMH)]
    sol, cut = [], []
    for x in xs:
        feats.append((PL.band([(x, y0 + y_le), (x, y0 + stub + RIMW)], VW), 0, VTOP))
        s, c = boss(x, R, bore)
        sol.append(s.translate([0, y0, 0])); cut.append(c.translate([0, y0, 0]))
    return feats, sol, cut


def coupon3(od):
    """Boss/bore coupon for one tube size: 3 spec bosses coaxial at 22 mm pitch (push the tube
    through all three) + 2 single ladder bosses, bore spec -0.10 (1 dot) and +0.10 (3 dots),
    wall kept at BOSS_WALL 1.2. No fabric / no pause (the bore sits 0.9-3.0 mm above the fabric)."""
    R = W.boss_r(400.0) if od == 4.0 else W.boss_r(200.0)
    bspec = W.sleeve_bore(400.0) if od == 4.0 else W.sleeve_bore(200.0)
    feats, sol, cut = boss_row(0.0, R, bspec)
    y0 = 28.0
    lad_info = []
    for x, dd, ndots in ((0.0, -0.10, 1), (22.0, +0.10, 3)):
        bore = bspec + dd
        Rl = bore / 2 + W.BOSS_WALL
        y_le = Rl - 0.8
        s, c = boss(x, Rl, bore)
        sol.append(s.translate([0, y0, 0])); cut.append(c.translate([0, y0, 0]))
        feats.append((PL.band([(x, y0 + y_le), (x, y0 + 14)], VW), 0, VTOP))
        feats.append((box(x - 6, y0 + 14, x + 6, y0 + 20), 0, RIMH))
        sol += dots(x, y0 + 17, ndots, RIMH - 0.01)
        lad_info.append(dict(x=x, tube=od, bore=round(bore, 2), boss_R=round(Rl, 3), dots=ndots))
    man = build(feats, (), sol, cut)
    return dict(name=f'C3_boss_bore_{int(od)}mm', man=man, fabric=None, footprint=None, fold_y=None, pauses=[],
                material='TPU 95A', info=dict(tube=od, spec_bore=bspec, boss_R=R,
                                              row='3 spec bosses coaxial, 22 mm pitch, joined by LE strip + vein stubs + back bar',
                                              ladder=lad_info,
                                              note='no fabric, no pause: the bore is 0.9-3.0 mm above the fabric level'))


# ------------------------------------------------------------------ coupon 4: LE wrap
def coupon4(od):
    """Mini bay with the rev C.3 notched leading-edge wrap flap: two bosses 44 mm apart (longest
    P3 tongue), a collar notch at the outboard end, solid vein stubs, rim; fabric flap
    W.wrap_flap_w(od, y_fold) forward of the fold line (front of the LE strip), notched at every
    boss (boss + 1 mm each side) and at the collar (collar + 1 mm each side)."""
    R = W.boss_r(400.0) if od == 4.0 else W.boss_r(200.0)
    bore = od + 0.25
    y_le = R - 0.8
    X0, X1 = -10.0, 62.0
    bxs = (0.0, 44.0)
    xcol = 58.0
    y_te = 32.0
    outline = box(X0, y_le, X1, y_te)
    feats = [(ring(outline), 0, RIMH), (box(X0, y_le, X1, y_le + STRIPW), 0, RIMH)]
    sol, cut = [], []
    for x in bxs:
        feats.append((PL.band([(x, y_le), (x, y_te - 0.1)], VW), 0, VTOP))
        s, c = boss(x, R, bore)
        sol.append(s); cut.append(c)
    fw = W.wrap_flap_w(od, y_le)
    flap = box(X0, y_le - fw, X1, y_le)
    BL = W.BOSS_LEN_DBL if od > 4.0 else W.BOSS_LEN_TUBE
    notches = [(x - BL / 2 - W.WRAP_NOTCH_CLEAR, x + BL / 2 + W.WRAP_NOTCH_CLEAR, 'boss') for x in bxs]
    notches.append((xcol - W.COLLAR_L / 2 - W.WRAP_NOTCH_CLEAR, xcol + W.COLLAR_L / 2 + W.WRAP_NOTCH_CLEAR, 'collar'))
    for a, b, _ in notches:
        flap = flap.difference(box(a, y_le - fw - 1, b, y_le + 1e-6))
    man = build(feats, (), sol, cut)
    aft = box(X0 - MARGIN, y_le, X1 + MARGIN, y_te + MARGIN)       # tape margin on sides/back only
    fabric = unary_union([aft, flap]).buffer(1e-4).buffer(-1e-4)
    tongues = sorted([(round(p.bounds[0], 2), round(p.bounds[2], 2)) for p in PL.polys(flap)])
    return dict(name=f'C4_wrap_{int(od)}mm', man=man, fabric=fabric, footprint=outline, fold_y=y_le, flap=flap,
                pauses=[P1Z], material='TPU 95A',
                info=dict(spar_od=od, boss_R=R, bore=bore, fold_y=round(y_le, 3), flap_w=round(fw, 2),
                          loop_len=round(fw - W.WRAP_BOND_LAND, 2), bond_land=W.WRAP_BOND_LAND,
                          notches=[[round(a, 2), round(b, 2), k] for a, b, k in notches], tongues_x=tongues,
                          bosses_x=list(bxs), collar_x=xcol))


# ------------------------------------------------------------------ coupon 5: collars + pegs
def coupon5_pads():
    """TPU peg pads = the panels' collar-peg plates: hull of two R1.65 discs round the peg holes
    (holes at the collar's peg offsets, dx 0.882, dy 3.5) extended to the panel's own skewed edge
    (2.2 mm from the hole, 0.3 inside the 2.5 half-overlap), plus a 0.9 edge rim and a handle.
    'O' pads have their edge on -X (outboard panel, bottom of the stack), 'I' pads on +X.
    Hole ladder 1.4 / 1.5 (spec) / 1.6 -> 1 / 2 / 3 dots; plus a second spec pair (4 dots) for the
    6 mm collar. All 0.8 tall with fabric at Z 0.4, like the panels (fabric spans the holes!)."""
    pj = json.load(open('/home/rscl/sopdu-wing/parts/collar_peg_holes.json'))
    hs = pj['collars'][1]['holes']
    rel = [(h['x'] - hs[0]['x'], h['y']) for h in hs]              # (0, 6.0), (0.882, 9.5)
    sk = lambda y: PL.s_edge(y) - PL.s_edge(rel[0][1])             # skew of the joint edge
    sets = [(W.COLLAR_PEG_D - 0.1, 1), (W.COLLAR_PEG_D, 2), (W.COLLAR_PEG_D + 0.1, 3), (W.COLLAR_PEG_D, 4)]
    feats, sol, cut, info = [], [], [], []
    for j, (hd, nd) in enumerate(sets):
        for k, side in enumerate(('O', 'I')):
            ox, oy = j * 34.0 + k * 16.0, 0.0
            sgn = -1 if side == 'O' else +1
            hp = [(ox + x, oy + y) for x, y in rel]
            ex = lambda y: ox + sgn * 2.2 + sk(y)
            plate = unary_union([Point(x, y).buffer(W.PEG_PAD_R, 48) for x, y in hp] +
                                [Point(ex(y), oy + y).buffer(0.45, 16) for _, y in rel]).convex_hull
            rimline = PL.band([(ex(y) + sgn * 0.0, oy + y) for y in np.linspace(2.0, 22.0, 21)], RIMW)
            hx = ex(19.0)
            handle = box(min(hx, hx - sgn * 8.0), oy + 16.0, max(hx, hx - sgn * 8.0), oy + 22.0)
            feats += [(plate, 0, W.PEG_PAD_H), (rimline, 0, RIMH), (handle, 0, RIMH)]
            sol += dots(0.5 * (handle.bounds[0] + handle.bounds[2]), oy + 19.0, nd if nd < 4 else 4, RIMH - 0.01,
                        d=1.2, pitch=1.9)
            cut += holes(hp, hd)
            info.append(dict(piece=f'{side}{j+1}', hole_d=round(hd, 2), dots=nd, side=side,
                             use='6 mm collar (collar_1 type)' if nd == 4 else '4 mm collars (collar_2/3 type)'))
    man = build(feats, (), sol, cut)
    fp = unary_union([f[0] for f in feats])
    fabric = box(*fp.bounds).buffer(MARGIN, join_style=2)
    return dict(name='C5b_peg_pads_TPU', man=man, fabric=fabric, footprint=box(*fp.bounds), fold_y=None,
                pauses=[P1Z], material='TPU 95A', info=dict(pieces=info, hole_offsets=rel))


def coupon5_collars():
    """PETG-CF snap collars from parts/gen_hardware.collar() (read-only import; CLAMP is a module
    global, set per variant): 4 mm-tube collar (collar_2 geometry) at radial interference 0.025 /
    0.075 (spec) / 0.125, and the 6 mm doubler collar_1 at spec. Rotated like out/print/collar_*:
    inboard X face on the bed (proper rotation, not a mirror), pegs horizontal."""
    import cadquery as cq
    import gen_hardware as GH
    spec_clamp = GH.CLAMP
    variants = [(1, 0.0, 'C2-loose'), (1, spec_clamp, 'C2-spec'), (1, 0.075, 'C2-tight (rev C spec)'), (0, spec_clamp, 'C1-spec')]   # rev D spec 0.03 (14)
    meshes, info = [], []
    for k, (i, clamp, lab) in enumerate(variants):
        GH.CLAMP = clamp
        body, RI, RO = GH.collar(i)
        p = f'{HERE}/stl/_tmp_collar.stl'
        cq.exporters.export(body, p, tolerance=0.01, angularTolerance=0.08)
        m = trimesh.load(p)
        x0 = W.COLLAR_X[i] - W.COLLAR_L / 2
        # rotation about Y by -90 deg: (x, y, z) -> (-z, y, x); then x - x0 -> bed Z
        T = np.array([[0, 0, -1, 0], [0, 1, 0, 0], [1, 0, 0, -x0], [0, 0, 0, 1]], float)
        m.apply_transform(T)
        m.apply_translation([k * 13.0 - m.bounds[0][0], -m.bounds[0][1], 0])
        meshes.append(m)
        info.append(dict(slot=k + 1, label=lab, tube=W.spar_od(W.COLLAR_X[i]), clamp_radial=clamp,
                         bore=round(2 * RI, 3), od=round(2 * RO, 3)))
    GH.CLAMP = spec_clamp
    os.remove(f'{HERE}/stl/_tmp_collar.stl')
    tm = trimesh.util.concatenate(meshes)
    return dict(name='C5a_collars_PETGCF', mesh=tm, fabric=None, footprint=None, fold_y=None, pauses=[],
                material='PETG-CF', info=dict(collars=info, order='left to right on the plate (bed +X) = slot 1..4'))


# ------------------------------------------------------------------ coupon 6: G1 root stiffness (rev D, new)
G1_L = 100.0          # load point aft of Y0 (wingspec MEMBRANE_Y0, the strip model's vein root)


def coupon6(od):
    """G1 root-stiffness coupon (red-team gate G1, D2): one rodded panel vein rooted in a rev D saddle boss with
    its bond window, plus a second (dummy) boss 22 mm away on the same axis so the coupon sits on a tube stub;
    LE strip, fabric strip under the vein (pause 1) and the rod at pause 2. Load mark: two 0.8 tall bumps on
    the vein at Y = Y0 + 100 (thread loop for a 10 g weight goes between them). Rod 1.0 cut to the channel - 0.5."""
    dbl = od > 4.0
    R = R6 if dbl else R4
    bore = B6 if dbl else B4
    y_le = R - 0.8
    c0 = PL.y_channel_start(R, P2Z)
    y_load = W.MEMBRANE_Y0 + G1_L
    c1 = y_load + 8.0
    y_end = c1 + W.ROD_END_CLEAR + RIMW
    xs = (0.0, 22.0)
    feats = [(box(-4.0, y_le, 26.0, y_le + STRIPW), 0, RIMH),
             (PL.band([(0.0, -4.0), (0.0, y_end)], VW), 0, VTOP),
             (PL.band([(22.0, -4.0), (22.0, 14.0)], VW), 0, VTOP),
             (box(-1.6, y_end - RIMW, 1.6, y_end), 0, RIMH)]
    sol, cut = [], []
    for x in xs:
        s_, c_ = boss(x, R, bore); sol.append(s_); cut.append(c_)
    for dy in (-2.2, 2.2):        # load-point bumps either side of the thread loop
        feats.append((box(-1.05, y_load + dy - 0.6, 1.05, y_load + dy + 0.6), 0, VTOP + 0.8))
    chans = [(PL.band([(0.0, c0), (0.0, c1)], CW), P1Z, P2Z), window(0.0, R, c0)]
    man = build(feats, chans, sol, cut)
    fabric_tpu = box(-6.0, y_le, 6.0, y_end)
    fabric = box(-6.0 - MARGIN, y_le, 6.0 + MARGIN, y_end + MARGIN)
    EI = 120e3 * math.pi / 64
    k = W.ROOT_K_DBL if dbl else W.ROOT_K_TUBE
    pred = 0.0981 * G1_L ** 3 / (3 * EI) + 0.0981 * G1_L ** 2 / k
    pred_dry = 0.0981 * G1_L ** 3 / (3 * EI) + 0.0981 * G1_L ** 2 / (W.ROOT_K_TPU_ONLY[0 if dbl else 1])
    return dict(name=f'C6_G1_root_{int(od)}mm', man=man, fabric=fabric, footprint=fabric_tpu, fold_y=y_le,
                pauses=[P1Z, P2Z], material='TPU 95A',
                info=dict(tube=od, boss_R=R, bore=bore, channel_y=[round(c0, 3), round(c1, 3)], rod_cut_mm=round(c1 - c0 - 0.5, 1),
                          window_y=[W.WINDOW_Y0_DBL if dbl else W.WINDOW_Y0_TUBE, round(R + (2.0 if dbl else 1.0) + W.WINDOW_AFT, 3)],
                          load_point_y=round(y_load, 2), load_g=10.0, pass_defl_mm=7.0,
                          predicted_defl_mm=dict(bonded_window=round(pred, 2), tpu_only_dry_window=round(pred_dry, 2),
                                                 ideal_clamp=round(0.0981 * G1_L ** 3 / (3 * EI), 2)),
                          stub='tube stub >= 40 mm (6/4 for the 6 mm coupon, 4/2.5 for the 4 mm one), clamped in a vice'))


# ------------------------------------------------------------------ placement + checks
def place(c):
    tm = c['mesh'] if 'mesh' in c else PL.finalize(c['man'])
    ref = c['fabric'] if c['fabric'] is not None else Polygon.from_bounds(*tm.bounds[:, :2].T.ravel()[[0, 2, 1, 3]])
    bx0, by0, bx1, by1 = ref.bounds
    lo, hi = tm.bounds
    bx0, by0 = min(bx0, lo[0]), min(by0, lo[1]); bx1, by1 = max(bx1, hi[0]), max(by1, hi[1])
    dx, dy = BED / 2 - 0.5 * (bx0 + bx1), BED / 2 - 0.5 * (by0 + by1)
    tm.apply_translation([dx, dy, -tm.bounds[0][2]])
    tr = lambda g: None if g is None else __import__('shapely').affinity.translate(g, dx, dy)
    c['tm'] = tm
    c['bed_shift'] = [round(dx, 3), round(dy, 3)]
    for k in ('fabric', 'footprint', 'flap'):
        if c.get(k) is not None:
            c[k] = tr(c[k])
    if c.get('fold_y') is not None:
        c['fold_y_bed'] = c['fold_y'] + dy
    return c


def loops_to_poly(loops):
    """even-odd fill of closed section loops (no rtree needed)."""
    g = Polygon()
    for e in loops:
        p = Polygon(np.asarray(e)[:, :2]).buffer(0)
        g = g.symmetric_difference(p)
    return g.buffer(0)


def slice_stats(tm, layer=0.2):
    zs = np.arange(layer / 2, tm.bounds[1][2], layer)
    secs = tm.section_multiplane(plane_origin=[0, 0, 0], plane_normal=[0, 0, 1], heights=list(zs))
    out = []
    for z, s in zip(zs, secs):
        if s is None:
            out.append((z, None)); continue
        out.append((z, loops_to_poly(s.discrete)))
    return out


def min_feature(g):
    """smallest local width (mm) via erosion test at 0.44 (one 0.45 line)."""
    if g is None or g.is_empty:
        return None
    lost = g.difference(g.buffer(-0.215).buffer(0.215 + 1e-3))
    return round(lost.area, 2)


def time_estimate(tm, mat):
    """Rough per-layer estimate (NOT a sliced time): extruded line length = area / 0.45 per 0.2
    layer; outer perimeter at the outer-wall speed, the rest at inner/infill speed, both capped by
    max volumetric speed; 0.75 efficiency for accel/short moves; 1.5 s layer change + 0.6 s per
    island; Bambu min-layer-time slow-down (8 s TPU / 6 s PETG-CF). Excludes heat-up/homing and pauses."""
    if mat.startswith('TPU'):
        v_out, v_in, v_first, vmax, tmin = 30.0, 40.0, 20.0, 3.5, 8.0
    else:
        v_out, v_in, v_first, vmax, tmin = 60.0, 100.0, 30.0, 12.0, 6.0
    cap = vmax / (0.45 * 0.2)
    t = 0.0
    for i, (z, g) in enumerate(slice_stats(tm)):
        if g is None or g.is_empty:
            continue
        A = g.area
        P = g.length
        L = A / 0.45
        lo_ = min(P, L)
        vo, vi = (v_first, v_first) if i == 0 else (min(v_out, cap), min(v_in, cap))
        tl = (lo_ / vo + (L - lo_) / vi) / 0.75
        n_isl = len(PL.polys(g))
        tl += 1.5 + 0.6 * n_isl
        t += max(tl, tmin)
    return t / 60.0


def check(c):
    tm = c['tm']
    t2 = trimesh.load(c['path'])
    rho = W.TPU_DENSITY if c['material'].startswith('TPU') else W.PETG_CF_DENSITY
    bodies = t2.split(only_watertight=False)
    lo, hi = t2.bounds
    st = slice_stats(t2)
    thin = max([min_feature(g) or 0 for _, g in st])
    r = dict(file=os.path.relpath(c['path'], HERE), material=c['material'], watertight=bool(t2.is_watertight),
             bodies=int(sum(b.volume > 0 for b in bodies)), internal_voids=int(sum(b.volume < 0 for b in bodies)), all_bodies_watertight=all(b.is_watertight for b in bodies),
             winding_consistent=bool(t2.is_winding_consistent),
             bbox_bed=[lo.round(2).tolist(), hi.round(2).tolist()], z_min=round(float(lo[2]), 4),
             size_mm=(hi - lo).round(2).tolist(), volume_mm3=round(t2.volume, 1), mass_g=round(t2.volume * rho, 2),
             first_layer_mm2=round(st[0][1].area, 1) if st[0][1] is not None else 0,
             max_area_below_one_line_mm2=thin,
             pauses_z=c['pauses'], est_print_min=round(time_estimate(t2, c['material']), 1))
    if c['fabric'] is not None:
        fb = c['fabric'].bounds
        r['fabric_sheet_bed'] = [round(v, 1) for v in fb]
        r['fabric_on_bed'] = bool(fb[0] >= 0 and fb[1] >= 0 and fb[2] <= BED and fb[3] <= BED)
        r['fabric_area_mm2'] = round(c['fabric'].area, 0)
    r['on_bed'] = bool(lo[0] >= 0 and lo[1] >= 0 and hi[0] <= BED and hi[1] <= BED)
    return r


def channel_check(c):
    """coupon 1: slot width/walls at Z 1.0, slot closed at Z 1.7 and 1.9, channel lengths."""
    tm = c['tm']; dx, dy = c['bed_shift']
    res = []
    for v in c['info']['veins']:
        x = v['x'] + dx
        y = 0.5 * (v['channel_y'][0] + v['channel_y'][1]) + dy
        row = {}
        for z in (0.5, 1.0, 1.5, 1.7, 1.9):
            s = tm.section(plane_origin=[0, y, z], plane_normal=[0, 0, 1])
            seg = LineString([(x - 3, y), (x + 3, y)])
            polys = loops_to_poly(s.discrete)
            hit = seg.intersection(polys)
            row[f'z{z}'] = [round(gg.length, 3) for gg in (hit.geoms if hasattr(hit, 'geoms') else [hit])]
        res.append(dict(vein=v['vein'][:1], cross_section_solid_runs_mm=row))
    return res


def preview(c, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    tm = c['tm']
    fig = plt.figure(figsize=(11, 4.6))
    ax = fig.add_subplot(1, 2, 1)
    if c.get('fabric') is not None:
        for p in PL.polys(c['fabric']):
            ax.fill(*p.exterior.xy, color='#efe9d8', ec='#a08c5a', lw=0.6)
    if c.get('flap') is not None:
        for p in PL.polys(c['flap']):
            ax.fill(*p.exterior.xy, color='#d8cfb4', ec='k', lw=0.4)
    tri = tm.vertices[tm.faces]
    up = tm.face_normals[:, 2] > 0.5
    tz = tri[up][:, :, 2].mean(1); o = np.argsort(tz)
    pc = PolyCollection(tri[up][o][:, :, :2], array=tz[o], cmap='viridis', edgecolors='none')
    ax.add_collection(pc)
    fig.colorbar(pc, ax=ax, label='top Z (mm)', shrink=0.7)
    if c.get('fold_y_bed') is not None:
        x0, x1 = ax.get_xlim() if False else (c['fabric'].bounds[0], c['fabric'].bounds[2])
        ax.plot([x0, x1], [c['fold_y_bed']] * 2, 'b-.', lw=0.8, label='fold line')
        ax.legend(fontsize=7, loc='upper right')
    b = (c['fabric'] if c.get('fabric') is not None else Polygon.from_bounds(*tm.bounds[:, :2].T.ravel()[[0, 2, 1, 3]])).bounds
    ax.set_xlim(b[0] - 3, b[2] + 3); ax.set_ylim(b[1] - 3, b[3] + 3)
    ax.set_aspect('equal'); ax.set_xlabel('bed X (mm)'); ax.set_ylabel('bed Y (mm), front of printer at bottom')
    ax.set_title(f"{c['name']}: top view on the bed", fontsize=9)
    ax3 = fig.add_subplot(1, 2, 2, projection='3d')
    ax3.add_collection3d(Poly3DCollection(tm.triangles, facecolor='#6f9fc8' if c['material'].startswith('TPU') else '#444',
                                          edgecolor='k', lw=0.02, alpha=1.0))
    lo, hi = tm.bounds; cc = 0.5 * (lo + hi); r = (hi - lo).max() / 2
    ax3.set_xlim(cc[0] - r, cc[0] + r); ax3.set_ylim(cc[1] - r, cc[1] + r); ax3.set_zlim(0, 2 * r * 0.35)
    ax3.set_box_aspect((1, 1, 0.35)); ax3.view_init(32, -62); ax3.set_title('iso', fontsize=9)
    ax3.set_axis_off()
    plt.tight_layout(); fig.savefig(path, dpi=140); plt.close(fig)


if __name__ == '__main__':
    coupons = [coupon1(), coupon2(), coupon3(4.0), coupon3(6.0), coupon4(4.0), coupon4(6.0), coupon5_pads(), coupon5_collars(),
               coupon6(6.0), coupon6(4.0)]
    report = {}
    for c in coupons:
        place(c)
        c['path'] = f"{HERE}/stl/{c['name']}.stl"
        c['tm'].export(c['path'])
        r = check(c)
        r['geometry'] = c['info']
        if c['name'] == 'C1_channels':
            r['channel_sections'] = channel_check(c)
        if c['fabric'] is not None:
            fj = dict(name=c['name'], frame='bed (mm), Y = toward the back of the printer; top view from the front',
                      sheet=[list(map(lambda v: round(v, 3), xy)) for xy in np.asarray(c['fabric'].exterior.coords)],
                      tpu_footprint=None if c['footprint'] is None else
                      [np.round(np.asarray(p.exterior.coords), 3).tolist() for p in PL.polys(c['footprint'])],
                      fold_y=c.get('fold_y_bed'))
            json.dump(fj, open(f"{HERE}/fabric/{c['name']}_fabric.json", 'w'), indent=1)
        preview(c, f"{HERE}/png/{c['name']}.png")
        report[c['name']] = r
        print(c['name'], json.dumps({k: r[k] for k in ('watertight', 'bodies', 'size_mm', 'mass_g', 'est_print_min',
                                                       'max_area_below_one_line_mm2', 'on_bed')}))
    json.dump(report, open(f'{HERE}/coupons.json', 'w'), indent=1)
