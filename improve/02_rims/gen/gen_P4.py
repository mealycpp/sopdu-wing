"""
P4 tip panel generator -- SOPDU flapping wing, REV C, slotted primaries ("fingers").
Global wing frame (X span, Y chord aft, Z up, bed Z=0). All numbers from wingspec.

Rev C layout
  * inboard joint skewed parallel to the veins: x = 445 + s(y) (5 mm shingle overlap under P3).
  * BASE VEIN = grid vein 458 (x = 458 + s(y)), rooted on its own keyhole boss; it is the
    hand line. (Rev B's forward-swept hand line 481 -> 465 is impossible with a skewed
    joint: P3 now reaches x = 450 + s(y) ~ 491 at the TE.)
  * 13 mm mini-bay between the joint and the base vein (rim only, no cross-veins).
  * 5 slotted fingers rooted along the base vein (root edge on the base-vein centerline),
    tips unchanged from rev B; each rachis has an enclosed channel that opens into the base
    channel, so every finger rod butts against the base rod (finger rod -> base rod -> boss).
  * rev C.1: all rods 1.0 -> channel 1.2 x 1.2 (rev C.2 clearance), pause 2 Z 1.6, vein top 2.0; finger rods cover only
    the inboard W.FINGER_ROD_FRAC (70 %) of each rachis, the rachis tip is TPU-only.
    0.9 x 0.8 rims, 2 barb pairs
    per finger (0.8 x 0.8), LE strip to the tip boss.
  * bosses: base-vein root boss, 1 support boss (grid 502) where finger 0 rides on the LE strip along the
    spar, tip end boss (axial stop on the spar tip plug). Collar-3 peg pads in the overlap.
Run: python gen_P4.py -> parts/P4.stl, P4_rods.json, P4_preview.png
"""
import sys, math
sys.path.insert(0, '/home/rscl/sopdu-wing')
sys.path.insert(0, '/home/rscl/sopdu-wing/improve/02_rims/gen')
import numpy as np
from shapely.geometry import Polygon, Point, box
from shapely.ops import unary_union
from scipy.optimize import brentq
import wingspec as W
import panel_lib_r as L
import overrides_02 as O

NAME = 'P4'
X0, X1 = W.PANELS[NAME]
A, B = W.PANEL_SPAR[NAME]
R = W.boss_r(0.5 * (A + B))
Y_LE = R - 0.8
te = W.trailing_edge_y
RIM = L.RIM_W
CLR = RIM + W.ROD_END_CLEAR
D = W.P4_ROD_D
VW = D + W.CHANNEL_CLEAR + 2 * W.CHANNEL_WALL     # 2.1 (rev C.2)
XB = W.P4_BASE_ROOT
bx = lambda y: XB + L.s_edge(y)
Y_B = brentq(lambda y: y - te(bx(y)), 50, 250)  # base vein meets the smooth TE

# ---------------------------------------------------------------- fingers (tips as rev B)
N = W.N_PRIMARIES
ROOT_W = 22.0
Y_ATTACH = 3.0
gap_root = (Y_B - Y_ATTACH - N * ROOT_W) / (N - 1)
root_y = [Y_ATTACH + ROOT_W / 2 + i * (ROOT_W + gap_root) for i in range(N)]
TIP_EXT = [(590.0, 15.0), (588.0, 41.0), (579.0, 64.5), (564.0, 88.0), (542.0, 115.0)]
TIP_W = [12.0, 12.0, 11.0, 10.0, 9.0]
ROOT_INSET = 4.0
TE_REG = Polygon([(X0 - 20, Y_LE), (X1 + 20, Y_LE)] +
                 [(x, te(x)) for x in np.linspace(X1 + 20, X0 - 20, 400)]).buffer(0)
BASE_SIDE = L.side_region(XB, True)


def finger_outline(i, n=24):
    ry = root_y[i]
    Rt = np.array([bx(ry), ry])                       # rachis root on the base centerline
    E = np.array(TIP_EXT[i])
    Lf = np.linalg.norm(E - Rt)
    u = (E - Rt) / Lf
    v = np.array([-u[1], u[0]])
    s_tip0 = 0.80
    R0 = Rt - u * ROOT_INSET                           # finger body starts inboard, cut on the base line

    def hw(s):
        if s <= 0.5:
            return ROOT_W / 2
        if s <= s_tip0:
            return ROOT_W / 2 + (TIP_W[i] / 2 - ROOT_W / 2) * (s - 0.5) / (s_tip0 - 0.5)
        f = (s - s_tip0) / (1 - s_tip0)
        return TIP_W[i] / 2 * math.sqrt(max(0.0, 1 - f))
    Lt = np.linalg.norm(E - R0)
    ss = np.concatenate([np.linspace(0, s_tip0, 18), np.linspace(s_tip0, 1, n)[1:]])
    left = [R0 + u * Lt * s + v * hw(s) for s in ss]
    right = [R0 + u * Lt * s - v * hw(s) for s in ss]
    poly = Polygon(left + right[::-1]).buffer(0)
    poly = poly.intersection(TE_REG).intersection(BASE_SIDE).buffer(0)
    return poly, Rt, E, u, v, Lf


fingers = [finger_outline(i) for i in range(N)]
finger_polys = [f[0] for f in fingers]

ys = np.linspace(Y_LE, 300, 200)
minibay = Polygon([(X0 + L.s_edge(y), y) for y in ys] + [(bx(y), y) for y in ys[::-1]]).buffer(0).intersection(TE_REG)
base_path = L.centerline(XB)
base_body = L.band(base_path, VW).intersection(TE_REG)
strip = L.side_region(X0 + W.OVERLAP + W.OVERLAP_VEIN_GAP, True).intersection(
    box(X0, Y_LE, B - 0.3, Y_LE + W.LE_STRIP_W_C))   # 02_rims: P4 strip KEPT 2.0 (finger 0 LE rides on it, X 458..520)      # end 0.3 short of the tip boss face
outline = unary_union([minibay, base_body, strip] + finger_polys).buffer(0)


def rim_of(poly, w=None):
    # 02_rims: every P4 rim edge except the mini-bay's joint edge is a free aero edge (fingers, TE)
    w = O.V['rim_free'] if w is None else w
    return poly.difference(poly.buffer(-w, join_style=2))


def minibay_rim():
    # joint edge (in the shingle overlap) + LE side at rim_joint, the TE side at rim_free
    return L.rim_split(minibay, te_fn=te)


def build():
    spec = L.PanelSpec(NAME)
    spec.outline = outline
    H = W.RIM_HEIGHT
    # bosses: base root + finger-0 support + tip end boss
    iv = [L.rooted_boss(XB, NAME)] + [L.rooted_boss(r, NAME) for r in W.P4_SUPPORT_BOSS_ROOTS]
    iv.append((B - W.END_BOSS_LEN, B))
    spec.bosses = L.merge_iv(iv)
    spec.feats.append((minibay_rim(), H))
    spec.feats.append((strip, H))
    # --- base vein (hand line), channel from inside its root boss to 3 mm before the TE rim
    yc0 = L.y_channel_start(R, spec.pause2)
    spec.notes['channel_start_y_in_boss'] = yc0
    bb = base_body.intersection(box(X0 - 5, Y_LE, X1 + 5, 400))
    spec.feats.append((bb, spec.vtop))
    b0 = spec.bosses[0]
    # rev C.2: the LE band (Y_LE .. Y_LE + CLR + 2) is part of the zone, as on P1-P3, so the base channel
    # runs continuously from inside its root boss (rod root under the spar) instead of stopping 3 mm aft of it
    zone_b = unary_union([base_body.buffer(1e-3).intersection(TE_REG.buffer(-CLR)).intersection(box(X0, Y_LE - 1, X1, 400)),
                          base_body.buffer(1e-3).intersection(box(X0, Y_LE - 1, X1, Y_LE + CLR + 2.0)),
                          box(b0[0] + W.CHANNEL_WALL, yc0, b0[1] - W.CHANNEL_WALL, R + 0.2)])
    gb = L.add_channel(spec, base_path, D, zone_b, 'P4-base', 'boss')
    L.lower_stub(spec, bb, gb)     # 02_rims (fingers' TPU tails are structural: never lowered)
    # --- fingers: rim, rachis with channel opening into the base channel, barbs
    BARB_ANG = 32.0
    for i, (poly, Rt, E, u, v, Lf) in enumerate(fingers):
        spec.feats.append((rim_of(poly), H))
        p_end = Rt + u * Lf * 0.97
        path = np.array([Rt + (p_end - Rt) * t for t in np.linspace(0, 1, 100)])
        body = L.band(path, VW).intersection(unary_union([poly, base_body]))
        spec.feats.append((body, spec.vtop))
        near_root = body.intersection(L.side_region(XB + 8.0, False))
        zone = unary_union([poly.buffer(-CLR, join_style=2), near_root, base_body]).intersection(body.buffer(1e-3))
        g = L.add_channel(spec, path, D, zone, f'P4-finger{i}', 'finger')
        if g is not None:      # rev C.1: rod only over the inboard FINGER_ROD_FRAC of the rachis
            run = g['path']
            seg = np.r_[0, np.cumsum(np.linalg.norm(np.diff(run, axis=0), axis=1))]
            Lr = min(W.FINGER_ROD_FRAC * Lf, seg[-1])
            ss = np.linspace(0, Lr, max(2, int(Lr / 2) + 1))
            run = np.c_[np.interp(ss, seg, run[:, 0]), np.interp(ss, seg, run[:, 1])]
            g.update(path=run, length=float(Lr), poly=L.band(run, D + W.CHANNEL_CLEAR))
        inner = poly.buffer(-RIM / 2)
        for s in (W.P4_BARB_S if O.V['barbs'] else ()):
            base = Rt + u * Lf * s
            for sgn in (+1, -1):
                dirv = u * math.cos(math.radians(BARB_ANG)) + sgn * v * math.sin(math.radians(BARB_ANG))
                gbarb = L.band([base, base + dirv * 40], W.CROSS_VEIN_WIDTH).intersection(inner)
                spec.feats.append((gbarb, W.CROSS_VEIN_HEIGHT))
    L.add_peg_pads(spec, NAME)
    spec.fabric = unary_union([minibay, base_body, strip] + finger_polys).intersection(box(X0 - 5, Y_LE, X1 + 5, 400))
    spec.wrap = L.wrap_flap(NAME, spec.bosses, Y_LE)       # rev C.3 leading-edge wrap flap
    gaps = [finger_polys[k].distance(finger_polys[k + 1]) for k in range(N - 1)]
    spec.notes.update(min_slot_mm=[round(g_, 2) for g_ in gaps], base_root=XB, base_te=(round(bx(Y_B), 1), round(Y_B, 1)),
                      finger_root_y=[round(y, 1) for y in root_y], rod_d=D, n_cross_veins=0,
                      finger_len=[round(float(f[5]), 1) for f in fingers],
                      finger_root_x=[round(float(f[1][0]), 1) for f in fingers],
                      finger_tip_x=[round(float(f[2][0]), 1) for f in fingers],
                      finger_rod_frac=W.FINGER_ROD_FRAC)
    return spec


if __name__ == '__main__':
    spec = build()
    tm = L.build_panel(spec)
    tm, info = L.write_panel(spec, tm)
    print('notes', spec.notes)
    L.preview(spec, tm, f'{L.PARTS}/{NAME}_preview.png',
              f"SOPDU {NAME} rev C  TPU {info['mass_g']} g  rods {info['n_rods']}  pause {spec.pause1}/{spec.pause2}  (red = rod channels)")
