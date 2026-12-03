"""
P4 tip panel generator -- SOPDU flapping wing, REV D GULL TIP (lead decision D3).
Global wing frame (X span, Y chord aft, Z up, bed Z=0). All numbers from wingspec (REV D block).

Rev D layout (replaces the rev C slotted fingers, which FE showed hinge on the base-vein torsion:
modes 2.2/3.5/4.9 Hz inside the flapping band -- improve/13_fea):
  * inboard joint skewed parallel to the veins: x = 445 + s(y) (5 mm shingle overlap under P3), as rev C.
  * pointed swept tip inside the rev A..C planform envelope: TE = envelope to X 512, then a Bezier
    arriving at the tip point (590, 40) at 45 deg; outer LE swept 45 deg from the spar end to the tip
    point; tip rounded R 3.
  * EVERY rod rooted in its own spar boss (like P1..P3): v458 (standard 14 deg vein), 3 fan rods rooted at
    equal spacing between 458 and the lead rod and aimed at equal arc-length stations of the TE, and the
    LEAD primary parallel to the swept LE, rooted in the tip boss (= axial stop on the tip plug; the spar
    ends 0.2 beyond it). No fingers, no barbs, no slots.
  * rev D details as P1..P3: saddle bosses + gusset, bond windows, root ramps, 02 rims (joint edge 0.45,
    free edges 0.9), LE strip 0.9 along the spar, lowered vein stubs, LE wrap flap to the spar end,
    collar-3 peg pads in the overlap.
Run: python gen_P4.py -> parts/P4.stl, P4_rods.json, P4_preview.png
"""
import sys, math
sys.path.insert(0, '/home/rscl/sopdu-wing')
sys.path.insert(0, '/home/rscl/sopdu-wing/parts')
import numpy as np
from shapely.geometry import Polygon, Point, box, LineString
from shapely.ops import unary_union
import wingspec as W
import panel_lib as L

NAME = 'P4'
X0, X1 = W.PANELS[NAME]
A, B = W.PANEL_SPAR[NAME]
R = W.boss_r(0.5 * (A + B))
Y_LE = R - 0.8
RIMF = W.RIM_WIDTH_FREE
CLR = L.RIM_W + W.ROD_END_CLEAR             # channel zone: 3 mm clear of a 0.9 rim (as P1..P3)
D = W.ROD_D
VW = D + W.CHANNEL_CLEAR + 2 * W.CHANNEL_WALL
TX, TY = W.GULL_TIP
TAN_LE = math.tan(math.radians(W.GULL_LE_SWEEP))


# ---------------------------------------------------------------- outline
def outline_poly():
    ys = np.linspace(Y_LE, 300.0, 300)
    inb = [(X0 + L.s_edge(y), y) for y in ys]
    band = Polygon(inb + [(700, 300), (700, Y_LE)]).buffer(0)                     # outboard of the joint, aft of the fold line
    xs = np.linspace(X0 - 2, TX, 600)
    te = Polygon([(X0 - 2, Y_LE - 10)] + [(x, W.trailing_edge_y(x)) for x in xs] + [(TX + 5, TY), (TX + 5, Y_LE - 10)]).buffer(0)
    le = Polygon([(W.gull_le_x(Y_LE - 10), Y_LE - 10), (W.gull_le_x(TY + 60), TY + 60), (W.gull_le_x(TY + 60), 400), (300, 400), (300, Y_LE - 10)]).buffer(0)
    o = band.intersection(te).intersection(le).buffer(0)
    # round the tip only (R GULL_TIP_R)
    r = W.GULL_TIP_R
    rounded = o.buffer(-r, join_style=1).buffer(r, join_style=1)
    tipzone = Point(TX, TY).buffer(14.0)
    o = unary_union([o.difference(tipzone), rounded.intersection(tipzone)]).buffer(0)
    if o.geom_type != 'Polygon':
        o = max(o.geoms, key=lambda g: g.area)
    return o


OUTLINE = outline_poly()
TE_LINE = LineString([(x, W.trailing_edge_y(x)) for x in np.linspace(X0 + 30, TX, 500)])     # free TE (for the 0.9 rim)
LE_LINE = LineString([(W.gull_le_x(y), y) for y in np.linspace(Y_LE - 2, TY + 2, 50)])        # free swept LE (0.9 rim)


# ---------------------------------------------------------------- rods
def te_arc():
    """TE polyline from the v458 TE end to the tip point and its cumulative length."""
    y = W.trailing_edge_y(458.0)
    for _ in range(80):
        y = W.trailing_edge_y(float(L.vein_x(458.0, y)))
    x458 = float(L.vein_x(458.0, y))
    xs = np.linspace(x458, TX, 800)
    pts = np.c_[xs, [W.trailing_edge_y(x) for x in xs]]
    s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))]
    return pts, s


def rod_paths():
    """[(label, root_x, path Nx2)] -- straight fan rods, standard v458, lead rod parallel to the LE."""
    out = [('P4-v458', 458.0, L.centerline(458.0))]
    pts, s = te_arc()
    nf = W.GULL_N_FAN
    roots = np.linspace(458.0, W.GULL_LEAD_ROOT, nf + 2)[1:-1]
    for k, xr in enumerate(roots):
        sk = s[-1] * (k + 1) / (nf + 1)
        T = np.array([np.interp(sk, s, pts[:, 0]), np.interp(sk, s, pts[:, 1])])
        P0 = np.array([xr, 0.0]); u = (T - P0) / np.linalg.norm(T - P0)
        path = np.array([P0 + u * t for t in np.linspace(-4.0 / u[1], np.linalg.norm(T - P0) + 20.0, 300)])
        out.append((f'P4-g{k + 1}', float(xr), path))
    u = np.array([1.0, TAN_LE]); u /= np.linalg.norm(u)
    P0 = np.array([W.GULL_LEAD_ROOT, 0.0])
    path = np.array([P0 + u * t for t in np.linspace(-4.0 / u[1], 120.0, 300)])
    out.append(('P4-lead', W.GULL_LEAD_ROOT, path))
    return out


def build():
    spec = L.PanelSpec(NAME)
    spec.outline = OUTLINE
    H = W.RIM_HEIGHT
    free = unary_union([TE_LINE, LE_LINE])
    spec.feats.append((L.rim_split(OUTLINE, free_line=free), H))
    vreg = L.side_region(X0 + W.OVERLAP + W.OVERLAP_VEIN_GAP, True)      # no veins / strip in the overlap
    vclip = OUTLINE.intersection(vreg)
    strip = vreg.intersection(box(X0, Y_LE, B - 0.3, Y_LE + W.LE_STRIP_W_C)).intersection(OUTLINE)
    spec.feats.append((strip, H))
    gz = OUTLINE.buffer(-CLR, join_style=2)
    yc0 = L.y_channel_start(R, spec.pause2)
    spec.notes['channel_start_y_in_boss'] = yc0
    bosses, info = [], []
    for lab, xr, path in rod_paths():
        iv = L.boss_on_path(path, NAME)
        assert iv is not None, (lab, xr)
        body = L.add_vein(spec, path, D, vclip, lab)
        fan = L.path_sweep(path) > W.FAN_SWEEP_MIN
        ys0 = W.FAN_CH_Y0 if fan else yc0
        gzr = gz
        if lab == 'P4-lead':     # runs along the swept LE: side clearance = the 0.9 rim (+0.1); end 3 mm before the TE rim
            gzr = OUTLINE.buffer(-(RIMF + 0.1), join_style=2).difference(TE_LINE.buffer(CLR))
        zone = unary_union([gzr.intersection(body.buffer(1e-3)),
                            body.buffer(1e-3).intersection(box(X0 - 5, Y_LE - 1, X1 + 200, Y_LE + CLR + 2.0)),
                            box(iv[0] + W.CHANNEL_WALL, ys0, iv[1] - W.CHANNEL_WALL, R + 0.2).intersection(L.band(path, 6.0))])
        g = L.add_channel(spec, path, D, zone, lab, 'boss')
        L.add_window(spec, g, iv)
        L.root_ramp(spec, path, iv, vclip)
        L.lower_stub(spec, body, g)
        bosses.append(iv)
        p = np.asarray(g['path'])
        # equivalent standard-grid root (strip model): the 14-deg vein through the rod point at 40 % chord
        y40 = 0.4 * (W.trailing_edge_y(float(np.interp(0.4 * 100, p[:, 1], p[:, 0]))))
        x40 = float(np.interp(y40, p[:, 1], p[:, 0]))
        info.append(dict(label=lab, root_x=round(xr, 2), boss=[round(iv[0], 2), round(iv[1], 2)],
                         end=np.round(p[-1], 1).tolist(), length=round(g['length'], 1),
                         sweep_deg=round(math.degrees(math.atan2(p[-1][0] - p[0][0], p[-1][1] - p[0][1])), 1),
                         equiv_root=round(x40 - float(L.vein_x(0.0, y40)), 1)))
    spec.bosses = L.merge_iv(bosses)
    L.add_peg_pads(spec, NAME)
    spec.fabric = OUTLINE.intersection(box(X0 - 5, Y_LE, X1 + 5, 400))
    spec.wrap = L.wrap_flap(NAME, spec.bosses, Y_LE)
    env_area = sum(W.envelope_te(x) for x in np.arange(445.0, 590.0, 0.5)) * 0.5
    spec.notes.update(gull=dict(tip=W.GULL_TIP, le_sweep_deg=W.GULL_LE_SWEEP, te_x0=W.GULL_TE_X0, spar_x1=W.SPAR_X1,
                                lead_root=W.GULL_LEAD_ROOT, rods=info,
                                outline_area_mm2=round(OUTLINE.area, 0)),
                      rod_d=D, n_cross_veins=0, tip_model='gull')
    spec.R, spec.y_le, spec.vclip, spec.gz = R, Y_LE, vclip, gz
    return spec


if __name__ == '__main__':
    spec = build()
    tm = L.build_panel(spec)
    tm, info = L.write_panel(spec, tm)
    import json
    print('gull', json.dumps(spec.notes['gull']))
    L.preview(spec, tm, f'{L.PARTS}/{NAME}_preview.png',
              f"SOPDU {NAME} rev D gull tip  TPU {info['mass_g']} g  rods {info['n_rods']}  pause {spec.pause1}/{spec.pause2}  (red = rod channels)")
