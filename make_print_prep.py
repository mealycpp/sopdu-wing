"""Print-prep for SOPDU wing: fabric templates (PDF+SVG) and plate-ready STLs.
Run: python make_print_prep.py   (uses parts/P*.stl if present, else spec planform)
"""
import sys, os, json
sys.path.insert(0, '/home/rscl/sopdu-wing')
import numpy as np
import wingspec as W
import trimesh
from shapely.geometry import Polygon, MultiPolygon, box
from shapely.ops import unary_union
from shapely import affinity
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

PARTS = '/home/rscl/sopdu-wing/parts'
OUT = W.OUT
os.makedirs(OUT, exist_ok=True)
MARGIN = 10.0
BED = 256.0
SLEEVE_R = W.SLEEVE_BORE / 2 + W.SLEEVE_WALL
report = {}


# ---------------- footprints ----------------
def stl_footprint(mesh):
    try:
        from trimesh.path.polygons import projected
        fp = projected(mesh, normal=[0, 0, 1], ignore_sign=True, rpad=1e-4, apad=1e-4)
        if fp is not None and not fp.is_empty:
            return fp
    except Exception as e:
        print('projected() failed, falling back to triangle union:', e)
    tris = mesh.triangles[:, :, :2]
    polys = []
    for t in tris:
        p = Polygon(t)
        if p.area > 1e-6:
            polys.append(p)
    return unary_union(polys).buffer(0.01).buffer(-0.01)


def fill_holes(g):
    gs = g.geoms if isinstance(g, MultiPolygon) else [g]
    return unary_union([Polygon(p.exterior) for p in gs if p.area > 1.0])


def spec_footprint(name):
    x0, x1 = W.PANELS[name]
    xs = np.linspace(x0, x1, 60)
    y_le = -SLEEVE_R
    pts = [(x, W.trailing_edge_y(x)) for x in xs]
    poly = Polygon([(x0, y_le), (x1, y_le)] + pts[::-1])
    if name == 'P4':
        # approximate slotted primaries: 4 slots between 5 fingers beyond X=470
        n = W.N_PRIMARIES
        slot_w = 4.0
        xa = 470.0
        sweep = np.tan(np.radians(25))
        cuts = []
        c0 = W.chord(xa)
        for i in range(1, n):
            yc = W.MEMBRANE_Y0 + c0 * i / n
            # slot runs from x=xa outboard, swept aft
            L = x1 - xa + 20
            line = [(xa, yc), (xa + L, yc + L * sweep)]
            from shapely.geometry import LineString
            cuts.append(LineString(line).buffer(slot_w / 2, cap_style=1))
        poly = poly.difference(unary_union(cuts))
    return poly


def largest_or_all(g):
    return g


WRAP = {n: json.load(open(os.path.join(PARTS, f'{n}_rods.json')))['wrap'] for n in W.PANELS
        if os.path.exists(os.path.join(PARTS, f'{n}_rods.json'))}


def fabric_y_range(name, ymax):
    """rev C.3: fabric sheet front = wrap-flap edge (no margin in front of it), back = TE + MARGIN"""
    w = WRAP[name]
    return w['y_fold'] - w['flap_w'], ymax + MARGIN


footprints, meshes, src = {}, {}, {}
for name in W.PANELS:
    f = os.path.join(PARTS, f'{name}.stl')
    if os.path.exists(f):
        m = trimesh.load(f, force='mesh')
        meshes[name] = m
        raw = stl_footprint(m)
        report.setdefault(name, {})['tpu_area_mm2'] = round(raw.area, 0)
        footprints[name] = fill_holes(raw)
        src[name] = 'STL'
    else:
        footprints[name] = spec_footprint(name)
        src[name] = 'SPEC (STL missing)'

# ---------------- plate STLs ----------------
for name, m in meshes.items():
    b = m.bounds
    fp = footprints[name]
    minx, miny, maxx, maxy = fp.bounds
    fy0, fy1 = fabric_y_range(name, maxy)
    # rev C.3: centre the whole FABRIC SHEET (wrap flap in front, tape margin behind) on the bed
    cx, cy = (minx + maxx) / 2, (fy0 + fy1) / 2
    mm = m.copy()
    mm.apply_translation([BED / 2 - cx, BED / 2 - cy, -b[0][2]])
    nb = mm.bounds
    fits = (nb[0][0] >= 0 and nb[0][1] >= 0 and nb[1][0] <= BED and nb[1][1] <= BED)
    in240 = (maxx - minx) <= 240 and (maxy - miny) <= 240
    mm.export(os.path.join(OUT, f'plate_{name}.stl'))
    report[name] = dict(
        size_xyz=[round(v, 2) for v in (nb[1] - nb[0])],
        fits_256=bool(fits), within_240=bool(in240),
        fabric_sheet_y_mm=round(fy1 - fy0, 1), fabric_sheet_on_bed=bool(fy1 - fy0 <= BED - 4.0),
        watertight=bool(m.is_watertight), translation=[round(BED/2-cx, 2), round(BED/2-cy, 2), round(-b[0][2], 3)],
        zmin_orig=round(float(b[0][2]), 3))


# ---------------- templates ----------------
def rings(g):
    gs = g.geoms if isinstance(g, MultiPolygon) else [g]
    for p in gs:
        yield list(p.exterior.coords), True
        for r in p.interiors:
            yield list(r.coords), False


cut = {n: footprints[n].buffer(MARGIN, join_style=1) for n in footprints}
# P4: finger slots cut out. Fingers = components of the footprint outboard of
# the finger roots. Remove (a) the real gaps between fingers and (b) the part of
# the tape margin that lies between two neighbouring fingers, so every slot
# opens to the outside edge; each finger keeps its margin around its tip.
p4 = footprints['P4']
fingers = []
HAS_FINGERS = getattr(W, 'N_PRIMARIES', 0) > 0      # rev D gull tip: no fingers, no slots
# rev C: the fingers root on the skewed base vein x = P4_BASE_ROOT + s(y) (s = joint_edge_x(0, y)).
# Fingers = components of the footprint outboard of the base-vein body edge.
def skew_side(xp, y0=-20.0, y1=320.0, n=170, far=400.0):
    ys = np.linspace(y0, y1, n)
    return Polygon([(W.joint_edge_x(xp, y), y) for y in ys] + [(xp + far, y1), (xp + far, y0)]).buffer(0)
BASE_SIDE = skew_side(W.P4_BASE_ROOT + (W.P4_ROD_D + W.CHANNEL_CLEAR + 2 * W.CHANNEL_WALL) / 2 + 0.05)
f_ = p4.intersection(BASE_SIDE)
gs = [g for g in getattr(f_, 'geoms', [f_]) if g.area > 50]
if HAS_FINGERS and len(gs) >= W.N_PRIMARIES:
    fingers = gs
report.setdefault('P4', {})['fingers_found'] = len(fingers)
if len(fingers) >= 2:
    fingers.sort(key=lambda g: g.centroid.y)
    zone = []
    for i in range(len(fingers) - 1):
        zone.append(fingers[i].buffer(MARGIN).intersection(fingers[i + 1].buffer(MARGIN)))
        # the gap itself (closing of the pair minus the fingers)
        pair = unary_union([fingers[i], fingers[i + 1]])
        zone.append(pair.buffer(MARGIN).buffer(-MARGIN).difference(pair))
    zone = unary_union(zone).difference(p4.buffer(0.5, join_style=1))
    zone = zone.intersection(BASE_SIDE)
    cut['P4'] = cut['P4'].difference(zone)
    if isinstance(cut['P4'], MultiPolygon):
        cut['P4'] = max(cut['P4'].geoms, key=lambda g: g.area)
    # rev C.2: drop slivers (< 20 mm^2) left between the boss margins at the LE; keep the slot windows.
    cut['P4'] = Polygon(cut['P4'].exterior, [r for r in cut['P4'].interiors if Polygon(r).area >= 20.0])
    # The slots are closed WINDOWS: the 10 mm tape margin still joins the finger tips, so the sheet
    # stays one piece and can be tensioned; the bridges are cut away in the post-print trim.
    report['P4']['slot_windows'] = len(cut['P4'].interiors)
    report['P4']['n_slots_cut'] = len(fingers) - 1
    # every slot must reach the base-vein body edge (fabric slit to the base vein after printing)
    report['P4']['slot_root_gap_to_base_mm'] = [round(float(unary_union([fingers[i], fingers[i + 1]]).buffer(MARGIN).buffer(-MARGIN)
                                                     .difference(unary_union([fingers[i], fingers[i + 1]])).distance(
                                                     p4.difference(BASE_SIDE))), 2) for i in range(len(fingers) - 1)]


# rev C.3: leading-edge wrap flap. Aft of the fold line (front of the TPU LE strip) the sheet keeps
# its 10 mm tape margin; in front of it the sheet is the notched wrap flap only (NOT trimmed).
for n in list(cut):
    w = WRAP[n]
    yf = w['y_fold']
    aft = cut[n].intersection(box(-1e3, yf, 1e3, 1e3))
    flap = unary_union([Polygon(q) for q in w['segments']])
    c = unary_union([aft, flap]).buffer(0)
    if isinstance(c, MultiPolygon):
        c = max(c.geoms, key=lambda g: g.area)
    cut[n] = c
    report.setdefault(n, {})['wrap_flap'] = dict(flap_w=w['flap_w'], loop_len=w['loop_len'], spar_od=w['spar_od'],
                                                 notches=len(w['notches']), area_mm2=w['area_mm2'])


# rev D (20 #12 / D9): EXPLICIT LEFT-WING templates = the right-wing sheets mirrored in X (no "flip it over")
def _mx(g):
    return affinity.scale(g, xfact=-1, yfact=1, origin=(0, 0))
for n in list(W.PANELS):
    cut[n + '_L'] = _mx(cut[n]); footprints[n + '_L'] = _mx(footprints[n]); src[n + '_L'] = src[n]
    w = dict(WRAP[n]); w['segments'] = [[(-x, y) for x, y in seg] for seg in WRAP[n]['segments']]
    WRAP[n + '_L'] = w
SIDES = [(n, 'R') for n in W.PANELS] + [(n + '_L', 'L') for n in W.PANELS]

TILE_OV = 20.0     # rev C: panels wider than the page are split into sheets with a 20 mm glue overlap


def _split(lo, hi, usable):
    L = hi - lo
    if L <= usable:
        return [(lo, hi)]
    n = int(np.ceil((L - TILE_OV) / (usable - TILE_OV)))
    step = (L - TILE_OV) / n
    return [(lo + i * step, lo + i * step + step + TILE_OV) for i in range(n)]


def tiles_for(name, w, hmax):
    """Sheet windows (wing frame) for one panel. Rev C.3: split in X and, if the sheet (now with the
    LE wrap flap) is taller than the page, also in Y; neighbouring sheets overlap by TILE_OV with
    registration crosses at fixed wing-frame points. Returns (x0, x1, y0, y1, col, row, ncol, nrow)."""
    minx, miny, maxx, maxy = cut[name].bounds
    xs = [(minx, maxx)] if (maxx - minx) + 10 <= w else _split(minx, maxx, w - 30.0)
    ys = _split(miny, maxy, hmax)
    return [(x0, x1, y0, y1, i, j, len(xs), len(ys)) for j, (y0, y1) in enumerate(ys) for i, (x0, x1) in enumerate(xs)]


def draw_panel(ax, name, ox, oy, win):
    """Draw the windowed panel in mm so the window's lower-left sits at (ox, oy)."""
    c = cut[name]
    f = footprints[name]
    minx, miny, maxx, maxy = c.bounds
    wx0, wx1, wy0, wy1 = win
    clip = box(wx0, wy0, wx1, wy1)

    def tf(pts):
        a = np.array(pts)
        # rev C.2: true top view of the bed (seen from the front of the printer): wing-frame +Y (aft)
        # points to the back of the bed = UP the page, so the leading edge is at the BOTTOM, root LEFT.
        return a[:, 0] - wx0 + ox, (a[:, 1] - wy0) + oy
    for pts, _ in rings(c.intersection(clip)):
        x, y = tf(pts); ax.plot(x, y, 'k-', lw=0.8)
    for pts, _ in rings(f.intersection(clip)):
        x, y = tf(pts); ax.plot(x, y, color='0.35', lw=0.5, ls=(0, (3, 2)))
    # rev C.3: wrap flap: fold line (front of the LE strip) and the start of the bond land
    w = WRAP[name]
    for seg in w['segments']:
        for yy, sty, col in ((w['y_fold'], (0, (6, 2, 1, 2)), 'tab:blue'), (w['y_fold'] - w['loop_len'], (0, (1, 1.5)), 'tab:red')):
            ln = Polygon(seg).intersection(box(-1e3, yy - 1e-3, 1e3, yy + 1e-3)).intersection(clip)
            if ln.is_empty:
                continue
            x0_, _, x1_, _ = ln.bounds
            xx, ys = tf([(x0_, yy), (x1_, yy)]); ax.plot(xx, ys, color=col, lw=0.6, ls=sty)
    # overlap bands (dash-dot) and registration crosses at fixed wing-frame points
    for xe in (wx0, wx1):
        if minx + 1 < xe < maxx - 1:
            xx, yy = tf([(xe, wy0), (xe, wy1)]); ax.plot(xx, yy, color='0.5', lw=0.4, ls='-.')
    for ye in (wy0, wy1):
        if miny + 1 < ye < maxy - 1:
            xx, yy = tf([(wx0, ye), (wx1, ye)]); ax.plot(xx, yy, color='0.5', lw=0.4, ls='-.')
    crosses = []
    # crosses only in the overlap bands of real sheet splits (centre of each 20 mm band)
    for edge, xe in ((wx0, wx0 + TILE_OV / 2), (wx1, wx1 - TILE_OV / 2)):
        if minx + 1 < edge < maxx - 1:
            crosses += [(xe, yc) for yc in np.linspace(wy0 + 15, wy1 - 15, 4)]
    for edge, ye in ((wy0, wy0 + TILE_OV / 2), (wy1, wy1 - TILE_OV / 2)):
        if miny + 1 < edge < maxy - 1:
            crosses += [(xc, ye) for xc in np.linspace(wx0 + 15, wx1 - 15, 4)]
    for (xc, yc) in crosses:
        (px,), (py,) = tf([(xc, yc)])
        ax.plot([px - 3, px + 3], [py, py], 'k-', lw=0.5)
        ax.plot([px, px], [py - 3, py + 3], 'k-', lw=0.5)
        ax.add_patch(plt.Circle((px, py), 1.5, fill=False, lw=0.4))
    return tf


A4 = (210.0, 297.0)
LETTER = (215.9, 279.4)
PAGE = A4


def page_geom(PAGE, oy):
    w, h = PAGE
    hdr = 12.0 if h > 290 else 7.0
    return hdr, h - hdr - 14 - 6 - oy          # usable template height


def page_fig(name, PAGE, oy, tile):
    w, h = PAGE
    hdr, hmax = page_geom(PAGE, oy)
    wx0, wx1, wy0, wy1, col, row, ncol, nrow = tile
    nsheets = ncol * nrow
    sheet = row * ncol + col
    fig = plt.figure(figsize=(w / 25.4, h / 25.4))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, w); ax.set_ylim(0, h); ax.set_aspect('equal'); ax.axis('off')
    cw, ch = wx1 - wx0, wy1 - wy0
    ox = (w - cw) / 2
    draw_panel(ax, name, ox, oy, (wx0, wx1, wy0, wy1))
    left = name.endswith('_L'); pn = name.replace('_L', '')
    rs, ts = ('tip side', 'root side') if left else ('root side', 'tip side')
    sh = '' if nsheets == 1 else f'  SHEET {sheet + 1}/{nsheets} ({"front" if row == 0 else "back"}{"" if ncol == 1 else (", " + (rs if col == 0 else ts))})'
    ax.text(w / 2, h - hdr, f'SOPDU wing  |  FABRIC TEMPLATE  {pn} {"LEFT" if left else "RIGHT"}{sh}  ({"LEFT" if left else "right"} wing, rev {W.REV})',
            ha='center', va='top', fontsize=9.5, weight='bold', color=('tab:red' if left else 'k'))
    ax.text(w / 2, h - hdr - 5, f'Print at 100% / "Actual size". Solid = CUT line (+{MARGIN:.0f} mm tape margin aft; the front comb is the LE WRAP FLAP, '
            'do NOT trim it). Dashed = TPU print footprint.', ha='center', va='top', fontsize=6.0)
    ax.text(w / 2, h - hdr - 9, 'Seen from above, standing at the FRONT of the printer, exactly as the part sits on the bed: '
            f'leading edge (spar) at the BOTTOM, root at {"RIGHT" if left else "LEFT"}. Use the {"LEFT" if left else "RIGHT"} print file ({pn}_{"L" if left else "R"}).', ha='center', va='top', fontsize=6.0)
    sub = f'Outline source: {src[name]}'
    if nsheets > 1:
        sub += f'.  Overlap the sheets {TILE_OV:.0f} mm on the dash-dot bands so the crosses coincide, tape, then cut.'
    ax.text(w / 2, h - hdr - 12.5, sub, ha='center', va='top', fontsize=6, color='0.4')
    if col == 0:
        ax.text(ox - 2, oy + ch / 2, 'TIP' if left else 'ROOT', rotation=90, ha='right', va='center', fontsize=7)
    if col == ncol - 1:
        ax.text(ox + cw + 2, oy + ch / 2, 'ROOT' if left else 'TIP', rotation=-90, ha='left', va='center', fontsize=7)
    if row == 0:
        ax.text(ox + cw / 2, oy + WRAP[name]['flap_w'] + 3, 'LEADING EDGE / SPAR (front of the bed)', ha='center', va='bottom', fontsize=7)
        ax.text(w / 2, oy - 1.5, (f"Front comb = LE WRAP FLAP ({WRAP[name]['flap_w']:.1f} mm, notched at bosses/collars): do NOT trim. "
                "Blue dash-dot = FOLD LINE at the spar (front of the LE strip). Red dotted = start of the 6 mm bond land."),
                ha='center', va='top', fontsize=5.0, color='tab:blue')
    big = f'{pn} {"L" if left else "R"}'
    ax.text(ox + cw / 2, oy + ch / 2, big if nsheets == 1 else f'{big}-{sheet + 1}', ha='center', va='center',
            fontsize=40, color=('#f2c4c4' if left else '0.85'), weight='bold')
    # 100 mm scale bar
    sx, sy = 20, max(6.0, oy - 12)
    ax.plot([sx, sx + 100], [sy, sy], 'k-', lw=1.2)
    for t in range(0, 101, 10):
        ax.plot([sx + t, sx + t], [sy, sy + (3 if t % 50 else 5)], 'k-', lw=0.6)
    ax.text(sx + 102, sy, '100 mm (verify with a ruler)', ha='left', va='center', fontsize=6)
    vx = w - 15
    ax.plot([vx, vx], [sy, sy + 50], 'k-', lw=1.2)
    ax.text(vx - 2, sy + 25, '50 mm', rotation=90, ha='right', va='center', fontsize=6)
    for (cx_, cy_) in [(8, 8), (w - 8, 8), (8, h - 8), (w - 8, h - 8)]:
        ax.plot([cx_ - 4, cx_ + 4], [cy_, cy_], 'k-', lw=0.4)
        ax.plot([cx_, cx_], [cy_ - 4, cy_ + 4], 'k-', lw=0.4)
    full = cut[name].bounds
    report.setdefault(name, {})['template_mm'] = [round(full[2] - full[0], 1), round(full[3] - full[1], 1)]
    key = f'{w:.0f}x{h:.0f}' + ('' if nsheets == 1 else f'_sheet{sheet + 1}')
    report[name].setdefault('page_ok', {})[key] = bool(ch <= hmax + 1e-6 and cw + 10 <= w)
    return fig


for fn, pg, oy in [('fabric_templates.pdf', A4, 18.0), ('fabric_templates_letter.pdf', LETTER, 16.0)]:
    with PdfPages(os.path.join(OUT, fn)) as pdf:
        for name, _side in SIDES:
            for tile in tiles_for(name, pg[0], page_geom(pg, oy)[1]):
                fig = page_fig(name, pg, oy, tile)
                pdf.savefig(fig)
                plt.close(fig)


# ---------------- SVG (1:1 mm, all panels on one sheet) ----------------
def svg_path(g, tfm):
    d = []
    for pts, _ in rings(g):
        q = [tfm(x, y) for x, y in pts]
        d.append('M ' + ' L '.join(f'{a:.2f},{b:.2f}' for a, b in q) + ' Z')
    return ' '.join(d)


parts_svg = []
cursor_x = 15.0
top = 40.0
maxh = 0
row_h = max(cut[n].bounds[3] - cut[n].bounds[1] for n in W.PANELS) + 30
for name, _side in SIDES:
    if name == 'P1_L':
        cursor_x = 15.0; top += row_h
    c = cut[name]
    minx, miny, maxx, maxy = c.bounds
    ox = cursor_x
    tfm = lambda x, y, ox=ox, minx=minx, maxy=maxy: (x - minx + ox, maxy - y + top)  # true top view: LE at the bottom
    parts_svg.append(f'<g id="{name}">')
    parts_svg.append(f'<path d="{svg_path(c, tfm)}" fill="none" stroke="#000" stroke-width="0.3" fill-rule="evenodd"/>')
    parts_svg.append(f'<path d="{svg_path(footprints[name], tfm)}" fill="none" stroke="#666" '
                     f'stroke-width="0.25" stroke-dasharray="3,2" fill-rule="evenodd"/>')
    w_ = WRAP[name]
    for seg in w_['segments']:
        q = Polygon(seg); x0_, _, x1_, _ = q.bounds
        for yy, col, da in ((w_['y_fold'], '#1f77b4', '6,2,1,2'), (w_['y_fold'] - w_['loop_len'], '#d62728', '1,1.5')):
            (a1, b1), (a2, b2) = tfm(x0_, yy), tfm(x1_, yy)
            parts_svg.append(f'<line x1="{a1:.2f}" y1="{b1:.2f}" x2="{a2:.2f}" y2="{b2:.2f}" stroke="{col}" stroke-width="0.25" stroke-dasharray="{da}"/>')
    lbl = name.replace('_L', ' LEFT') if name.endswith('_L') else name + ' RIGHT'
    parts_svg.append(f'<text x="{ox + (maxx-minx)/2:.1f}" y="{top + (maxy-miny)/2:.1f}" font-size="16" '
                     f'text-anchor="middle" fill="{"#e8a0a0" if name.endswith("_L") else "#bbb"}" font-family="sans-serif">{lbl}</text>')
    parts_svg.append(f'<text x="{ox + (maxx-minx)/2:.1f}" y="{top + (maxy-miny) + 6:.1f}" font-size="4" '
                     f'text-anchor="middle" font-family="sans-serif">{lbl}: LE/spar along this (bottom) edge, root {"right" if name.endswith("_L") else "left"} - {src[name]}</text>')
    parts_svg.append('</g>')
    cursor_x += (maxx - minx) + 15
    maxh = max(maxh, maxy - miny)
Wsvg = cursor_x
Hsvg = top + maxh + 40
sb_y = Hsvg - 20
scale = (f'<g id="scalebar"><line x1="15" y1="{sb_y}" x2="115" y2="{sb_y}" stroke="#000" stroke-width="0.6"/>'
         + ''.join(f'<line x1="{15+t}" y1="{sb_y}" x2="{15+t}" y2="{sb_y-(5 if t%50==0 else 3)}" stroke="#000" stroke-width="0.3"/>' for t in range(0, 101, 10))
         + f'<text x="65" y="{sb_y+6}" font-size="4" text-anchor="middle" font-family="sans-serif">100 mm</text></g>')
title = (f'<text x="15" y="15" font-size="6" font-family="sans-serif" font-weight="bold">SOPDU wing fabric templates (rev D, RIGHT row and explicit LEFT row, 1:1 mm). '
         f'Black = cut (+{MARGIN:.0f} mm tape margin aft; front comb = LE wrap flap, do not trim), grey dashed = TPU footprint, blue dash-dot = fold line at the spar, red dotted = bond land start. Top view as on the bed (from the printer front): LE at the BOTTOM; right-wing root left, left-wing root right.</text>')
svg = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{Wsvg:.1f}mm" height="{Hsvg:.1f}mm" '
       f'viewBox="0 0 {Wsvg:.1f} {Hsvg:.1f}">\n{title}\n' + '\n'.join(parts_svg) + '\n' + scale + '\n</svg>\n')
open(os.path.join(OUT, 'fabric_templates.svg'), 'w').write(svg)

for n, _side in SIDES:
    report.setdefault(n, {})['source'] = src[n]
    report[n]['footprint_area_mm2'] = round(footprints[n].area, 0)
    report[n]['footprint_parts'] = len(footprints[n].geoms) if isinstance(footprints[n], MultiPolygon) else 1
    report[n]['fabric_cut_area_mm2'] = round(cut[n].area, 0)
json.dump(report, open(os.path.join(OUT, 'print_prep_report.json'), 'w'), indent=1)
print(json.dumps(report, indent=1))
