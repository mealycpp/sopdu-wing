"""Panel geometry for the FE check (read-only use of wingspec / panel_lib / gen_P4 / P*_rods.json).
Returns a dict: outline (shapely Polygon), lines = list of (polyline Nx2, beam type), bosses, pegs,
y_le, R, rods (label -> dict), and finger info for P4."""
import sys, json, math
sys.path.insert(0, '/home/rscl/sopdu-wing'); sys.path.insert(0, '/home/rscl/sopdu-wing/parts')
import numpy as np
from shapely.geometry import LineString, Point, Polygon
import wingspec as W
import panel_lib as L

PARTS = '/home/rscl/sopdu-wing/parts'


def _clip_line(pts, outline):
    """polyline -> the part inside the outline (longest piece), ends snapped on the boundary."""
    g = LineString(pts).intersection(outline)
    if g.geom_type == 'MultiLineString':
        g = max(g.geoms, key=lambda q: q.length)
    return np.asarray(g.coords)


def _split_at(pts, s_cut):
    """split a polyline at arc length s_cut -> (a, b) sharing the cut point."""
    seg = np.r_[0, np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))]
    if s_cut >= seg[-1] - 1e-6:
        return pts, None
    if s_cut <= 1e-6:
        return None, pts
    pc = np.array([np.interp(s_cut, seg, pts[:, 0]), np.interp(s_cut, seg, pts[:, 1])])
    k = np.searchsorted(seg, s_cut)
    a = np.vstack([pts[:k], pc]); b = np.vstack([pc, pts[k:]])
    a = a[np.r_[np.linalg.norm(np.diff(a, axis=0), axis=1) > 1e-6, True]]
    b = b[np.r_[True, np.linalg.norm(np.diff(b, axis=0), axis=1) > 1e-6]]
    return a, b


def _insert_y(pts, y):
    """insert the point where the polyline crosses Y = y (first crossing)."""
    for k in range(len(pts) - 1):
        y0, y1 = pts[k, 1], pts[k + 1, 1]
        if (y0 - y) * (y1 - y) < 0:
            t = (y - y0) / (y1 - y0)
            p = pts[k] + t * (pts[k + 1] - pts[k])
            return np.vstack([pts[:k + 1], p, pts[k + 1:]])
    return pts


def p3():
    s = L.standard_panel('P3')
    J = json.load(open(f'{PARTS}/P3_rods.json'))
    out = dict(name='P3', outline=s.outline, y_le=s.y_le, R=s.R, bosses=list(s.bosses),
               pegs=[(x, y) for x, y, d in s.holes], lines=[], rods={})
    for r in J['rods']:
        root = float(r['label'].split('v')[1])
        cl = _clip_line(L.centerline(root, -10, 320, 1200), s.outline)
        cl = _insert_y(cl, s.R)
        rp = np.asarray(r['path'])
        # rod end: arc length along the clipped centerline to the rod's last point
        seg = np.r_[0, np.cumsum(np.linalg.norm(np.diff(cl, axis=0), axis=1))]
        k = np.argmin(np.linalg.norm(cl - rp[-1], axis=1))
        s_end = seg[k] + float(np.dot(rp[-1] - cl[k], (cl[min(k + 1, len(cl) - 1)] - cl[k]) /
                                      max(1e-9, np.linalg.norm(cl[min(k + 1, len(cl) - 1)] - cl[k]))))
        a, b = _split_at(cl, s_end)
        out['lines'].append((a, 'rod'))
        if b is not None:
            out['lines'].append((b, 'tpu_vein'))
        out['rods'][r['label']] = dict(root=root, te=cl[-1], rod_end=a[-1], line=cl)
        out.setdefault('keep_pts', []).append(cl[np.argmin(np.abs(cl[:, 1] - s.R))])
    return out


def p4(junction='hinge', lj=1.5, base_type='rod'):
    import gen_P4 as G
    J = json.load(open(f'{PARTS}/P4_rods.json'))
    out = dict(name='P4', outline=G.outline, y_le=G.Y_LE, R=G.R,
               bosses=[tuple(b) for b in J['bosses']], pegs=[(x, y) for x, y, d in J['holes']],
               lines=[], rods={}, fingers=[])
    # base vein, with the finger roots inserted
    cl = _clip_line(L.centerline(G.XB, -10, 320, 1200), G.outline)
    cl = _insert_y(cl, G.R)
    for (poly, Rt, E, u, v, Lf) in G.fingers:
        cl = _insert_y(cl, Rt[1])
        k = np.argmin(np.abs(cl[:, 1] - Rt[1])); cl[k] = Rt      # exact shared vertex
    base = [r for r in J['rods'] if r['label'] == 'P4-base'][0]
    rp = np.asarray(base['path'])
    seg = np.r_[0, np.cumsum(np.linalg.norm(np.diff(cl, axis=0), axis=1))]
    k = np.argmin(np.linalg.norm(cl - rp[-1], axis=1))
    a, b = _split_at(cl, seg[k])
    out['lines'].append((a, base_type))
    if b is not None:
        out['lines'].append((b, 'tpu_vein'))
    out['rods']['P4-base'] = dict(root=G.XB, te=cl[-1], rod_end=a[-1], line=cl)
    out['keep_pts'] = [f[1] for f in G.fingers] + [cl[np.argmin(np.abs(cl[:, 1] - G.R))]]
    for i, (poly, Rt, E, u, v, Lf) in enumerate(G.fingers):
        fr = [r for r in J['rods'] if r['label'] == f'P4-finger{i}'][0]
        Lr = fr['length']
        s_pts = [0.0]
        if junction == 'hinge':
            s_pts.append(lj)
        s_barb = [Lf * sb for sb in W.P4_BARB_S]
        s_pts += [x for x in s_barb if x < Lr] + [Lr] + [x for x in s_barb if x > Lr] + [0.97 * Lf]
        s_pts = sorted(set(round(x, 6) for x in s_pts))
        pts = np.array([Rt + u * x for x in s_pts])
        for k2 in range(len(pts) - 1):
            sm = 0.5 * (s_pts[k2] + s_pts[k2 + 1])
            if junction == 'hinge' and sm < lj:
                t = 'tpu_vein'
            elif sm < Lr:
                t = 'rod'
            else:
                t = 'tpu_vein'
            # sub-resample long pieces later in the mesher; keep straight pieces
            out['lines'].append((np.array([pts[k2], pts[k2 + 1]]), t))
        # barbs (0.8 x 0.8 TPU cross-veins), 32 deg off the rachis, clipped to the finger
        for sb in W.P4_BARB_S:
            p0 = Rt + u * Lf * sb
            for sgn in (+1, -1):
                dv = u * math.cos(math.radians(32)) + sgn * v * math.sin(math.radians(32))
                g = LineString([p0, p0 + dv * 40]).intersection(poly)
                if g.geom_type == 'MultiLineString':
                    g = max(g.geoms, key=lambda q: q.length)
                c = np.asarray(g.coords)
                if len(c) >= 2 and c.shape[0] and np.linalg.norm(c[0] - p0) < 1e-6:
                    out['lines'].append((c, 'barb'))
        out['fingers'].append(dict(i=i, Rt=Rt, tip=Rt + u * 0.97 * Lf, E=E, u=u, v=v, Lf=Lf, Lr=Lr, poly=poly))
    return out
