"""Rev D gull-tip P4: FE check of first modes and passive twist with the improve/13_fea solver (fem.py,
materials.py; beams on rods / TPU vein tails / rims / LE strip, CST membrane with load-induced prestress).
Geometry from parts/gen_P4.py + parts/P4_rods.json (rev D). Bosses clamped (bond-window roots are ~rigid),
collar-3 pegs pinned, support B = LE pinned along the spar (rev C.3 wrap; the swept LE beyond the spar end is free).
Load: rev D strip-model pressure at mid-downstroke (strip_ref_revD.json), p = qCN(x_r) * shape(xi),
xi = (y - LE)/(TE - LE) at the 14-deg root x_r of the point. Twist at stations along 14-deg lines:
atan((w_TE - w_LE)/(y_TE - y_LE)) with LE/TE = first/last outline crossing (0.4 mm inside).
Also: P3 (unchanged layout except windows/saddles) modes for reference.  Writes p4_fea.json."""
import sys, json, math
sys.path.insert(0, '/home/rscl/sopdu-wing'); sys.path.insert(0, '/home/rscl/sopdu-wing/parts')
sys.path.insert(0, '/home/rscl/sopdu-wing/improve/13_fea')
import numpy as np
from shapely.geometry import LineString, Point
import wingspec as W
import panel_lib as PL
import fem, materials as MT
import gen_P4 as G
import geom as GE
import scipy.sparse as sp, scipy.sparse.linalg as spl

TAN = math.tan(math.radians(W.VEIN_SWEEP_DEG))
REF = json.load(open('/home/rscl/sopdu-wing/analysis/revD/strip_ref_revD.json'))
Y0 = W.MEMBRANE_Y0
J = json.load(open('/home/rscl/sopdu-wing/parts/P4_rods.json'))
_xi = np.linspace(0.005, 1, 60); NRM = np.trapezoid(np.sqrt((1 - _xi + 1e-3) / _xi), _xi)
shape = lambda v: np.sqrt((1 - np.clip(v, 0.005, 1) + 1e-3) / np.clip(v, 0.005, 1)) / NRM


def p4_geom():
    out = dict(name='P4', outline=G.OUTLINE, y_le=G.Y_LE, R=G.R, bosses=[tuple(b) for b in J['bosses']],
               pegs=[(x, y) for x, y, d in J['holes']], lines=[], rods={}, keep_pts=[])
    for lab, xr, path in G.rod_paths():
        r = [q for q in J['rods'] if q['label'] == lab][0]
        p = np.asarray(path)
        u = (p[-1] - p[0]) / np.linalg.norm(p[-1] - p[0])
        long = np.array([p[0] - u * 30, p[0] + u * 400])
        cl = GE._clip_line(long, G.OUTLINE)
        if cl[0][1] > cl[-1][1]:
            cl = cl[::-1]
        cl = GE._insert_y(np.vstack([cl[0], cl[0] + (cl[-1] - cl[0]) * np.linspace(0, 1, 60)[1:, None]]), G.R)
        rp = np.asarray(r['path'])
        s_end = float(np.dot(rp[-1] - cl[0], u))
        a, b = GE._split_at(cl, s_end)
        out['lines'].append((a, 'rod'))
        if b is not None:
            out['lines'].append((b, 'tpu_vein'))
        out['rods'][lab] = dict(root=xr, te=cl[-1], rod_end=a[-1], line=cl)
        out['keep_pts'].append(cl[np.argmin(np.abs(cl[:, 1] - G.R))])
    return out


def le_te(outline, xr):
    ys = np.linspace(-5, 320, 1400)
    line = LineString(np.c_[xr + TAN * ys + W.VEIN_CURVE * (ys / W.VEIN_CURVE_REF) ** 2, ys])
    g = line.intersection(outline)
    if g.is_empty:
        return None
    segs = [g] if g.geom_type == 'LineString' else [q for q in g.geoms if q.geom_type == 'LineString']
    seg = max(segs, key=lambda q: q.length)
    c = np.asarray(seg.coords)
    a, b = c[np.argmin(c[:, 1])], c[np.argmax(c[:, 1])]
    d = (b - a) / np.linalg.norm(b - a)
    return a + 0.4 * d, b - 0.4 * d


def strip_pfun(op):
    S = REF['points'][op]['stations']; xs = np.array([s['x'] for s in S]); qcn = np.array([s['qcn'] for s in S])

    def p(x, y):
        xr = x - TAN * y - W.VEIN_CURVE * (y / W.VEIN_CURVE_REF) ** 2
        xc = np.clip(xr, 40, 590)
        le = np.maximum(Y0, np.array([W.leading_edge_y(v) for v in xc])); te = np.array([W.trailing_edge_y(v) for v in xc])
        return np.interp(xr, xs, qcn) * shape((y - le) / np.maximum(te - le, 1.0))
    return p


def vein_dirs(Gd, Md):
    dirs = np.c_[np.full(len(Md.cent), TAN), np.ones(len(Md.cent))]
    return dirs


def model(Gd, M, mat, support='B'):
    Md = fem.Model(Gd, M, mat)
    Md.clamp_bosses(); Md.pin_pegs()
    if support == 'B':
        Md.pin_le()
    Md.set_prestress(0.025, 0.0001, vein_dirs(Gd, Md))
    Md.factor()
    return Md


def modes(Md, k=4):
    out = {}
    for lab, extra in (('structure only', 0.0), ('+ air added mass 0.05 kg/m^2', 5e-11)):
        Mdiag = Md.mass(W.FABRIC_GSM * 1e-12, extra)
        vals, _ = spl.eigsh(Md._K, k=k, M=sp.diags(Mdiag[Md._fr]), sigma=0, which='LM')
        out[lab] = np.sort(np.sqrt(np.abs(vals)) / (2 * np.pi)).round(2).tolist()
    return out


def twist(Gd, Md, d, xrs):
    res = []
    for xr in xrs:
        r = le_te(Gd['outline'], xr)
        if r is None:
            continue
        a, b = r
        wa, wb = Md.w_at(d, [a, b])
        res.append(dict(xr=float(xr), le=a.round(1).tolist(), te=b.round(1).tolist(), w_le=float(wa), w_te=float(wb),
                        theta_deg=float(math.degrees(math.atan2(wb - wa, b[1] - a[1])))))
    return res


if __name__ == '__main__':
    out = dict(meta=__doc__)
    Gd = p4_geom()
    M = fem.mesh_panel(Gd, h=2.5)
    mat = dict(beams=MT.beams(26.0, False), **MT.fabric(Et=20.0, Gt=2.0, N0=0.0))
    Md = model(Gd, M, mat, 'B')
    out['mesh'] = dict(nodes=len(M['X']), tris=len(M['tri']))
    out['modes_B'] = modes(Md)
    print('P4 gull modes (B)', out['modes_B'])
    MdA = model(Gd, M, mat, 'A')
    out['modes_A_no_LE_pin'] = modes(MdA)
    print('P4 gull modes (A)', out['modes_A_no_LE_pin'])
    xrs = np.arange(460, 581, 10.0)
    out['twist'] = {}
    for op in REF['points']:
        S = REF['points'][op]['stations']
        f = Md.pressure_load(strip_pfun(op)); d = Md.solve_fact(f)
        tw = twist(Gd, Md, d, xrs)
        strip = {s['x']: s['theta_deg'] for s in S}
        for t in tw:
            t['strip_deg'] = float(np.interp(t['xr'], [s['x'] for s in S], [s['theta_deg'] for s in S]))
        tips = {lab: float(Md.w_at(d, [R_['te'] - 0.5 * (R_['te'] - R_['line'][-2]) / np.linalg.norm(R_['te'] - R_['line'][-2])])[0]) for lab, R_ in Gd['rods'].items()}
        out['twist'][op] = dict(load_N=float(f[2::fem.ND].sum()), rel_res=Md.rel_res, stations=tw, rod_te_w_mm=tips)
        print(op, 'load %.3f N' % f[2::fem.ND].sum(), ' '.join(f"{t['xr']:.0f}:{t['theta_deg']:.1f}/{t['strip_deg']:.1f}" for t in tw))
        print('   rod TE w', {k: round(v, 1) for k, v in tips.items()})
    # E_TPU sensitivity at cruise
    for E in (9.2, 60.0):
        matE = dict(beams=MT.beams(E, False), **MT.fabric(Et=20.0, Gt=2.0, N0=0.0))
        MdE = model(Gd, M, matE, 'B')
        f = MdE.pressure_load(strip_pfun('cruise')); d = MdE.solve_fact(f)
        tw = twist(Gd, MdE, d, xrs)
        out.setdefault('sens_cruise', {})[f'E_TPU {E}'] = [round(t['theta_deg'], 2) for t in tw]
        out.setdefault('sens_modes', {})[f'E_TPU {E}'] = modes(MdE)
        print('E', E, [round(t['theta_deg'], 1) for t in tw], out['sens_modes'][f'E_TPU {E}'])
    json.dump(out, open('/home/rscl/sopdu-wing/analysis/revD/p4_fea.json', 'w'), indent=1, default=float)
