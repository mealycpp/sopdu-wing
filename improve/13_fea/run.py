"""FE check of the strip model's passive twist on panels P3 and P4 (rev C.3).
python3 run.py  -> results.json, figures/*.png"""
import sys, json, math, time
sys.path.insert(0, '/home/rscl/sopdu-wing'); sys.path.insert(0, '/home/rscl/sopdu-wing/parts')
import numpy as np
from shapely.geometry import LineString, Point
import wingspec as W
import panel_lib as PL
import geom, fem, materials as MT

HERE = '/home/rscl/sopdu-wing/improve/13_fea'
REF = json.load(open(f'{HERE}/strip_ref.json'))
TAN = math.tan(math.radians(W.VEIN_SWEEP_DEG)); CS = math.cos(math.radians(W.VEIN_SWEEP_DEG))
Y0 = W.MEMBRANE_Y0
RHO = 1.225; AR = 6.7; CLA = 2 * math.pi * AR / (AR + 2)
CN = lambda a: CLA * np.sin(a) * np.cos(a) ** 2 + 2.0 * np.sin(a) * np.abs(np.sin(a))
XI = np.linspace(0.005, 1, 60); SH = np.sqrt((1 - XI + 1e-3) / XI); NORM = np.trapezoid(SH, XI)
chord = np.vectorize(W.chord)


def shape(xi):
    xi = np.clip(xi, 0.005, 1.0)
    return np.sqrt((1 - xi + 1e-3) / xi) / NORM


def xroot(x, y):
    return x - TAN * y - W.VEIN_CURVE * (y / W.VEIN_CURVE_REF) ** 2


def vein_dir(y):
    return np.c_[TAN + 2 * W.VEIN_CURVE * y / W.VEIN_CURVE_REF ** 2, np.ones_like(y)]


def strip_pressure(op):
    S = REF['points'][op]['stations']
    xs = np.array([s['x'] for s in S]); qcn = np.array([s['qcn'] for s in S])

    def p(x, y):
        xr = xroot(x, y); c = chord(np.clip(xr, 40, 590))
        return np.interp(xr, xs, qcn) * shape((y - Y0) / (c - Y0))
    return p


def op_aero(op):
    P = REF['points'][op]; V, amp, f, a0 = P['V'], math.radians(P['amp']), P['f'], math.radians(P['alpha'])

    def qa(xr):
        w = xr * 1e-3 * amp * 2 * math.pi * f
        return 0.5 * RHO * (V ** 2 + w ** 2), a0 + np.arctan2(w, V)
    return qa


# ---------------------------------------------------------------- strip formula (model.js beam())
def beam_tip(EI, L, w):
    n = len(w); ds = L / (n - 1)
    V = np.cumsum(w[::-1])[::-1] * ds; M = np.cumsum(V[::-1])[::-1] * ds
    return np.sum(np.cumsum(M / EI) * ds) * ds


def strip_at_rod(xr, trib, qcn, EI):
    c = W.chord(xr); L = (c - Y0) / CS
    d = beam_tip(EI, L, SH / NORM * 1e-6 * trib * CS) * qcn
    return d, math.degrees(math.atan2(d, c))


# ---------------------------------------------------------------- TE sampling lines
def te_point(outline, xr):
    ys = np.linspace(-5, 320, 1400)
    line = LineString(np.c_[xr + TAN * ys + W.VEIN_CURVE * (ys / W.VEIN_CURVE_REF) ** 2, ys])
    g = line.intersection(outline)
    if g.is_empty:
        return None
    segs = [g] if g.geom_type == 'LineString' else [q for q in g.geoms if q.geom_type == 'LineString']
    seg = max(segs, key=lambda q: max(c[1] for c in q.coords))
    c = np.asarray(seg.coords); k = np.argmax(c[:, 1]); pt = c[k]
    dv = vein_dir(np.array([pt[1]]))[0]; dv /= np.linalg.norm(dv)
    return pt - 0.4 * dv


def le_point(xr, y_le):
    y = y_le + 0.05
    return np.array([xr + TAN * y + W.VEIN_CURVE * (y / W.VEIN_CURVE_REF) ** 2, y])


# ---------------------------------------------------------------- model building
def build(name, h=2.5, E_tpu=26.0, junction='hinge', rod_torsion=False, Et=20.0, Gt=2.0, base_type='rod'):
    G = geom.p3() if name == 'P3' else geom.p4(junction=junction, base_type=base_type)
    M = fem.mesh_panel(G, h=h)
    mat = dict(beams=MT.beams(E_tpu, rod_torsion), **MT.fabric(Et=Et, Gt=Gt, N0=0.0))
    return G, M, mat


def elem_dirs(G, Md):
    cen = Md.cent
    dirs = vein_dir(cen[:, 1])
    if G['name'] == 'P4':
        for fg in G['fingers']:
            poly = fg['poly']
            inside = np.array([poly.contains(Point(p)) for p in cen])
            dirs[inside] = fg['u']
    return dirs


def lock_base_torsion(G, Md, kp=1e6):
    """V1 what-if: rotation about the base-vein axis locked at every base-vein node (what the strip
    model's clamped-finger assumption needs)."""
    X = Md.M['X']; cl = G['rods']['P4-base']['line']
    from shapely.geometry import LineString
    ls = LineString(cl); pens = []
    for j in range(len(X)):
        if X[j, 1] > G['R'] + 0.1 and ls.distance(Point(X[j])) < 1e-4:
            dv = vein_dir(np.array([X[j, 1]]))[0]; dv /= np.linalg.norm(dv)
            a = np.zeros(Md.ndof); a[fem.ND * j + 3] = -dv[1]; a[fem.ND * j + 4] = dv[0]
            pens.append((a, kp))
    Md.penalties = pens


def make_model(G, M, mat, support='A', Nperp=0.025, Npar=0.0001, lock=False):
    Md = fem.Model(G, M, mat)
    Md.clamp_bosses(); Md.pin_pegs()
    if support == 'B':
        Md.pin_le()
    Md.set_prestress(Nperp, Npar, elem_dirs(G, Md))
    if lock:
        lock_base_torsion(G, Md)
    Md.factor()
    return Md


def stations(name):
    return np.arange(320, 441, 20.0) if name == 'P3' else np.arange(460, 581, 20.0)


def fine_stations(G):
    return np.arange(312, 449, 2.0) if G['name'] == 'P3' else np.arange(447, 586, 2.0)


def measure(G, Md, d, xr_list):
    out = []
    for xr in xr_list:
        pt = te_point(G['outline'], xr)
        if pt is None:
            out.append(None); continue
        wte = Md.w_at(d, [pt])[0]; wle = Md.w_at(d, [le_point(xr, G['y_le'])])[0]
        c = W.chord(xr)
        out.append(dict(xr=float(xr), te=pt.tolist(), w_te=float(wte), w_le=float(wle),
                        theta_deg=math.degrees(math.atan2(wte - wle, c))))
    return out


def rod_tips(G, Md, d):
    r = {}
    for lab, R in G['rods'].items():
        r[lab] = dict(te=np.asarray(R['te']).tolist(), w=float(Md.w_at(d, [R['te'] - 0.4 * (R['te'] - R['line'][-2]) / np.linalg.norm(R['te'] - R['line'][-2])])[0]),
                      w_rod_end=float(Md.w_at(d, [R['rod_end']])[0]))
    for fg in G.get('fingers', []):
        tip = fg['tip']; mid = fg['Rt'] + fg['u'] * 0.6 * fg['Lf']
        # finger pitch: rim-to-rim across the finger at 60 % length
        a = mid + fg['v'] * 30; b = mid - fg['v'] * 30
        cut = LineString([a, b]).intersection(fg['poly'])
        c = np.asarray(cut.coords if cut.geom_type == 'LineString' else max(cut.geoms, key=lambda q: q.length).coords)
        e1, e2 = c[0] + (c[-1] - c[0]) * 0.03, c[-1] - (c[-1] - c[0]) * 0.03
        w1, w2 = Md.w_at(d, [e1, e2])
        # leading rim is the one with smaller y
        lead, trail = (w1, w2) if e1[1] < e2[1] else (w2, w1)
        wid = np.linalg.norm(e2 - e1)
        r[f'finger{fg["i"]}'] = dict(tip=tip.tolist(), w_tip=float(Md.w_at(d, [tip])[0]),
                                     w_root=float(Md.w_at(d, [fg['Rt'] + fg['u'] * 2.0])[0]),
                                     pitch_deg_at_60pct=float(math.degrees(math.atan2(trail - lead, wid))))
    return r


def tributaries(name):
    if name == 'P3':
        return {'P3-v326': (326.0, (326 - 304) / 2 + (370 - 326) / 2), 'P3-v370': (370.0, 44.0), 'P3-v414': (414.0, 44.0)}
    return {'P4-base': (458.0, (458 - 414) / 2 + 13.0)}     # 22 to P3's 414 + the 13 mm mini-bay side (fingers excluded)


def coupled(G, Md, op, iters=40, relax=0.5):
    """FE-aero fixed point: p = q CN(a_g - theta_FE(x_r)) shape; theta from the FE TE line deflection."""
    qa = op_aero(op)
    xr_f = fine_stations(G)
    pts = [te_point(G['outline'], x) for x in xr_f]
    ok = [p is not None for p in pts]; xr_f = xr_f[ok]; pts = [p for p in pts if p is not None]
    les = [le_point(x, G['y_le']) for x in xr_f]
    S = REF['points'][op]['stations']
    th = np.interp(xr_f, [s['x'] for s in S], [math.radians(s['theta_deg']) for s in S])   # start from the strip model
    for k in range(iters):
        thc = th.copy()

        def p(x, y, th=thc):
            xr = xroot(x, y); q, ag = qa(np.clip(xr, 40, 590)); c = chord(np.clip(xr, 40, 590))
            t = np.interp(xr, xr_f, th)
            return q * CN(ag - t) * shape((y - Y0) / (c - Y0))
        f = Md.pressure_load(p); d = Md.solve_fact(f)
        wte = Md.w_at(d, pts); wle = Md.w_at(d, les)
        new = np.arctan2(wte - wle, chord(xr_f))
        dth = np.max(np.abs(new - th)); th = (1 - relax) * th + relax * new
        if dth < 1e-4:
            break
    return d, xr_f, np.degrees(th), k, f


def run_case(G, M, mat, support, op, Nperp=0.025, Npar=0.0001, coupled_too=True, lock=False):
    Md = make_model(G, M, mat, support, Nperp, Npar, lock)
    f = Md.pressure_load(strip_pressure(op)); d = Md.solve_fact(f)
    res = dict(support=support, op=op, Nperp=Nperp, Npar=Npar, load_N=float(f[2::fem.ND].sum()), rel_res=Md.rel_res,
               stations=measure(G, Md, d, stations(G['name'])), fine=measure(G, Md, d, fine_stations(G)),
               tips=rod_tips(G, Md, d))
    if coupled_too:
        dc, xr_f, thc, its, fc = coupled(G, Md, op)
        res['coupled'] = dict(xr=xr_f.tolist(), theta_deg=thc.tolist(), iters=its, load_N=float(fc[2::fem.ND].sum()),
                              stations=measure(G, Md, dc, stations(G['name'])), tips=rod_tips(G, Md, dc))
    return Md, d, res



def edge_w(Md, d, xpivot, ys, side):
    pts = np.c_[xpivot + np.array([PL.s_edge(y) for y in ys]) + side * 0.6, ys]
    return Md.w_at(d, pts)


def modes(G, M, mat, support, lock=False, k=4):
    Md = make_model(G, M, mat, support, lock=lock)
    if getattr(Md, 'penalties', None):
        K, _ = Md.assemble(np.zeros(Md.ndof), nonlinear=False)
    out = {}
    for lab, extra in (('structure only', 0.0), ('+ air added mass 0.05 kg/m^2', 5e-11)):
        Mdiag = Md.mass(MT.FABRIC_AREAL, extra)
        import scipy.sparse as sp, scipy.sparse.linalg as spl
        fr = Md._fr; Kf = Md._K
        vals, vecs = spl.eigsh(Kf, k=k, M=sp.diags(Mdiag[fr]), sigma=0, which='LM')
        out[lab] = np.sort(np.sqrt(np.abs(vals)) / (2 * np.pi)).round(2).tolist()
    return out


if __name__ == '__main__':
    t0 = time.time()
    out = dict(meta=dict(model='linear FE; beams (Hermite bending, St-Venant torsion, bar, in-plane bending) on rods/veins/rims/LE strip/barbs; '
                               'CST membrane with anisotropic prestress (geometric stiffness): Nperp across the local vein direction, Npar along it',
                         units='N, mm; Nperp/Npar in N/mm (0.025 = 25 N/m)', strip_ref='sim/model.js (rev C.3 build_data) via strip_ref.js'), P3={}, P4={})
    # ------------------------------------------------ P3
    G, M, mat = build('P3')
    out['P3']['mesh'] = dict(nodes=len(M['X']), tris=len(M['tri']), beam_segments=len(M['seg']))
    refs = {}
    for op in ('cruise', 'old'):
        S = REF['points'][op]['stations']; xs = [s['x'] for s in S]; qcn = [s['qcn'] for s in S]
        refs[op] = {lab: dict(zip(('d_te', 'theta_deg'), strip_at_rod(xr, tb, float(np.interp(xr, xs, qcn)), mat['beams']['rod']['EI'])), trib=tb)
                    for lab, (xr, tb) in tributaries('P3').items()}
    out['P3']['strip_at_rods'] = refs
    out['P3']['cases'] = []
    for op in ('cruise', 'old'):
        for sup in ('A', 'B'):
            Md, d, res = run_case(G, M, mat, sup, op)
            out['P3']['cases'].append(res); np.save(f'{HERE}/d_P3_{op}_{sup}.npy', d)
            if sup == 'B':
                ys = np.linspace(10, 150, 15)
                res['outboard_edge_w'] = dict(y=ys.tolist(), w=edge_w(Md, d, 450.0, ys, -1).tolist())
            print('P3', op, sup, [round(s['theta_deg'], 2) for s in res['stations']], {k: round(v['w'], 1) for k, v in res['tips'].items()}, f'{time.time()-t0:.0f}s')
    sens = []
    for lab, kw, mk in [('Nperp 5 N/m', {}, dict(Nperp=0.005)), ('Nperp 100 N/m', {}, dict(Nperp=0.1)),
                        ('Npar 0.5 N/m', {}, dict(Npar=0.0005)), ('Npar 2 N/m', {}, dict(Npar=0.002)), ('Npar 10 N/m', {}, dict(Npar=0.01)),
                        ('E_TPU 9.2', dict(E_tpu=9.2), {}), ('E_TPU 60', dict(E_tpu=60.0), {}),
                        ('rod torsion bonded', dict(rod_torsion=True), {}), ('mesh h 1.8', dict(h=1.8), {})]:
        G2, M2, mat2 = build('P3', **kw)
        Md, d, res = run_case(G2, M2, mat2, 'B', 'cruise', coupled_too=False, **mk)
        sens.append(dict(label=lab, theta=[round(s['theta_deg'], 2) for s in res['stations']], tips={k: round(v['w'], 2) for k, v in res['tips'].items()}))
        print('  sens', sens[-1])
    out['P3']['sensitivity_cruise_B'] = sens
    out['P3']['modes_B'] = modes(G, M, mat, 'B')
    print('P3 modes', out['P3']['modes_B'])
    json.dump(out, open(f'{HERE}/results.json', 'w'), indent=1, default=float)
    # ------------------------------------------------ P4
    variants = [('V0 as built (rod loose in TPU channel, finger rod butts on base rod)', dict(), False),
                ('V0b rods bonded (CA) + rigid finger junctions', dict(rod_torsion=True, junction='rigid'), False),
                ('V1 base-vein torsion locked (strip-model assumption)', dict(junction='rigid'), True),
                ('V2 base vein = CF tube 2/1 bonded, rigid junctions', dict(rod_torsion=True, junction='rigid', base_type='tube2x1'), False),
                ('V3 base vein = CF tube 3/2 bonded, rigid junctions', dict(rod_torsion=True, junction='rigid', base_type='tube3x2'), False)]
    out['P4']['variants'] = []
    for lab, kw, lock in variants:
        G, M, mat = build('P4', **kw)
        V = dict(label=lab, cases=[])
        for op in ('cruise', 'old'):
            for sup in (('A', 'B') if lab.startswith('V0 ') or lab.startswith('V1') else ('B',)):
                cpl = not lab.startswith('V0')
                Md, d, res = run_case(G, M, mat, sup, op, coupled_too=cpl, lock=lock)
                ys = np.linspace(10, 135, 14)
                res['inboard_edge_w'] = dict(y=ys.tolist(), w=edge_w(Md, d, 445.0, ys, +1).tolist())
                V['cases'].append(res); np.save(f'{HERE}/d_P4_{lab[:3].strip()}_{op}_{sup}.npy', d)
                print('P4', lab[:3], op, sup, 'res %.1e' % Md.rel_res, [round(s['theta_deg'], 1) if s else None for s in res['stations']],
                      {k: round(v.get('w', v.get('w_tip', 0)), 1) for k, v in res['tips'].items()}, f'{time.time()-t0:.0f}s')
        V['modes_B'] = modes(G, M, mat, 'B', lock=lock)
        print('   modes', V['modes_B'])
        out['P4']['variants'].append(V)
        json.dump(out, open(f'{HERE}/results.json', 'w'), indent=1, default=float)
    out['P4']['mesh'] = dict(nodes=len(M['X']), tris=len(M['tri']))
    json.dump(out, open(f'{HERE}/results.json', 'w'), indent=1, default=float)
    print('done', time.time() - t0)
