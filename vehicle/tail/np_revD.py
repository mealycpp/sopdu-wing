"""Rev D neutral point / CG band / trim for the 09 V-fan tail on the rev D vehicle (real AUW, wider fuselage,
wing incidence i_w to the boom datum). Uses improve/09_tail modules read-only (tail_design, scan) and overrides
the vehicle-dependent inputs: weight, fuselage (Raymer Munk term), i_w.  python3 np_revD.py AUW_kg i_w_deg [xa]"""
import sys, os, json, math, functools, contextlib, io
sys.path.insert(0, '/home/rscl/sopdu-wing/improve/09_tail')
cwd = os.getcwd(); os.chdir('/home/rscl/sopdu-wing/improve/09_tail')
with contextlib.redirect_stdout(io.StringIO()):
    import tail_design as T, scan
os.chdir(cwd)
TAIL = dict(xa=0.40, cr=0.198, ct=0.165, s=0.154, sweep_le=20, gam=35, yr=0.014, hf=0.28, y_cut=0.034, x_cut=0.033)
def run(auw, i_w, xa=0.40, fus=None, xcg_list=(0.020, 0.025, 0.030, 0.035)):
    T.MASS = auw; T.W = auw * 9.81
    if fus: T.FUS.update(fus)
    _trim = T.trim.__wrapped__ if hasattr(T.trim, '__wrapped__') else T.trim
    T.trim = functools.wraps(_trim)(functools.partial(_trim, i_w=i_w))
    t = dict(TAIL, xa=xa)
    ev = scan.evaluate(t)
    TD = ev['TD']; c = T.MAC
    res = dict(AUW=auw, i_w=i_w, tail=t, MAC_mm=c * 1000, S_t=TD['S'], x_t_mm=TD['x_t'] * 1000, speeds=scan.SPEEDS,
               np_nom_mm=[x * 1000 for x in ev['np_nom']], np_pes_mm=[x * 1000 for x in ev['np_pes']],
               cg_fwd_mm=None if ev['fwd'] is None else ev['fwd'] * 1000, cg_aft_mm=ev['aft'] * 1000, fus=dict(T.FUS))
    res['trim'] = {}
    for xcg in xcg_list:
        rows = []
        for k, V in enumerate(scan.SPEEDS):
            r = T.trim(t, TD, V, xcg, eta=0.8, kap=1.0, h=0.04, cm0=0.0)
            rows.append(dict(V=V, SM_nom=(ev['np_nom'][k] - xcg) / c, SM_pes=(ev['np_pes'][k] - xcg) / c, alpha_w=r['alpha_w'], body_pitch=r['body_pitch'], tail_delta=r['delta'], ok=r['ok']))
        res['trim'][f'{xcg*1000:.0f}'] = rows
    g = math.radians(t['gam'])
    res['Vh_eff_at_30'] = TD['S'] * math.cos(g) ** 2 * (TD['x_t'] - 0.030) / (T.S_W * c)
    res['Vv_eff_at_30'] = TD['S'] * math.sin(g) ** 2 * (TD['x_y'] - 0.030) / (T.S_W * T.B_W)
    return res
if __name__ == '__main__':
    auw = float(sys.argv[1]); iw = float(sys.argv[2]); xa = float(sys.argv[3]) if len(sys.argv) > 3 else 0.40
    FUS = dict(Lf=0.40, Wf=0.116, Kf=0.025, x_nose=-0.20, vol=0.0026, depth=0.128)   # rev D body (vehicle/body)
    r = run(auw, iw, xa, FUS)
    print(json.dumps({k: r[k] for k in ('AUW', 'i_w', 'MAC_mm', 'x_t_mm', 'cg_fwd_mm', 'cg_aft_mm', 'Vh_eff_at_30', 'Vv_eff_at_30')}, default=float))
    print('NP nom', [round(x, 1) for x in r['np_nom_mm']], 'NP pes', [round(x, 1) for x in r['np_pes_mm']], 'speeds', r['speeds'])
    for k, rows in r['trim'].items():
        print('xcg', k, [(x['V'], round(x['SM_nom'], 3), round(x['SM_pes'], 3), round(x['body_pitch'], 1), round(x['tail_delta'], 1)) for x in rows])
    json.dump(r, open(f'np_revD_{auw:.3f}_{iw:.0f}_{xa:.2f}.json', 'w'), indent=1, default=float)
