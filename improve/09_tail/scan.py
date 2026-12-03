import tail_design as T, numpy as np, math, json, itertools
SPEEDS = [12, 11, 10, 9, 8, 7]
REQ_SPEEDS = [12, 11, 10, 9, 8]
CM0, DMAX, ATMAX = 0.03, 20.0, 15.0
NOM = dict(eta=0.8, kap=1.0, h=0.04)
PES = dict(eta=0.6, kap=1.5, h=0.06)      # pessimistic for the aft (stability) limit
def evaluate(t, verbose=False):
    TD = T.tail_derivs(t)
    np_nom, np_pes = [], []
    for V in SPEEDS:
        # NP at the trimmed alpha (polars are linear, NP ~ alpha independent; take alpha 8)
        s = T.stability(t, TD, V, **NOM); np_nom.append(float(np.interp(8, s['a'], s['x_np'])))
        s = T.stability(t, TD, V, **PES); np_pes.append(float(np.interp(8, s['a'], s['x_np'])))
    aft = min(np_pes) - 0.05 * T.MAC                  # SM >= 5 % MAC pessimistic, every speed
    # forward limit: trim at 7 m/s with nose-down wing Cm0 -0.05, eta 0.6: |delta| <= 15 deg and |alpha_t| <= 12 deg
    def ok_fwd(xcg):
        for V in REQ_SPEEDS:
            for cm0 in (-CM0, CM0):
                for eta in (0.6, 0.8):
                    r = T.trim(t, TD, V, xcg, eta=eta, kap=1.0, h=0.04, cm0=cm0)
                    if not r['ok'] or abs(r['delta']) > DMAX or abs(r['alpha_t']) > ATMAX: return False
        return True
    lo, hi = -0.05, aft
    if not ok_fwd(hi): fwd = None
    else:
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            if ok_fwd(mid): hi = mid
            else: lo = mid
        fwd = hi
    xcg_mid = None if fwd is None else 0.5 * (fwd + aft)
    cnb_tail = -TD['Yb'] * (TD['x_y'] - (xcg_mid or 0.06)) / (T.S_W * T.B_W)
    cnb_fus = -1.3 * T.FUS['vol'] / (T.S_W * T.B_W)
    return dict(t=t, TD={k: (float(v) if not isinstance(v, tuple) else v) for k, v in TD.items()}, np_nom=np_nom, np_pes=np_pes,
                aft=aft, fwd=fwd, window_mm=None if fwd is None else (aft - fwd) * 1000, xcg_mid=xcg_mid,
                Vh=TD['aS'] / (2 * math.pi) * 0 + TD['S'] * (TD['x_t'] - (xcg_mid or 0.06)) / (T.S_W * T.MAC),
                cnb=cnb_tail + cnb_fus, cnb_tail=cnb_tail)
if __name__ == '__main__':
    rows = []
    for gam, sc, xa in itertools.product([30, 35, 40], [0.9, 1.0, 1.1], [0.34, 0.40, 0.46]):
        t = dict(xa=xa, cr=0.18 * sc, ct=0.15 * sc, s=0.14 * sc, sweep_le=20, gam=gam, yr=0.008, hf=0.30)
        r = evaluate(t); rows.append(r)
        print(f"gam {gam} sc {sc} xa {xa}: S_t {r['TD']['S']:.4f} x_t {r['TD']['x_t']*1000:.0f} NPnom {min(r['np_nom'])*1000:.0f}-{max(r['np_nom'])*1000:.0f} NPpes {min(r['np_pes'])*1000:.0f} "
              f"aft {r['aft']*1000:.0f} fwd {None if r['fwd'] is None else round(r['fwd']*1000)} win {r['window_mm'] and round(r['window_mm'])} cnb {r['cnb']:.4f}")
    json.dump(rows, open('scan.json', 'w'), indent=0, default=float)
