"""Tweak for the root-fitting hot spot (socket wall mid-length, X~24, top/bottom fibre):
thicken the socket walls by +dw (non-design box grown, rest of the topology unchanged)."""
import sys, json, numpy as np
sys.path.insert(0, '/home/rscl/sopdu-wing/parts'); sys.path.insert(0, '/home/rscl/sopdu-wing/improve/14_fatigue')
import importlib.util
spec = importlib.util.spec_from_file_location('ffe', '/home/rscl/sopdu-wing/improve/14_fatigue/fit_fe.py')
src = open(spec.origin).read().split('\nout = {}')[0]          # reuse profile()/analyse() only
ns = {}; exec(compile(src, 'fit_fe_defs', 'exec'), ns)
GR, L, shapely = ns['GR'], ns['L'], ns['shapely']
base = ns['profile']()
out = {}
for dw in (0.0, 0.6, 1.0, 1.4):
    zb, zt = max(GR.SOCK_ZB - dw, GR.F_Z0), min(GR.SOCK_ZT + dw, GR.F_Z1)
    p = shapely.union_all([base, GR.sbox(GR.X_SOCK0 - GR.SOCK_END_WALL, zb, GR.X_SOCK1, zt)]).difference(GR.fitting_holes_2d())
    for op in ('cruise', 'climb'):
        r = ns['analyse'](p, L[op]['m40_Nm'], L[op]['shear_N'])
        out[f'dw{dw}_{op}'] = r
        print(f'dw {dw} {op}: mass {r["mass_g"]:.2f} g max vM {r["max_vm"]:.1f} @ {r["at_vm"]} hot {r["hot"]["x"]} {r["hot"]["s_down"]:.1f}/{r["hot"]["s_up"]:.1f} amp {r["hot"]["amp"]:.1f} mean {r["hot"]["mean"]:.1f}', flush=True)
json.dump(out, open('/home/rscl/sopdu-wing/improve/14_fatigue/fit_fe2.json', 'w'), indent=1)
