"""Root-fitting tweak at the real hot spot: the shoulder at X~22-24 where the full-depth body steps down to the
bare socket. Variant: taper the shoulder (wedge from the full body depth at X=x0 to socket+dw at X=40)."""
import sys, json, numpy as np
sys.path.insert(0, '/home/rscl/sopdu-wing/parts')
src = open('/home/rscl/sopdu-wing/improve/14_fatigue/fit_fe.py').read().split('\nout = {}')[0]
ns = {}; exec(compile(src, 'fit_fe_defs', 'exec'), ns)
GR, L, shapely = ns['GR'], ns['L'], ns['shapely']
from shapely.geometry import Polygon
base = ns['profile']()
out = {}
for x0, dw in ((22.0, 0.0), (22.0, 0.6), (16.0, 0.6)):
    zb, zt = GR.SOCK_ZB - dw, GR.SOCK_ZT + dw
    wedge = Polygon([(x0, GR.F_Z0), (40.0, zb), (40.0, zt), (x0, GR.F_Z1)])
    p = shapely.union_all([base, wedge.intersection(GR.sbox(GR.F_X0, GR.F_Z0, GR.F_X1, GR.F_Z1))]).difference(GR.fitting_holes_2d())
    for op in ('cruise', 'climb'):
        r = ns['analyse'](p, L[op]['m40_Nm'], L[op]['shear_N'])
        out[f'taper{x0}_{dw}_{op}'] = r
        print(f'taper x0 {x0} dw {dw} {op}: dmass {r["mass_g"]-7.46:.2f} g max vM {r["max_vm"]:.1f} @ {r["at_vm"]} hot {r["hot"]["x"]} {r["hot"]["s_down"]:.1f}/{r["hot"]["s_up"]:.1f} amp {r["hot"]["amp"]:.1f} mean {r["hot"]["mean"]:.1f}', flush=True)
json.dump(out, open('/home/rscl/sopdu-wing/improve/14_fatigue/fit_fe3.json', 'w'), indent=1)
