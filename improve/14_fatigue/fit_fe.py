"""Root fitting re-analysis at the cruise loads (read-only use of parts/gen_root.py + topopt.py).
Rebuilds the shipped profile (vf 0.60 from the cache), re-runs the 2.5D FE with the cruise load
cases (signed: +M downstroke, -M upstroke at the model's actual magnitudes), reports the hot spot
max principal stress range, and evaluates two fatigue tweaks: (a) re-entrant fillet R1 -> R2.5,
(b) lightening window(s) next to the drive horn closed."""
import sys, json, math, numpy as np
sys.path.insert(0, '/home/rscl/sopdu-wing/parts'); sys.path.insert(0, '/home/rscl/sopdu-wing')
import gen_root as GR, topopt as T
import shapely
from shapely.geometry import Polygon, Point
HERE = '/home/rscl/sopdu-wing/improve/14_fatigue'
L = json.load(open(f'{HERE}/loads.json'))

def profile(fillet=GR.FILLET_R, fill_holes_near_horn=False):
    g = GR.fitting_grid(GR.F_H)
    d = np.load(f'{GR.CACHE}/fitting_z10.4_vf0.600_h0.250_r0.75.npz'); x = d['x']
    topo = T.density_to_geometry(g, x, 0.5)
    nd, holes = GR.fitting_nondesign_2d(), GR.fitting_holes_2d()
    env = GR.sbox(GR.F_X0, GR.F_Z0, GR.F_X1, GR.F_Z1)
    old = GR.FILLET_R; GR.FILLET_R = fillet
    prof = GR.clean_profile(topo, nd, holes, env); GR.FILLET_R = old
    if fill_holes_near_horn:   # close every interior window whose centroid lies inboard of X=+2 (horn / knuckle web)
        out = []
        for P in getattr(prof, 'geoms', [prof]):
            keep = [i for i in P.interiors if Polygon(i).centroid.x > 2.0 or Polygon(i).area < 3.2]
            out.append(Polygon(P.exterior, keep))
        prof = shapely.union_all(out).difference(holes)
    return prof

def analyse(prof, M, V, h=0.125):
    g = GR.fitting_grid(h)
    solid = T.rasterize(g, prof)
    Ee = np.where(solid, g.E, g.E * 1e-9)
    ef = GR.fitting_efix(g); Ee = np.where(np.isfinite(ef), ef, Ee)
    oM, oV = GR.M_ROOT, GR.V_AERO
    res = {}
    for tag, m, v in (('down', M[1], V[1]), ('up', M[0], V[0])):
        # fitting_bcs_loads builds +M / -M cases with |M_ROOT|; set magnitudes, keep sign by case
        GR.M_ROOT, GR.V_AERO = abs(m) * 1e3, abs(v)
        fixed, cases, bc_zone = GR.fitting_bcs_loads(g)
        F = list(cases.values())[0 if m >= 0 else 1]
        U = T.solve(g, Ee, [F], fixed)[0]
        vm, s = T.von_mises(g, U)
        sx, sy, txy = s[:, 0], s[:, 1], s[:, 2]
        c, r = 0.5 * (sx + sy), np.sqrt((0.5 * (sx - sy)) ** 2 + txy ** 2)
        res[tag] = dict(vm=np.where(solid, vm, 0), s1=np.where(solid, c + r, 0), s2=np.where(solid, c - r, 0), sx=sx, sy=sy, txy=txy)
    GR.M_ROOT, GR.V_AERO = oM, oV
    ok = solid & ~bc_zone
    # per element: stress range along the down-case principal direction (proportional loading -> same direction)
    vmax = np.where(ok, np.maximum(res['down']['vm'], res['up']['vm']), 0)
    # signed equivalent: sign of the dominant principal stress
    def signed(r):
        return np.where(np.abs(r['s1']) >= np.abs(r['s2']), r['s1'], r['s2'])
    sd, su = signed(res['down']), signed(res['up'])
    rng = np.where(ok, np.abs(sd - su), 0)
    k = int(np.argmax(rng))
    k2 = int(np.argmax(vmax))
    return dict(area=prof.area, mass_g=prof.area * GR.FT * GR.RHO, max_vm=float(vmax.max()), at_vm=g.ec[k2].round(2).tolist(),
                hot=dict(x=g.ec[k].round(2).tolist(), s_down=float(sd[k]), s_up=float(su[k]),
                         amp=float(abs(sd[k] - su[k]) / 2), mean=float((sd[k] + su[k]) / 2)),
                p999_range=float(np.percentile(rng[ok], 99.9)))

out = {}
base = profile()
for op in ('old', 'cruise', 'climb'):
    o = L[op]
    out[f'base_{op}'] = analyse(base, o['m40_Nm'], o['shear_N'])
# legacy check: the 3.1 N m / 10 N symmetric design case
out['base_design_case'] = analyse(base, [-3.1, 3.1], [-10, 10])
for name, kw in (('fillet2p5', dict(fillet=2.5)), ('closed_windows', dict(fill_holes_near_horn=True)),
                 ('fillet2p5_closed', dict(fillet=2.5, fill_holes_near_horn=True))):
    p = profile(**kw)
    out[f'{name}_cruise'] = analyse(p, L['cruise']['m40_Nm'], L['cruise']['shear_N'])
    out[f'{name}_climb'] = analyse(p, L['climb']['m40_Nm'], L['climb']['shear_N'])
for k, v in out.items():
    print(k, f"mass {v['mass_g']:.2f} g  max vM {v['max_vm']:.1f} @ {v['at_vm']}  hot {v['hot']['x']} down {v['hot']['s_down']:.1f} up {v['hot']['s_up']:.1f} amp {v['hot']['amp']:.1f} mean {v['hot']['mean']:.1f}")
json.dump(out, open(f'{HERE}/fit_fe.json', 'w'), indent=1)

# figure of the base profile hot spot at cruise
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig, ax = plt.subplots(2, 1, figsize=(12, 5.4))
for a, (p, t) in zip(ax, ((base, 'shipped (R1.0 fillets)'), (profile(fillet=2.5, fill_holes_near_horn=True), 'tweak: R2.5 fillets + horn windows closed'))):
    for P in getattr(p, 'geoms', [p]):
        a.fill(*P.exterior.xy, fc='#ccd', ec='k', lw=0.6)
        for i in P.interiors: a.fill(*i.xy, fc='w', ec='k', lw=0.6)
    a.set_aspect('equal'); a.set_title(t, fontsize=9)
for k, a in (('base_cruise', ax[0]), ('fillet2p5_closed_cruise', ax[1])):
    hx = out[k]['hot']['x']; a.plot(*hx, 'r*', ms=14); a.annotate(f"hot spot: {out[k]['hot']['s_down']:.1f} / {out[k]['hot']['s_up']:.1f} MPa", hx, (hx[0] + 3, hx[1] + 6), color='r', fontsize=9, arrowprops=dict(arrowstyle='->', color='r'))
plt.tight_layout(); plt.savefig(f'{HERE}/root_fitting_hotspot.png', dpi=110)
