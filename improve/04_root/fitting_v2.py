"""
Root fitting rev C.4 study: re-derived loads (loads.js -> loads.json), SIMP re-run over
geometry variants (Z depth, drive-arm length), materials PETG-CF / PA6-CF judged afterwards
(the stress field of a force-loaded linear-elastic isotropic part does not depend on E; only
the steel pin inserts' stiffness ratio does, negligibly).

python3 fitting_v2.py sweep        -> sweep.json (all variants x vf), plots
python3 fitting_v2.py old          -> stress of the CURRENT rev C.3 fitting under the new loads
"""
import sys, os, json, math
sys.path.insert(0, '/home/rscl/sopdu-wing/improve/04_root')
import numpy as np
import shapely
from shapely.geometry import Point, box as sbox
import gen_root_base as G
import topopt as T

HERE = '/home/rscl/sopdu-wing/improve/04_root'
L = json.load(open(f'{HERE}/loads.json'))['res']

# ------------------------------------------------------------------ materials (Bambu TDS, X-Y)
MAT = {
    # UTS_XY: Bambu PETG-CF TDS V2 35 +- 5 MPa, E 2460; density 1.25 (wingspec uses 1.30: kept for comparability)
    'PETG-CF': dict(uts=35.0, E=2460.0, rho=1.30e-3, rho_tds=1.25e-3),
    # Bambu PA6-CF TDS v2: dry 102 MPa / E 4430; Polymaker PA6-CF wet (5.3 % water) 54.7 MPa.
    # design value at ambient-humidity equilibrium (~2.35 % water, Bambu): 70 MPa (assumption)
    'PA6-CF': dict(uts=70.0, E=4430.0, rho=1.09e-3, rho_tds=1.09e-3, uts_wet=54.7),
}
FAT_RATIO = 0.30      # fatigue allowable = 0.30 x UTS at ~1e6 cycles (assumption, FDM polymer, R ~ -0.4)
SF_STATIC = 1.5       # ultimate factor on the limit gust case

# ------------------------------------------------------------------ load cases (from the sim)
def case(name, which):
    r = L[name][which]
    return dict(Mh=r['Mh'], V=r['V'], Fc=r['Fc'], Tq=r['Tq'])

CASES = {
    'F1 cruise down': case('cruise 12/±20/3.5/6', 'at_max'),
    'F2 cruise up': case('cruise 12/±20/3.5/6', 'at_min'),
    'S1 gust +3 (Ude 10, Kg .30)': case('cruise + gust +3 m/s', 'at_max'),
    'S2 gust -3': case('cruise + gust -3 m/s', 'at_min'),
}
FATIGUE = ('F1 cruise down', 'F2 cruise up')
STATIC = ('S1 gust +3 (Ude 10, Kg .30)', 'S2 gust -3')
OLD_CASES = {  # the rev C.3 design loads (gen_root.py) for reference
    'old down': dict(Mh=3100 + 10 * 24, V=10.0, Fc=3.0, Tq=0), 'old up': dict(Mh=-(3100 + 10 * 24), V=-10.0, Fc=3.0, Tq=0)}

XM = 0.5 * (G.X_SOCK0 + G.X_SOCK1)   # 24: centroid of the uniform shear on the socket


def set_geometry(arm=16.0, z0=-1.6, z1=10.4):
    G.EYE_X = -arm
    G.F_X0 = -arm - 3.0
    G.F_Z0, G.F_Z1 = z0, z1


def bcs_loads(g, cases=None):
    cases = cases or CASES
    nx_, nz_ = g.nc[:, 0], g.nc[:, 1]
    Zs = G.Zs
    pin_n = int(np.argmin(np.hypot(nx_, nz_ - Zs)))
    eye_n = int(np.argmin(np.hypot(nx_ - G.EYE_X, nz_ - Zs)))
    fixed = np.array(sorted([2 * pin_n, 2 * pin_n + 1, 2 * eye_n + 1]))
    zt = Zs + G.SOCK_R; zb = Zs - G.SOCK_R
    lines = []
    for zl in (zt, zb):
        zg = g.v0 + np.round((zl - g.v0) / g.h) * g.h
        lines.append(np.nonzero((np.abs(nz_ - zg) < 1e-6) & (nx_ >= G.X_SOCK0 - 1e-6) & (nx_ <= G.X_SOCK1 + 1e-6))[0])
    nodes = np.concatenate(lines)
    w = np.ones(len(nodes))
    w[np.isclose(nx_[nodes], G.X_SOCK0) | np.isclose(nx_[nodes], G.X_SOCK1)] = 0.5
    shape = (nx_[nodes] - XM) * w
    shape_M = shape / np.sum(shape * (nx_[nodes] - XM))
    unif = w / w.sum()
    out = {}
    for name, c in cases.items():
        F = np.zeros(g.ndof)
        Mc = c['Mh'] - c['V'] * XM            # couple so that the moment about the pivot is Mh
        F[2 * nodes + 1] += Mc * shape_M + c['V'] * unif
        F[2 * nodes] += c['Fc'] * unif
        out[name] = F
    bc_zone = (np.hypot(g.ec[:, 0], g.ec[:, 1] - Zs) < G.PIN_R + 0.3) | \
              (np.hypot(g.ec[:, 0] - G.EYE_X, g.ec[:, 1] - Zs) < G.EYE_HR + 0.3)
    return fixed, out, bc_zone


def verify_profile(prof, cases=None, h=0.125):
    g = G.fitting_grid(h)
    solid = T.rasterize(g, prof)
    Ee = np.where(solid, g.E, g.E * 1e-9)
    ef = G.fitting_efix(g)
    Ee = np.where(np.isfinite(ef), ef, Ee)
    fixed, cs, bc_zone = bcs_loads(g, cases)
    Us = T.solve(g, Ee, list(cs.values()), fixed)
    res, vms = {}, []
    for (name, _), U in zip(cs.items(), Us):
        vm, _ = T.von_mises(g, U)
        vm = np.where(solid, vm, 0.0)
        vms.append(vm)
        res[name] = dict(max_vm=float(vm.max()), max_vm_excl_bc=float(vm[~bc_zone].max()),
                         p999=float(np.percentile(vm[solid & ~bc_zone], 99.9)), max_disp=float(np.abs(U).max()))
    return g, solid, vms, res


def utilisation(res, mat):
    m = MAT[mat]
    fat = max(res[k]['max_vm_excl_bc'] for k in FATIGUE)
    sta = max(res[k]['max_vm_excl_bc'] for k in STATIC)
    return dict(fatigue_vm=fat, fatigue_allow=FAT_RATIO * m['uts'], static_vm=sta,
                static_allow=m['uts'] / SF_STATIC,
                U=max(fat / (FAT_RATIO * m['uts']), sta * SF_STATIC / m['uts']))


def run_variant(tag, arm, z0, z1, vfs):
    set_geometry(arm, z0, z1)
    g = G.fitting_grid(G.F_H)
    g.E = 3500.0
    design, solid, void = G.fitting_masks(g)
    fixed, cs, _ = bcs_loads(g)
    env = sbox(G.F_X0, G.F_Z0, G.F_X1, G.F_Z1)
    nd, holes = G.fitting_nondesign_2d(), G.fitting_holes_2d()
    rows = []
    for vf in vfs:
        fn = f"{G.CACHE}/{tag}_vf{vf:.3f}.npz"
        if os.path.exists(fn):
            x = np.load(fn)['x']; hist = None
        else:
            print(f"[{tag}] SIMP vf {vf}", flush=True)
            x, hist = T.simp(g, list(cs.values()), fixed, design, solid, void, vf, 0.75, penal=3.0, maxit=200,
                             tol=0.01, move=0.2, Efix=G.fitting_efix(g), verbose=False)
            np.savez(fn, x=x, c=hist['c'], vol=hist['vol'], change=hist['change'])
        prof = G.clean_profile(T.density_to_geometry(g, x, 0.5), nd, holes, env)
        _, _, _, res = verify_profile(prof)
        area = prof.area
        row = dict(tag=tag, arm=arm, z0=z0, z1=z1, vf=vf, area=area,
                   vf_final=prof.difference(nd).area / env.difference(nd).area,
                   res=res, util={m: utilisation(res, m) for m in MAT})
        rows.append(row)
        print(f"[{tag}] vf {vf:.2f} area {area:6.1f}  fat {row['util']['PETG-CF']['fatigue_vm']:5.1f}  "
              f"static {row['util']['PETG-CF']['static_vm']:5.1f} MPa  U(PETG) {row['util']['PETG-CF']['U']:.2f}  "
              f"U(PA6) {row['util']['PA6-CF']['U']:.2f}", flush=True)
    return rows


VARIANTS = {
    'A16_z12': (16.0, -1.6, 10.4),     # current envelope
    'A16_z15': (16.0, -3.1, 11.9),     # +3 mm deeper
    'A16_z18': (16.0, -4.6, 13.4),     # +6 mm deeper
    'A22_z12': (22.0, -1.6, 10.4),     # longer drive arm (same crank throw as the old +-30 deg/16 mm)
    'A22_z15': (22.0, -3.1, 11.9),
}

if __name__ == '__main__':
    os.makedirs(G.CACHE, exist_ok=True)
    mode = sys.argv[1] if len(sys.argv) > 1 else 'sweep'
    if mode == 'old':
        set_geometry(16.0, -1.6, 10.4)
        g = G.fitting_grid(0.25)
        x = np.load('/home/rscl/sopdu-wing/parts/_topopt_cache/fitting_z10.4_vf0.600_h0.250_r0.75.npz')['x']
        env = sbox(G.F_X0, G.F_Z0, G.F_X1, G.F_Z1)
        prof = G.clean_profile(T.density_to_geometry(g, x, 0.5), G.fitting_nondesign_2d(), G.fitting_holes_2d(), env)
        allc = dict(CASES); allc.update(OLD_CASES)
        _, _, _, res = verify_profile(prof, allc)
        out = dict(area=prof.area, res=res, util={m: utilisation(res, m) for m in MAT})
        json.dump(out, open(f'{HERE}/old_fitting_check.json', 'w'), indent=1)
        for k, v in res.items():
            print(f"{k:32s} max {v['max_vm']:6.2f}  excl ring {v['max_vm_excl_bc']:6.2f}  p99.9 {v['p999']:6.2f}")
        print(json.dumps(out['util'], indent=1))
    else:
        vfs = [float(v) for v in sys.argv[2].split(',')] if len(sys.argv) > 2 else [0.35, 0.45, 0.55, 0.65, 0.75]
        sel = sys.argv[3].split(',') if len(sys.argv) > 3 else list(VARIANTS)
        allrows = json.load(open(f'{HERE}/sweep.json')) if os.path.exists(f'{HERE}/sweep.json') else []
        for tag in sel:
            rows = run_variant(tag, *VARIANTS[tag], vfs)
            allrows = [r for r in allrows if not (r['tag'] == tag and r['vf'] in vfs)] + rows
        json.dump(allrows, open(f'{HERE}/sweep.json', 'w'), indent=1)
