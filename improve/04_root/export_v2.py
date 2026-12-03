"""Export a chosen SIMP result as STL + stress figure.
python3 export_v2.py TAG VF NAME   e.g.  python3 export_v2.py A16_z12 0.50 root_fitting_PA6CF
"""
import sys, json, os
sys.path.insert(0, '/home/rscl/sopdu-wing/improve/04_root')
import numpy as np
import trimesh
from shapely.geometry import box as sbox
import fitting_v2 as V
import gen_root_base as G
import topopt as T

HERE = V.HERE


def build(tag, vf):
    V.set_geometry(*V.VARIANTS[tag])
    g = G.fitting_grid(G.F_H)
    x = np.load(f"{G.CACHE}/{tag}_vf{vf:.3f}.npz")['x']
    env = sbox(G.F_X0, G.F_Z0, G.F_X1, G.F_Z1)
    prof = G.clean_profile(T.density_to_geometry(g, x, 0.5), G.fitting_nondesign_2d(), G.fitting_holes_2d(), env)
    R = float(os.environ.get('FILLET', '0'))
    if R > 0:   # local closing at the envelope -> socket step (X ~14..26): fatigue hot spot of every variant
        win = sbox(12.0, G.F_Z0 - 1, 28.0, G.F_Z1 + 1)
        loc = prof.intersection(win).buffer(R, quad_segs=32).buffer(-R, quad_segs=32).intersection(win.buffer(-0.01))
        prof = prof.union(loc).intersection(env.union(G.fitting_nondesign_2d())).difference(G.fitting_holes_2d()).buffer(0)
    return g, x, prof


def stress_fig(path, prof, title):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    gv, sv, vms, res = V.verify_profile(prof)
    names = list(res)
    fig, axs = plt.subplots(len(names), 1, figsize=(13, 2.6 * len(names)))
    ext = [gv.u0, gv.u0 + gv.nx * gv.h, gv.v0, gv.v0 + gv.ny * gv.h]
    for a, n, vm in zip(axs, names, vms):
        im = a.imshow(gv.grid(np.where(sv, vm, np.nan)), origin='lower', extent=ext, cmap='turbo', vmin=0,
                      vmax=max(5, res[n]['max_vm_excl_bc']))
        plt.colorbar(im, ax=a, fraction=0.02, label='vM MPa')
        a.set_aspect('equal'); a.set_title(f"{n}: max {res[n]['max_vm_excl_bc']:.1f} MPa (excl. 0.3 mm pin/eye ring)", fontsize=9)
    fig.suptitle(title, fontsize=10)
    plt.tight_layout(); plt.savefig(path, dpi=100); plt.close(fig)
    return res


if __name__ == '__main__':
    tag, vf, name = sys.argv[1], float(sys.argv[2]), sys.argv[3]
    mat = 'PA6-CF' if 'PA6' in name else 'PETG-CF'
    g, x, prof = build(tag, vf)
    wp = G.make_fitting(prof)
    G.OUTDIR = HERE
    p, m = G.export(wp, f"{name}.stl")
    res = stress_fig(f"{HERE}/{name}_stress.png", prof, f"{name}: {tag} vf {vf}  (X-Z profile, 10 mm thick)")
    info = dict(tag=tag, vf=vf, material=mat, arm=V.VARIANTS[tag][0], z_env=V.VARIANTS[tag][1:],
                volume_mm3=round(m.volume, 1), mass_g=round(m.volume * V.MAT[mat]['rho'], 3),
                mass_g_tds_density=round(m.volume * V.MAT[mat]['rho_tds'], 3),
                watertight=bool(m.is_watertight), bodies=len(m.split(only_watertight=False)),
                bbox=np.round(m.bounds, 2).tolist(), stress=res, util=V.utilisation(res, mat),
                util_other={k: V.utilisation(res, k) for k in V.MAT})
    if mat == 'PA6-CF':   # saturated-wet check
        u = V.utilisation(res, mat); w = V.MAT[mat]['uts_wet']
        info['util_wet_saturated'] = max(u['fatigue_vm'] / (V.FAT_RATIO * w), u['static_vm'] * V.SF_STATIC / w)
    d = json.load(open(f"{HERE}/exports.json")) if os.path.exists(f"{HERE}/exports.json") else {}
    d[name] = info
    json.dump(d, open(f"{HERE}/exports.json", 'w'), indent=1)
    print(json.dumps({k: v for k, v in info.items() if k != 'stress'}, indent=1))
