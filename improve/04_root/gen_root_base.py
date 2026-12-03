"""
SOPDU wing -- rigid wing root (PETG-CF / PA6-CF), REV C: generative (SIMP) design.
Generates, in the GLOBAL wing frame (see wingspec.py):
  root_fitting.stl  -- hinge knuckle + spar socket + drive horn, 2.5D topology-optimised
                       X-Z profile, constant 10 mm thick (Y -5..+5)
  root_rib.stl      -- root rib X 40..43.6, topology-optimised Y-Z profile, REV C snap slot
  root_preview.png, ../out/topopt_root_fitting.png, ../out/topopt_root_rib.png
  revC_rigid.json (keys root_fitting / root_rib; gen_hardware.py adds the collars + tip plug)

PRINT ORIENTATION (rev C):
  root_fitting : lying on its Y = -5 face (profile plane X-Z parallel to the bed). Every
                 topology hole and the pivot / pushrod bores are vertical through-holes; the
                 only horizontal feature is the spar socket (axis X) whose bore is a teardrop
                 pointing +Y (up in print), truncated at Y = +3.4 (1.6 mm roof). No supports.
  root_rib     : standing on its inboard X = 40 face (profile plane Y-Z parallel to the bed),
                 as in rev B. Snap slot + relief groove open upward. No supports.
Both are pure 2.5D extrusions, so in-plane (profile) overhangs never occur.
"""
import sys, math, json, os
sys.path.insert(0, '/home/rscl/sopdu-wing')
sys.path.insert(0, '/home/rscl/sopdu-wing/improve/04_root')
import numpy as np
import cadquery as cq
import trimesh
import shapely
from shapely.geometry import Point, Polygon, box as sbox
import wingspec as W
import topopt as T

OUTDIR = '/home/rscl/sopdu-wing/improve/04_root'
OUT = OUTDIR
CACHE = f'{OUTDIR}/_topopt_cache'
os.makedirs(CACHE, exist_ok=True)

# ---------------------------------------------------------------- material / limits
E_PETG_CF = 3500.0       # MPa, in-plane (printed, 100 % infill)
NU = 0.35
SIG_ALLOW = 20.0         # MPa: PETG-CF ~45-50 static / 2.3 fatigue safety
MIN_MEMBER = 1.2         # mm (3 lines of 0.4)
FILLET_R = 1.0           # mm, minimum re-entrant corner radius after thresholding
RHO = W.PETG_CF_DENSITY  # g/mm^3

CLR = 0.2
Zs = W.SPAR_Z                     # 4.4
SOCK_D = W.ROOT_SOCKET_BORE       # 6.1
SOCK_R = SOCK_D / 2
X_SOCK0 = W.SPAR_X0               # 8
X_SOCK1 = W.SPAR_X0 + W.SPAR_SOCKET_DEPTH   # 40
assert abs(X_SOCK1 - W.ROOT_RIB_X) < 1e-9


def circ(c, r, n=64):
    return [(c[0] + r * math.cos(2 * math.pi * k / n), c[1] + r * math.sin(2 * math.pi * k / n)) for k in range(n)]


def teardrop_u(r, u_cut, n=48):
    """2D teardrop with its peak toward +u, truncated by a flat at u = u_cut. (u, v), CCW."""
    pts = []
    for k in range(n + 1):
        a = math.radians(45) + math.radians(270) * k / n
        pts.append((r * math.cos(a), r * math.sin(a)))
    apex = r * math.sqrt(2)
    if u_cut < apex:
        w = apex - u_cut
        pts += [(u_cut, -w), (u_cut, w)]
    else:
        pts.append((apex, 0.0))
    return pts


def teardrop_halfwidth_plus(r, u_cut, dv):
    """+u extent of the truncated teardrop at offset dv from its centre."""
    if abs(dv) >= r * math.sqrt(2):
        return 0.0
    circle = math.sqrt(max(r * r - dv * dv, 0.0)) if abs(dv) < r else 0.0
    line = r * math.sqrt(2) - abs(dv) if abs(dv) <= r / math.sqrt(2) else circle
    return min(max(circle, line), u_cut)


# ================================================================ ROOT FITTING
FT = 10.0                          # constant thickness (Y -5..+5): one flat bed face
PIN_R = (W.PIVOT_PIN_D + CLR) / 2  # 1.6
KN_R = PIN_R + 1.6                 # knuckle ring (non-design) R 3.2
EYE_X = W.DRIVE_ARM_X              # -16
EYE_HR = W.PUSHROD_HOLE_D / 2      # 1.0
EYE_R = EYE_HR + 1.6               # 2.6
SOCK_WALL = 1.6
SOCK_ZB, SOCK_ZT = Zs - SOCK_R - SOCK_WALL, Zs + SOCK_R + SOCK_WALL     # -0.25 .. 9.05
SOCK_TD_CUT = FT / 2 - 1.6         # teardrop flat at Y = +3.4 -> 1.6 roof in print
F_X0, F_X1, F_Z0, F_Z1 = -19.0, 40.0, -1.6, 10.4     # design envelope = rev B body (Z 11.9 envelope tried: passes at vf 0.55 but 4 % heavier)
F_H = 0.25

FIT_VFS = (0.40, 0.45, 0.50, 0.55, 0.60, 0.65)
M_ROOT = 3100.0                    # N*mm, 5 Hz root bending moment (ANALYSIS.md)
V_AERO = 10.0                      # N, aero resultant (3.1 N*m / ~0.3 m span arm)
F_CENT = 3.0                       # N, outboard (flapping centripetal, 45 g at 0.25 m, 16 rad/s)


E_PIN = 200000.0                   # steel pivot pin / pushrod bolt modelled inside the bores
SOCK_END_WALL = 1.6                # solid socket bottom: spar end stop at X=8


def fitting_nondesign_2d():
    sock = sbox(X_SOCK0 - SOCK_END_WALL, SOCK_ZB, X_SOCK1, SOCK_ZT)
    return shapely.union_all([sock, Point(0, Zs).buffer(KN_R, 64), Point(EYE_X, Zs).buffer(EYE_R, 64)])


def fitting_holes_2d():
    return shapely.union_all([Point(0, Zs).buffer(PIN_R, 64), Point(EYE_X, Zs).buffer(EYE_HR, 64)])


def fitting_grid(h):
    nx = int(round((F_X1 - F_X0) / h)); ny = int(round((F_Z1 - F_Z0) / h))
    g = T.Grid(F_X0, F_Z0, h, nx, ny, E=E_PETG_CF, nu=NU)
    x, z = g.ec[:, 0], g.ec[:, 1]
    t = np.full(g.ne, FT)
    insock = (x > X_SOCK0) & (x < X_SOCK1) & (np.abs(z - Zs) < SOCK_R * math.sqrt(2))
    for e in np.nonzero(insock)[0]:
        dz = z[e] - Zs
        wm = math.sqrt(max(SOCK_R ** 2 - dz * dz, 0.0))
        wp = teardrop_halfwidth_plus(SOCK_R, SOCK_TD_CUT, dz)
        t[e] = FT - wm - wp
    g.t = t
    return g


def fitting_bcs_loads(g):
    nx_, nz_ = g.nc[:, 0], g.nc[:, 1]
    # pivot = hinge: ONE node at the pin centre (pin is a steel insert, free to rotate);
    # pushrod = Z roller: ONE node at the bolt centre.  -> statically determinate, as the mechanism.
    pin_n = int(np.argmin(np.hypot(nx_, nz_ - Zs)))
    eye_n = int(np.argmin(np.hypot(nx_ - EYE_X, nz_ - Zs)))
    fixed = np.array(sorted([2 * pin_n, 2 * pin_n + 1, 2 * eye_n + 1]))
    # spar -> socket: linear bearing couple along X 8..40 on the bore top & bottom node lines
    zt = Zs + SOCK_R; zb = Zs - SOCK_R
    lines = []
    for zl in (zt, zb):
        zg = g.v0 + np.round((zl - g.v0) / g.h) * g.h
        lines.append(np.nonzero((np.abs(nz_ - zg) < 1e-6) & (nx_ >= X_SOCK0 - 1e-6) & (nx_ <= X_SOCK1 + 1e-6))[0])
    nodes = np.concatenate(lines)
    xm = 0.5 * (X_SOCK0 + X_SOCK1)
    w = np.ones(len(nodes))
    w[np.isclose(nx_[nodes], X_SOCK0) | np.isclose(nx_[nodes], X_SOCK1)] = 0.5
    shape = (nx_[nodes] - xm) * w
    shape_M = shape / np.sum(shape * (nx_[nodes] - xm))       # unit moment
    unif = w / w.sum()
    cases = {}
    for name, s in (("downstroke (+M, lift up)", +1), ("upstroke (-M, load down)", -1)):
        F = np.zeros(g.ndof)
        F[2 * nodes + 1] += s * M_ROOT * shape_M + s * V_AERO * unif
        F[2 * nodes] += F_CENT * unif
        cases[name] = F
    bc_zone = (np.hypot(g.ec[:, 0], g.ec[:, 1] - Zs) < PIN_R + 0.3) | \
              (np.hypot(g.ec[:, 0] - EYE_X, g.ec[:, 1] - Zs) < EYE_HR + 0.3)
    return fixed, cases, bc_zone


def fitting_masks(g):
    nd = T.rasterize(g, fitting_nondesign_2d())
    holes = T.rasterize(g, fitting_holes_2d())
    solid = nd & ~holes
    void = holes.copy()
    design = ~solid & ~void
    return design, solid, void


def fitting_efix(g):
    holes = T.rasterize(g, fitting_holes_2d())
    return np.where(holes, E_PIN, np.nan)


# ================================================================ ROOT RIB
RIB_X0 = W.ROOT_RIB_X              # 40, inboard face (print bed)
RIB_T = 3.6
SNAP = W.ROOT_SNAP_RELIEF          # x 42.6, w 0.9, h 0.65, slot_h 1.05
SLOT_Z0 = -0.05
SLOT_Z1 = SLOT_Z0 + SNAP["slot_h"]                 # 1.0
SLOT_X0 = W.P1_INBOARD_X                           # 41.6 (back wall 1.6)
SLOT_Y0 = 3.0
GROOVE_X0, GROOVE_X1 = SNAP["x"] - SNAP["w"] / 2, SNAP["x"] + SNAP["w"] / 2    # 42.15 .. 43.05
GROOVE_Z1 = SLOT_Z1 + SNAP["h"]                    # 1.65
LIP_LO = 1.2                                       # lower lip (3 lines)
LIP_UP_OVER_GROOVE = 1.2                           # material above the relief groove
RIB_ZB = SLOT_Z0 - LIP_LO                          # -1.25
RIB_LIP_TOP = GROOVE_Z1 + LIP_UP_OVER_GROOVE       # 2.85
NOSE_R = SOCK_R + 1.75                             # 4.8 ring round the 6.1 spar bore
Y_TE = W.chord(W.ROOT_RIB_X)                       # 210
R_ZTOP0 = Zs + NOSE_R + 0.05                       # 9.25 design envelope top at the spar
R_H = 0.3
RIB_VF, RIB_RMIN = 0.30, 1.2   # 0.35 tried: +4 % area, 16 % stiffer; loads are tiny -> lighter wins
P_AERO = 148e-6                                    # N/mm^2 (148 Pa)
TRIB = 11.0                                        # mm of P1 root strip carried by the rib (half vein pitch)
A_INERT = 21.5e3                                   # mm/s^2 at X=42 mm (5 Hz, +-30 deg)
PRETENSION = 0.05                                  # N/mm (50 N/m)


def rib_ztop(y):
    return R_ZTOP0 - (R_ZTOP0 - RIB_LIP_TOP) * np.clip(y / Y_TE, 0, 1)


def rib_envelope_2d():
    ys = np.linspace(0, Y_TE, 200)
    pts = [(0.0, RIB_ZB)] + [(Y_TE, RIB_ZB)] + [(y, float(rib_ztop(y))) for y in ys[::-1]]
    return Polygon(pts).union(Point(0, Zs).buffer(NOSE_R, 64)).buffer(0)


def rib_nondesign_2d():
    lips = sbox(0.0, RIB_ZB, Y_TE, RIB_LIP_TOP)
    return lips.union(Point(0, Zs).buffer(NOSE_R, 64))


def rib_bore_2d():
    return Point(0, Zs).buffer(SOCK_R, 64)


def rib_grid(h):
    y0 = -5.0
    nx = int(round((Y_TE + 0.1 - y0) / h)); ny = int(round((R_ZTOP0 - RIB_ZB) / h))
    g = T.Grid(y0, RIB_ZB, h, nx, ny, E=E_PETG_CF, nu=NU)
    y, z = g.ec[:, 0], g.ec[:, 1]
    t = np.full(g.ne, RIB_T)
    inslot = (y >= SLOT_Y0) & (z >= SLOT_Z0) & (z <= SLOT_Z1)
    t[inslot] = SLOT_X0 - RIB_X0                                   # back wall 1.6
    ingroove = (y >= SLOT_Y0) & (z > SLOT_Z1) & (z <= GROOVE_Z1)
    t[ingroove] = RIB_T - SNAP["w"]                                # 2.7
    g.t = t
    return g


def rib_masks(g):
    env = T.rasterize(g, rib_envelope_2d())
    nd = T.rasterize(g, rib_nondesign_2d())
    bore = T.rasterize(g, rib_bore_2d())
    solid = nd & ~bore
    void = bore | ~env
    design = ~solid & ~void
    return design, solid, void


def rib_bcs_loads(g):
    ny_, nz_ = g.nc[:, 0], g.nc[:, 1]
    r = np.hypot(ny_, nz_ - Zs)
    sup = np.nonzero(r <= SOCK_R + 0.31)[0]
    fixed = np.unique(np.concatenate([2 * sup, 2 * sup + 1]))
    zl = g.v0 + np.round((0.5 * (SLOT_Z0 + SLOT_Z1) - g.v0) / g.h) * g.h
    nodes = np.nonzero((np.abs(nz_ - zl) < 1e-6) & (ny_ >= SLOT_Y0 - 1e-6) & (ny_ <= Y_TE + 1e-6))[0]
    w = P_AERO * TRIB * (Y_TE - SLOT_Y0) / len(nodes)
    cases, body = {}, []
    for name, s in (("downstroke (+Z)", +1), ("upstroke (-Z)", -1)):
        F = np.zeros(g.ndof); F[2 * nodes + 1] = s * w
        cases[name] = F
        body.append((0.0, s * RHO * 1e-3 * A_INERT * 1e-3))   # g/mm^3 -> kg/mm^3 ; mm/s^2 -> m/s^2 => N/mm^3
    bc_zone = np.hypot(g.ec[:, 0], g.ec[:, 1] - Zs) < SOCK_R + 0.6
    return fixed, cases, body, bc_zone


# ================================================================ shared pipeline
def clean_profile(geom_topo, nondesign, holes, envelope):
    """min-member opening, union exact non-design shapes, remove tiny holes/slits, cut holes."""
    r = MIN_MEMBER / 2
    g = geom_topo.intersection(envelope)
    g = g.buffer(-r, quad_segs=16).buffer(r, quad_segs=16)          # opening: kills members < 1.2
    g = shapely.union_all([g, nondesign])
    g = g.buffer(FILLET_R, quad_segs=16).buffer(-FILLET_R, quad_segs=16)   # closing: >= R1.0 fillet in every
                                                                           # re-entrant corner (fatigue), no slits
    g = g.intersection(envelope.union(nondesign))
    # drop islands (keep the body connected to the non-design regions) and tiny holes
    parts = list(getattr(g, "geoms", [g]))
    parts = [p for p in parts if p.intersects(nondesign)]
    out = []
    for p in parts:
        ints = [i for i in p.interiors if Polygon(i).area > 1.0 and
                Polygon(i).buffer(-0.45).area > 0]                  # holes need >= 0.9 mm clear width
        out.append(Polygon(p.exterior, ints))
    g = shapely.union_all(out).difference(holes)
    return g.simplify(0.01).buffer(0)


def width_check(geom, holes_exact):
    """area of material thinner than MIN_MEMBER (opening residue), excluding the exact
    non-design walls around holes (rings) which are sized separately."""
    r = MIN_MEMBER / 2 - 0.01
    resid = geom.difference(geom.buffer(-r, quad_segs=16).buffer(r, quad_segs=16))
    return resid.area


def verify(gridfn, h, geom, bcfn, efix=None, body=None):
    g = gridfn(h)
    solid = T.rasterize(g, geom)
    Ee = np.where(solid, g.E, g.E * 1e-9)
    if efix is not None:
        ef = efix(g)
        Ee = np.where(np.isfinite(ef), ef, Ee)
    out = bcfn(g)
    fixed, cases, bc_zone = out[0], out[1], out[-1]
    loads = list(cases.values())
    if body is not None:
        b = out[2]
        loads = [F + g.body_load(solid.astype(float), bb) for F, bb in zip(loads, b)]
    Us = T.solve(g, Ee, loads, fixed)
    res = {}
    vms = []
    for (name, _), U in zip(cases.items(), Us):
        vm, _ = T.von_mises(g, U)
        vm = np.where(solid, vm, 0.0)
        vms.append(vm)
        res[name] = dict(max_vm=float(vm.max()), max_vm_excl_bc=float(vm[~bc_zone].max()),
                         p999_vm=float(np.percentile(vm[solid], 99.9)),
                         max_disp=float(np.abs(U).max()))
    return g, solid, np.max(vms, 0), res


def to_cq_extrude(geom, plane, origin, length, both=False):
    """extrude a shapely (Multi)Polygon on a named cq plane; holes cut as separate prisms."""
    solid = None
    for P in getattr(geom, "geoms", [geom]):
        ext = list(P.exterior.coords)[:-1]
        wp = cq.Workplane(plane, origin=origin).polyline(ext).close()
        s = wp.extrude(length, both=both)
        for I in P.interiors:
            hp = list(I.coords)[:-1]
            hcut = cq.Workplane(plane, origin=origin).polyline(hp).close().extrude(length * 1.5 if not both else length + 1, both=both)
            if not both:
                hcut = hcut.translate(tuple(-0.25 * length * np.array(cq.Plane.named(plane).zDir.toTuple())))
            s = s.cut(hcut)
        solid = s if solid is None else solid.union(s)
    return solid


def run_topopt(tag, grid, design, solid, void, loads, fixed, vf, rmin, body=None, maxit=200, Efix=None, move=0.2):
    fn = f"{CACHE}/{tag}_vf{vf:.3f}_h{grid.h:.3f}_r{rmin:.2f}" + ("" if move == 0.2 else f"_m{move:.2f}") + ".npz"
    if os.path.exists(fn):
        d = np.load(fn)
        return d["x"], dict(c=list(d["c"]), vol=list(d["vol"]), change=list(d["change"]))
    print(f"[{tag}] SIMP vf={vf} ne={grid.ne} design={design.sum()}", flush=True)
    x, hist = T.simp(grid, loads, fixed, design, solid, void, vf, rmin, penal=3.0, maxit=maxit,
                     tol=0.01, move=move, body=body, Efix=Efix)
    np.savez(fn, x=x, c=hist["c"], vol=hist["vol"], change=hist["change"])
    return x, hist


# ---------------------------------------------------------------- fitting driver
def design_fitting():
    g = fitting_grid(F_H)
    design, solid, void = fitting_masks(g)
    fixed, cases, _ = fitting_bcs_loads(g)
    env = sbox(F_X0, F_Z0, F_X1, F_Z1)
    nd, holes = fitting_nondesign_2d(), fitting_holes_2d()
    log = []
    for vf in FIT_VFS:
        x, hist = run_topopt(f"fitting_z{F_Z1:.1f}", g, design, solid, void, list(cases.values()), fixed, vf, rmin=0.75,
                             Efix=fitting_efix(g))
        topo = T.density_to_geometry(g, x, 0.5)
        prof = clean_profile(topo, nd, holes, env)
        gv, sv, vm, res = verify(fitting_grid, 0.125, prof, fitting_bcs_loads, efix=fitting_efix)
        dom_area = env.difference(nd).area
        vf_real = prof.difference(nd).area / dom_area
        worst = max(r["max_vm_excl_bc"] for r in res.values())
        log.append(dict(vf_target=vf, vf_final=vf_real, area=prof.area, max_vm_excl_bc=worst,
                        cases=res, thin_area=width_check(prof, holes)))
        print(f"[fitting] vf {vf:.2f}: final vf {vf_real:.3f}, area {prof.area:.1f} mm2, "
              f"max vM (excl. pin/eye contact ring) {worst:.1f} MPa; "
              + "; ".join(f"{k}: max {r['max_vm']:.1f} / excl {r['max_vm_excl_bc']:.1f} / p99.9 {r['p999_vm']:.1f}"
                          for k, r in res.items()), flush=True)
        if worst <= SIG_ALLOW:
            break
    def extra(a):
        a.add_patch(__import__("matplotlib").patches.Rectangle((X_SOCK0, Zs - SOCK_R), X_SOCK1 - X_SOCK0, 2 * SOCK_R,
                    fc="none", ec="r", ls="--", lw=0.8))
        a.text(24, Zs, "spar socket (bore along X)", color="r", ha="center", va="center", fontsize=8)
    vm_mask = sv & (vm > 0)
    T.plot_result(f"{OUT}/topopt_root_fitting.png", g, x, hist,
                  f"root_fitting X-Z (vf target {vf:.2f}, final {log[-1]['vf_final']:.3f})",
                  geom=prof, extra=[extra], vm=None, vm_mask=None)
    # stress panel on the fine verification grid
    _stress_panel(f"{OUT}/topopt_root_fitting.png", gv, vm, sv, "root_fitting", log[-1])
    return prof, log, hist


def _stress_panel(path, g, vm, solid, name, info):
    """overwrite panel 3 of the topopt figure with the verification stress map (fine grid)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from PIL import Image
    ext = [g.u0, g.u0 + g.nx * g.h, g.v0, g.v0 + g.ny * g.h]
    asp = (ext[1] - ext[0]) / (ext[3] - ext[2])
    fig = plt.figure(figsize=(16, max(2.4, 16 / asp + 1.2)))
    a = fig.add_subplot(1, 1, 1)
    im = a.imshow(g.grid(np.where(solid, vm, np.nan)), origin="lower", extent=ext, cmap="turbo",
                  vmin=0, vmax=max(SIG_ALLOW, np.nanmax(np.where(solid, vm, np.nan))))
    plt.colorbar(im, ax=a, fraction=0.02, label="von Mises MPa")
    a.set_aspect("equal")
    a.set_title(f"{name}: re-analysis of the final (thresholded, smoothed) geometry, envelope of both stroke cases; "
                f"max {max(r['max_vm'] for r in info['cases'].values()):.1f} MPa, "
                f"max excl. 0.3 mm pin/bore interface ring {info['max_vm_excl_bc']:.1f} MPa (allow {SIG_ALLOW:.0f})", fontsize=9)
    plt.tight_layout()
    tmp = path.replace(".png", "_stress.png")
    plt.savefig(tmp, dpi=110); plt.close(fig)
    A, B = Image.open(path).convert("RGB"), Image.open(tmp).convert("RGB")
    B = B.resize((A.width, int(B.height * A.width / B.width)))
    C = Image.new("RGB", (A.width, A.height + B.height), "white")
    C.paste(A, (0, 0)); C.paste(B, (0, A.height)); C.save(path)
    os.remove(tmp)


def make_fitting(prof):
    part = to_cq_extrude(prof, "XZ", (0, 0, 0), FT / 2, both=True)
    # spar socket: teardrop toward +Y (up in print), flat roof at Y=+3.4
    td = teardrop_u(SOCK_R, SOCK_TD_CUT)
    part = part.cut(cq.Workplane("YZ", origin=(X_SOCK0, 0, 0)).polyline([(u, Zs + v) for u, v in td]).close()
                    .extrude(X_SOCK1 - X_SOCK0 + 1))
    cone = cq.Solid.makeCone(SOCK_R, SOCK_R + 0.5, 0.5, pnt=cq.Vector(X_SOCK1 - 0.5, 0, Zs), dir=cq.Vector(1, 0, 0))
    part = part.cut(cq.Workplane().add(cone))                                          # entry chamfer
    part = part.cut(cq.Workplane("XY", origin=(X_SOCK0 + 1.0, 0, Zs)).circle(0.6).extrude(10))   # glue vent
    # bed-side and top edge chamfer of the pivot / pushrod bores (vertical in print)
    return part


# ---------------------------------------------------------------- rib driver
def design_rib():
    g = rib_grid(R_H)
    design, solid, void = rib_masks(g)
    fixed, cases, body, _ = rib_bcs_loads(g)
    env = rib_envelope_2d()
    nd, holes = rib_nondesign_2d(), rib_bore_2d()
    vf, rmin = RIB_VF, RIB_RMIN
    x, hist = run_topopt("rib", g, design, solid, void, list(cases.values()), fixed, vf, rmin=rmin, body=body,
                         move=0.1, maxit=300)
    topo = T.density_to_geometry(g, x, 0.5)
    prof = clean_profile(topo, nd, holes, env)
    gv, sv, vm, res = verify(rib_grid, 0.2, prof, rib_bcs_loads, body=True)
    vf_real = prof.difference(nd).area / env.difference(nd).area
    info = dict(vf_target=vf, vf_final=vf_real, area=prof.area, cases=res,
                max_vm_excl_bc=max(r["max_vm_excl_bc"] for r in res.values()),
                thin_area=width_check(prof, holes))
    print(f"[rib] vf {vf}: final {vf_real:.3f}; " + "; ".join(
        f"{k}: max vM {r['max_vm']:.3f} MPa, max disp {r['max_disp']:.3f} mm" for k, r in res.items()), flush=True)
    T.plot_result(f"{OUT}/topopt_root_rib.png", g, x, hist,
                  f"root_rib Y-Z (vf target {vf:.2f}, final {vf_real:.3f})", geom=prof)
    _stress_panel(f"{OUT}/topopt_root_rib.png", gv, vm, sv, "root_rib", info)
    return prof, info, hist


def make_rib(prof):
    rib = to_cq_extrude(prof, "YZ", (RIB_X0, 0, 0), RIB_T)
    slot = (cq.Workplane("XY").box(10, Y_TE + 10 - SLOT_Y0, SLOT_Z1 - SLOT_Z0, centered=False)
            .translate((SLOT_X0, SLOT_Y0, SLOT_Z0)))
    groove = (cq.Workplane("XY").box(GROOVE_X1 - GROOVE_X0, Y_TE + 10 - SLOT_Y0, GROOVE_Z1 - SLOT_Z1 + 0.01, centered=False)
              .translate((GROOVE_X0, SLOT_Y0, SLOT_Z1 - 0.01)))
    return rib.cut(slot).cut(groove)


def rib_out_of_plane(prof):
    """Worst-case bound: the whole 50 N/m fabric pretension (outboard, X) reacted by the rib
    as a cantilever from the spar bore, bending about Z (weak axis, 3.6 mm deep in X)."""
    worst = 0.0; at = None
    for y in np.arange(SLOT_Y0 + 2, Y_TE - 5, 2.0):
        sec = prof.intersection(sbox(y - 1e-3, -50, y + 1e-3, 50))
        zs = []
        for G in getattr(sec, "geoms", [sec]):
            if G.is_empty: continue
            b = G.bounds; zs.append((b[1], b[3]))
        # second moment about the X-centroid; slot reduces depth to the back wall
        I = 0.0; A = 0.0; Ax = 0.0
        parts = []
        for z0, z1 in zs:
            for a0, a1, d0, d1 in ((z0, min(z1, SLOT_Z0), RIB_X0, RIB_X0 + RIB_T),
                                   (max(z0, SLOT_Z0), min(z1, SLOT_Z1), RIB_X0, SLOT_X0),
                                   (max(z0, SLOT_Z1), min(z1, GROOVE_Z1), RIB_X0, RIB_X0 + RIB_T - SNAP["w"]),
                                   (max(z0, GROOVE_Z1), z1, RIB_X0, RIB_X0 + RIB_T)):
                if a1 > a0:
                    parts.append((a1 - a0, d0, d1))
        for hh, d0, d1 in parts:
            A += hh * (d1 - d0); Ax += hh * (d1 - d0) * 0.5 * (d0 + d1)
        xc = Ax / A
        for hh, d0, d1 in parts:
            I += hh * ((d1 - xc) ** 3 - (d0 - xc) ** 3) / 3
        c = max(xc - RIB_X0, RIB_X0 + RIB_T - xc)
        M = PRETENSION * (Y_TE - y) ** 2 / 2
        s = M * c / I
        if s > worst:
            worst, at = s, y
    return worst, at


# ================================================================ export / check
def export(wp, name):
    path = f"{OUTDIR}/{name}"
    cq.exporters.export(wp, path, tolerance=0.01, angularTolerance=0.1)
    m = trimesh.load(path)
    if not m.is_watertight or len(m.split(only_watertight=False)) != 1:
        import manifold3d as mf
        mm = mf.Manifold(mf.Mesh(np.asarray(m.vertices, np.float32), np.asarray(m.faces, np.uint32)))
        o = mm.to_mesh()
        m = trimesh.Trimesh(o.vert_properties[:, :3], o.tri_verts)
        m.export(path)
    return path, m


def preview(meshes, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    fig = plt.figure(figsize=(16, 9))
    views = [(25, -60, "iso (fitting + rib)", None),
             (90, -90, "top (XY)", None),
             (0, -90, "side (XZ), fitting", (-20, 45)),
             (20, -130, "iso close-up, fitting", (-20, 45))]
    cols = {"fit": (0.25, 0.25, 0.28), "rib": (0.35, 0.45, 0.55)}
    for i, (el, az, title, xl) in enumerate(views):
        ax = fig.add_subplot(2, 2, i + 1, projection="3d")
        for k, m in meshes.items():
            if xl is not None and k == "rib":
                continue
            ln = m.face_normals
            shade = 0.45 + 0.55 * np.clip(ln @ np.array([0.3, -0.4, 0.85]), 0, 1)
            c = np.array(cols[k])[None, :] * shade[:, None] + 0.15
            pc = Poly3DCollection(m.vertices[m.faces], facecolors=np.clip(c, 0, 1), edgecolor="none")
            ax.add_collection3d(pc)
        if xl is None:
            lo, hi = np.array([-20, -10, -5]), np.array([50, 215, 12])
        else:
            lo, hi = np.array([xl[0], -10, -5]), np.array([xl[1], 10, 12])
        ax.set_xlim(lo[0], hi[0]); ax.set_ylim(lo[1], hi[1]); ax.set_zlim(lo[2], hi[2])
        ax.set_box_aspect(hi - lo)
        ax.view_init(el, az); ax.set_title(title)
        ax.set_xlabel("X span"); ax.set_ylabel("Y chord"); ax.set_zlabel("Z")
    plt.tight_layout()
    plt.savefig(path, dpi=110)
    plt.close(fig)


if __name__ == "__main__":
    before = {}
    for n in ("root_fitting", "root_rib"):
        p = f"/home/rscl/backup_revB2/parts/{n}.stl"
        if os.path.exists(p):
            before[n] = round(trimesh.load(p).volume * RHO, 3)
    report = {}
    prof_f, log_f, _ = design_fitting()
    prof_r, info_r, _ = design_rib()
    oop, oop_y = rib_out_of_plane(prof_r)
    meshes = {}
    for name, wp, key, info in (("root_fitting.stl", make_fitting(prof_f), "fit", log_f[-1]),
                                ("root_rib.stl", make_rib(prof_r), "rib", info_r)):
        p, m = export(wp, name)
        meshes[key] = m
        nb = len(m.split(only_watertight=False))
        stem = name[:-4]
        report[stem] = dict(
            mass_g=round(m.volume * RHO, 3), mass_before_g=before.get(stem), volume_mm3=round(m.volume, 1),
            watertight=bool(m.is_watertight), bodies=nb,
            bbox_min=np.round(m.bounds[0], 3).tolist(), bbox_max=np.round(m.bounds[1], 3).tolist(),
            volfrac_target=info["vf_target"], volfrac_final_design_region=round(info["vf_final"], 3),
            max_vm_MPa={k: round(v["max_vm"], 3) for k, v in info["cases"].items()},
            max_vm_excl_contact_ring_MPa={k: round(v["max_vm_excl_bc"], 3) for k, v in info["cases"].items()},
            p99_9_vm_MPa={k: round(v["p999_vm"], 3) for k, v in info["cases"].items()},
            max_disp_mm={k: round(v["max_disp"], 4) for k, v in info["cases"].items()},
            thin_material_area_mm2=round(info["thin_area"], 3),
            allow_MPa=SIG_ALLOW)
        print(f"{name}: watertight={m.is_watertight} bodies={nb} bbox {np.round(m.bounds,2).tolist()} "
              f"vol={m.volume:.0f} mm3 mass={m.volume*RHO:.2f} g (before {before.get(stem)})")
    report["root_fitting"]["volfrac_iterations"] = [
        dict(vf_target=l["vf_target"], vf_final=round(l["vf_final"], 3), max_vm_excl_contact_ring=round(l["max_vm_excl_bc"], 2))
        for l in log_f]
    report["root_fitting"]["loads"] = dict(M_root_Nmm=M_ROOT, V_aero_N=V_AERO, F_centripetal_N=F_CENT,
                                           pushrod_reaction_N=round(M_ROOT / abs(EYE_X), 1),
                                           pin_bearing_MPa=round((M_ROOT / abs(EYE_X) + V_AERO) / (2 * PIN_R * FT), 2),
                                           eye_bearing_MPa=round(M_ROOT / abs(EYE_X) / (2 * EYE_HR * FT), 2))
    report["root_fitting"]["print"] = "lying on the Y=-5 face (profile X-Z on the bed); socket teardrop points +Y; no supports; 100% infill"
    report["root_rib"]["print"] = "standing on the inboard X=40 face (profile Y-Z on the bed); no supports"
    report["root_rib"]["loads"] = dict(p_Pa=148, tributary_mm=TRIB, inertia_m_s2=A_INERT / 1e3,
                                       pretension_out_of_plane_bound_MPa=round(oop, 1), at_y=oop_y)
    fn = f"{OUTDIR}/revC_rigid.json"
    d = json.load(open(fn)) if os.path.exists(fn) else {}
    d.update(report)
    json.dump(d, open(fn, "w"), indent=1)
    preview(meshes, f"{OUTDIR}/root_preview.png")
    print("rib out-of-plane bound (full 50 N/m pretension on the rib): %.1f MPa at Y=%.0f" % (oop, oop_y))
    print("done")
