"""
OPTIONAL VARIANT: root pitch (feathering) bearing. Concept geometry (CSG, not SIMP) in PA6-CF,
checked with the same 2.5D plane-stress FE (per-element thickness) under the same load cases.

Layout (global wing frame, spar axis X at Y=0, Z=4.4; flap pin axis Y at X=0, Z=4.4):
  - spar (6/4 doubler region) runs in two 676ZZ (6x10x3) flanged-or-plain bearings seated at
    X 7.6..10.8 and X 36.4..39.6 (centre span 28.8 mm); spar end at X 3.8
  - pitch horn = separate PA6-CF clamp collar on the spar, X 4.7..8.3, arm pointing -Z, ball at
    R 10 below the spar axis (X 6.5, Y 0, Z -5.6) -> pitch link runs along Y to a fuselage servo;
    the ball sits 5.6 mm from the flap axis so flapping barely moves it along the link (coupling)
  - the flap moment crosses the horn cavity through a bridge above the spar (Z 9.4..19.4, arched)
  - fitting thickness 13.6 (Y -6.8..+6.8) everywhere (housing OD 13.6 needs it) -> knuckle 13.6 long
Torque about the spar no longer enters the knuckle/pin: it goes horn -> link -> servo.
"""
import sys, json, math
sys.path.insert(0, '/home/rscl/sopdu-wing/improve/04_root')
import numpy as np
import cadquery as cq
import shapely
from shapely.geometry import Point, Polygon, box as sbox
import trimesh
import topopt as T
import gen_root_base as G
import fitting_v2 as V

HERE = V.HERE
Zs = 4.4
FTH = 16.0
B_OD, B_W, B_ID = 10.0, 3.0, 6.0          # 676ZZ
SEAT_D = B_OD + 0.05                       # press/retaining-compound fit (ream after print)
B1 = (8.8, 12.0)                           # inboard seat (3.2 deep incl. 0.2 lead)
B2 = (36.4, 39.6)                          # outboard seat
HOUS_OD = 14.4
HOUS_X0, HOUS_X1 = 8.6, 39.6
BORE_MID = 7.0                             # clearance between seats (shoulders 1.5 mm for the races)
ARM = 16.0
PIN_R = G.PIN_R; KN_R = 4.2                # knuckle ring R 4.2 (1.6 -> 2.6 wall: no topology margin here)
EYE_HR, EYE_R = G.EYE_HR, 3.0
CAV_X0, CAV_X1 = KN_R + 0.2, B1[0] - 0.2   # horn cavity X 4.4..8.6 (arch R 2.1)
CAV_R = 4.4
BR_Z0, BR_Z1 = Zs + 5.0, Zs + 15.0         # bridge Z 9.4..19.4 (10 deep; 7.2 gave 51 MPa cruise)


def profile():
    hous = sbox(HOUS_X0, Zs - HOUS_OD / 2, HOUS_X1, Zs + HOUS_OD / 2)
    kn = Point(0, Zs).buffer(KN_R, 64)
    eye = Point(-ARM, Zs).buffer(EYE_R, 64)
    bridge = sbox(-1.0, BR_Z0, HOUS_X0 + 6.0, BR_Z1)
    # drive horn: hull of eye, knuckle bottom, bridge top-left
    horn = shapely.convex_hull(shapely.union_all([eye, Point(0, Zs).buffer(KN_R), sbox(-2.0, BR_Z0, 0.0, BR_Z1)]))
    # fillet the housing top into the bridge (ramp outboard)
    ramp = Polygon([(HOUS_X0, BR_Z1), (HOUS_X0 + 18.0, Zs + HOUS_OD / 2), (HOUS_X0, Zs + HOUS_OD / 2)])
    web = sbox(-1.0, Zs, CAV_X1, BR_Z0)                    # fills knuckle -> bridge (was a notch: 28 MPa hot spot)
    body = shapely.union_all([hous, kn, horn, bridge, ramp, web])
    # lightening hole in the drive horn (keep >= 2.4 mm members)
    hole = Polygon([(-12.0, Zs + 1.0), (-5.0, Zs + 1.0), (-5.0, Zs + 8.0)]).buffer(-0.2).buffer(1.0)
    # horn cavity in 3D = cylinder R CAV_R about the spar axis (collar) + full-width slot below the
    # spar axis (arm swing); in the X-Z profile only the slot below Zs is a through-cut, the part above
    # Zs keeps the material outside the cylinder (|Y| > sqrt(R^2 - dz^2)) -> per-element thickness in FE
    cav = sbox(CAV_X0, Zs - 20, CAV_X1, Zs - 3.0).buffer(-2.05, quad_segs=16).buffer(2.05, quad_segs=16)  # arched slot top
    body = body.difference(cav).difference(hole)
    body = body.buffer(0.8, quad_segs=16).buffer(-0.8, quad_segs=16)   # fillet re-entrant corners
    body = body.difference(cav)
    holes = shapely.union_all([Point(0, Zs).buffer(PIN_R, 64), Point(-ARM, Zs).buffer(EYE_HR, 64)])
    return body.difference(holes).buffer(0), holes


def fe_check(prof, h=0.125):
    x0, z0 = -ARM - 3.5, Zs - 9.0
    nx, ny = int(round((HOUS_X1 + 0.5 - x0) / h)), int(round((BR_Z1 + 0.5 - z0) / h))
    g = T.Grid(x0, z0, h, nx, ny, E=3500.0, nu=0.35)
    x, z = g.ec[:, 0], g.ec[:, 1]
    t = np.full(g.ne, FTH)
    # through the housing the bore removes material: wall thickness in Y at height dz
    inh = (x > HOUS_X0) & (x < HOUS_X1)
    for e in np.nonzero(inh & (np.abs(z - Zs) < SEAT_D / 2))[0]:
        r = SEAT_D / 2 if (B1[0] <= x[e] <= B1[1] or B2[0] <= x[e] <= B2[1]) else BORE_MID / 2
        dz = z[e] - Zs
        if abs(dz) < r:
            t[e] = FTH - 2 * math.sqrt(r * r - dz * dz)
    inc = (x > CAV_X0) & (x < CAV_X1) & (np.abs(z - Zs) < CAV_R)
    t[inc] = FTH - 2 * np.sqrt(CAV_R ** 2 - (z[inc] - Zs) ** 2)
    g.t = np.maximum(t, 1e-3)
    solid = T.rasterize(g, prof)
    holes = T.rasterize(g, shapely.union_all([Point(0, Zs).buffer(PIN_R, 64), Point(-ARM, Zs).buffer(EYE_HR, 64)]))
    Ee = np.where(solid, g.E, g.E * 1e-9); Ee = np.where(holes, 200000.0, Ee)
    ncx, ncz = g.nc[:, 0], g.nc[:, 1]
    pin_n = int(np.argmin(np.hypot(ncx, ncz - Zs))); eye_n = int(np.argmin(np.hypot(ncx + ARM, ncz - Zs)))
    fixed = np.array(sorted([2 * pin_n, 2 * pin_n + 1, 2 * eye_n + 1]))
    # bearing reactions on the seat top/bottom lines (the spar pushes the outer ring)
    seats = []
    for (a, b) in (B1, B2):
        sel = (ncx >= a - 1e-6) & (ncx <= b + 1e-6) & ((np.abs(ncz - (Zs + SEAT_D / 2)) < h / 2 + 1e-6) | (np.abs(ncz - (Zs - SEAT_D / 2)) < h / 2 + 1e-6))
        seats.append(np.nonzero(sel)[0])
    xa, xb = 0.5 * sum(B1), 0.5 * sum(B2)
    cases = {}
    for name, c in V.CASES.items():
        # spar = beam on two supports: reactions R1 (inboard) + R2 (outboard) with R1+R2 = V, R1 xa + R2 xb = Mh
        R2 = (c['Mh'] - c['V'] * xa) / (xb - xa); R1 = c['V'] - R2
        F = np.zeros(g.ndof)
        for R, nodes in ((R1, seats[0]), (R2, seats[1])):
            F[2 * nodes + 1] += R / len(nodes)
        F[2 * seats[1]] += c['Fc'] / len(seats[1])       # outboard bearing takes the centripetal (shoulder)
        cases[name] = (F, R1, R2)
    Us = T.solve(g, Ee, [v[0] for v in cases.values()], fixed)
    bc = (np.hypot(x, z - Zs) < PIN_R + 0.3) | (np.hypot(x + ARM, z - Zs) < EYE_HR + 0.3)
    res = {}
    for (n, (F, R1, R2)), U in zip(cases.items(), Us):
        vm, _ = T.von_mises(g, U); vm = np.where(solid, vm, 0)
        res[n] = dict(max_vm_excl_bc=float(vm[~bc].max()), max_vm=float(vm.max()), bearing_R1_N=R1, bearing_R2_N=R2,
                      max_disp=float(np.abs(U).max()))
    return res


def _mf_profile(prof, t):
    """shapely X-Z profile -> manifold extruded along Y from -t/2..t/2 (robust mesh booleans)."""
    import manifold3d as mf
    polys = []
    for P in getattr(prof, 'geoms', [prof]):
        polys.append(np.asarray(P.exterior.coords)[:-1][::1 if P.exterior.is_ccw else -1])
        for I in P.interiors:
            polys.append(np.asarray(I.coords)[:-1][::-1 if I.is_ccw else 1])
    cs = mf.CrossSection(polys, mf.FillRule.EvenOdd)
    m = mf.Manifold.extrude(cs, t)                      # along +Z of the section frame (u=X, v=Z')
    # section frame (u, v, w) -> world (X = u, Y = w - t/2, Z = v)
    M = [[1, 0, 0, 0], [0, 0, 1, -t / 2], [0, 1, 0, 0]]
    return m.transform(M)


def _mf_cyl_x(x0, x1, r, n=96):
    import manifold3d as mf
    c = mf.Manifold.cylinder(x1 - x0, r, r, n)          # along +Z
    return c.transform([[0, 0, 1, x0], [0, 1, 0, 0], [-1, 0, 0, Zs]])   # Z -> X


def make_part(prof):
    import manifold3d as mf
    solid = _mf_profile(prof, FTH)
    solid = solid - _mf_cyl_x(CAV_X0 - 0.3, CAV_X1 + 0.6, CAV_R)          # horn collar cavity
    # round the housing: remove the square-block corners outside the OD below the spar axis
    blk = mf.Manifold.cube([HOUS_X1 - HOUS_X0, FTH + 2, HOUS_OD / 2 + 0.01]).translate([HOUS_X0, -(FTH + 2) / 2, Zs - HOUS_OD / 2 - 0.01])
    solid = solid - (blk - _mf_cyl_x(HOUS_X0 - 0.1, HOUS_X1 + 0.1, HOUS_OD / 2))
    # bores along X. PRINT STANDING on the X=39.6 housing end face (seats vertical and round; 2.5D walls
    # vertical; drive-horn top edge ~40 deg from vertical; no supports)
    solid = solid - _mf_cyl_x(HOUS_X0 - 1, HOUS_X1 + 1, BORE_MID / 2)
    solid = solid - _mf_cyl_x(B1[0], B1[1], SEAT_D / 2) - _mf_cyl_x(B2[0], B2[1] + 1, SEAT_D / 2)
    return solid


def mf_export(solid, name):
    o = solid.simplify(1e-3).to_mesh()
    m = trimesh.Trimesh(np.asarray(o.vert_properties)[:, :3], np.asarray(o.tri_verts), process=False)
    m.export(f"{HERE}/{name}")
    m = trimesh.load(f"{HERE}/{name}")          # check what a slicer will see
    return f"{HERE}/{name}", m


def make_horn():
    """pitch horn: split clamp collar on the 6 mm spar, X 3.9..7.3, arm to -Z, 2 mm ball-link hole at R 10."""
    L = CAV_X1 - CAV_X0 - 0.6
    x0 = CAV_X0 + 0.3
    col = cq.Workplane("YZ", origin=(x0, 0, Zs)).circle(4.0).circle(3.0).extrude(L)
    arm = cq.Workplane('XY').box(L, 5.0, 10.0, centered=(False, True, False)).translate((x0, 0, Zs - 12.0))
    tip = cq.Workplane('XZ', origin=(0, 0, 0)).center(x0 + L / 2, Zs - 10.0)
    part = col.union(arm)
    part = part.cut(cq.Workplane('XY').circle(0).extrude(0.1)) if False else part
    part = part.cut(cq.Workplane('YZ', origin=(x0 - 1, 0, Zs)).circle(3.05).extrude(L + 2))
    part = part.cut(cq.Workplane('XZ', origin=(0, 5, 0)).center(x0 + L / 2, Zs - 10.0).circle(1.0).extrude(10))
    # clamp slit + M2 screw across it (screw axis Y): slit in the arm root plane
    part = part.cut(cq.Workplane('XY').box(L + 2, 0.8, 6.0, centered=(False, True, False)).translate((x0 - 1, 0, Zs - 7.5)))
    part = part.cut(cq.Workplane('XZ', origin=(0, 5, 0)).center(x0 + L / 2, Zs - 5.6).circle(0.8).extrude(10))
    return part


if __name__ == '__main__':
    prof, holes = profile()
    res = fe_check(prof)
    for k, v in res.items():
        print(f"{k:30s} vM {v['max_vm_excl_bc']:6.1f} MPa  R1 {v['bearing_R1_N']:7.1f} N  R2 {v['bearing_R2_N']:7.1f} N")
    part = make_part(prof)
    G.OUTDIR = HERE
    p, m = mf_export(part, 'root_fitting_feather_PA6CF.stl')
    hp, hm = G.export(make_horn(), 'pitch_horn_PA6CF.stl')
    u = V.utilisation(res, 'PA6-CF')
    Tq = {k: c['Tq'] for k, c in V.CASES.items()}
    out = dict(fitting=dict(volume_mm3=m.volume, mass_g=m.volume * V.MAT['PA6-CF']['rho'], watertight=bool(m.is_watertight),
                            bodies=len(m.split(only_watertight=False)), bbox=np.round(m.bounds, 2).tolist()),
               horn=dict(volume_mm3=hm.volume, mass_g=hm.volume * V.MAT['PA6-CF']['rho'], watertight=bool(hm.is_watertight)),
               bearings='2 x 676ZZ 6x10x3 (NTN FLWA676AZZ: Cr 0.47 kN, C0r 0.20 kN)', stress=res, util_PA6=u,
               spar_torque_Nmm=Tq, horn_link_force_N={k: abs(v) / 10.0 for k, v in Tq.items()})
    json.dump(out, open(f'{HERE}/feather.json', 'w'), indent=1, default=float)
    print(json.dumps({k: v for k, v in out.items() if k != 'stress'}, indent=1, default=float))
