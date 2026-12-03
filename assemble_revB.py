"""SOPDU half-wing rev B/C: validation + assembly + print-ready parts.
Run after the generators in parts/:  python assemble_revB.py
Rev C: panels have ENCLOSED rod channels (closed voids) -> part body count = solid shells
(positive volume) + channel cavities reported separately; the assembly fills every channel
with its rod (channel prism = rod + clearance) so the assembly has no internal voids;
shingle-overlap stacking test runs on the skewed (vein-parallel) overlap strip.
Writes out/validation_revC.json, out/SOPDU_wing_{right,left}_assembly.stl,
out/print/*_R.stl / *_L.stl, out/carbon_parts.npz (for the renderer).
"""
import sys, os, json, math
sys.path.insert(0, '/home/rscl/sopdu-wing')
import numpy as np
import trimesh
import manifold3d as m3
import wingspec as W
sys.path.insert(0, '/home/rscl/sopdu-wing/parts')
import panel_lib as PL

ROOT = '/home/rscl/sopdu-wing'
PARTS = f'{ROOT}/parts'
OUT = f'{ROOT}/out'
PRINT = f'{OUT}/print'
os.makedirs(PRINT, exist_ok=True)
BED = 256.0
ZC = W.SPAR_Z

PANELS = ['P1', 'P2', 'P3', 'P4']
PART_FILES = {
    'P1': ('P1.stl', 'TPU 95A', W.TPU_DENSITY, 'flat, top up (as modelled), fabric pause at Z=0.4'),
    'P2': ('P2.stl', 'TPU 95A', W.TPU_DENSITY, 'flat, top up (as modelled), fabric pause at Z=0.4'),
    'P3': ('P3.stl', 'TPU 95A', W.TPU_DENSITY, 'flat, top up (as modelled), fabric pause at Z=0.4'),
    'P4': ('P4.stl', 'TPU 95A', W.TPU_DENSITY, 'flat, top up (as modelled), fabric pause at Z=0.4'),
    # rev D (04): current root fitting / rib shapes printed in PA6-CF (dried), hardened 3 mm dowel pivot
    'root_fitting': ('root_fitting.stl', 'PA6-CF', getattr(W, 'PA6_CF_DENSITY', W.PETG_CF_DENSITY), 'flat D-face down (Z=-1.6 plane)'),
    'root_rib': ('root_rib.stl', 'PA6-CF', getattr(W, 'PA6_CF_DENSITY', W.PETG_CF_DENSITY), 'inboard (X=40) face down'),
    'collar_1': ('collar_1.stl', 'PETG-CF', W.PETG_CF_DENSITY, 'profile flat, X vertical'),
    'collar_2': ('collar_2.stl', 'PETG-CF', W.PETG_CF_DENSITY, 'profile flat, X vertical'),
    'collar_3': ('collar_3.stl', 'PETG-CF', W.PETG_CF_DENSITY, 'profile flat, X vertical'),
    'spar_tip_plug': ('spar_tip_plug.stl', 'PETG-CF', W.PETG_CF_DENSITY, 'standing on the dome, shank up'),
}


def _pause_txt(p):
    j = json.load(open(f'{PARTS}/{p}_rods.json'))
    return (f"flat, top up (as modelled); PAUSE 1 at Z={j['pause1_z']} (fabric), "
            f"PAUSE 2 at Z={j['pause2_z']} (rods), vein top {j['vein_top_z']}")


for _p in ('P1', 'P2', 'P3', 'P4'):
    PART_FILES[_p] = PART_FILES[_p][:3] + (_pause_txt(_p),)


def load(name):
    return trimesh.load(f'{PARTS}/{PART_FILES[name][0]}', force='mesh')


def to_man(tm):
    return m3.Manifold(m3.Mesh(vert_properties=np.asarray(tm.vertices, np.float32),
                               tri_verts=np.asarray(tm.faces, np.uint32)))


def from_man(man):
    mesh = man.to_mesh()
    return trimesh.Trimesh(np.asarray(mesh.vert_properties)[:, :3], np.asarray(mesh.tri_verts), process=True)


# ------------------------------------------------------------------ carbon parts
def tube(x0, x1, od, idd, n=64):
    c = m3.Manifold.cylinder(x1 - x0, od / 2, od / 2, n) - m3.Manifold.cylinder(x1 - x0, idd / 2, idd / 2, n)
    return c.rotate([0, 90, 0]).translate([x0, 0, ZC])


def rod_capsules(path, z, r, trim=0.0, step=6.0, n=12):
    """chain of capsules (hull of two spheres) along a 2D polyline at height z"""
    p = np.asarray(path, float)
    seg = np.r_[0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]
    Ltot = seg[-1]
    s = np.linspace(trim, Ltot - trim, max(2, int(math.ceil((Ltot - 2 * trim) / step)) + 1))
    pts = np.c_[np.interp(s, seg, p[:, 0]), np.interp(s, seg, p[:, 1])]
    sph = m3.Manifold.sphere(r, n)
    caps = []
    for a, b in zip(pts[:-1], pts[1:]):
        caps.append(m3.Manifold.batch_hull([sph.translate([a[0], a[1], z]), sph.translate([b[0], b[1], z])]))
    return m3.Manifold.batch_boolean(caps, m3.OpType.Add)


def rod_cylinders(path, z, r, trim):
    """straight cylinders between resampled points (for clash checks; no sphere bulge)"""
    p = np.asarray(path, float)
    seg = np.r_[0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]
    s = np.linspace(trim, seg[-1] - trim, max(2, int(seg[-1] / 6.0)))
    pts = np.c_[np.interp(s, seg, p[:, 0]), np.interp(s, seg, p[:, 1])]
    out = []
    for a, b in zip(pts[:-1], pts[1:]):
        d = b - a
        L = float(np.linalg.norm(d))
        c = m3.Manifold.cylinder(L, r, r, 16).rotate([0, 90, 0])
        ang = math.degrees(math.atan2(d[1], d[0]))
        out.append(c.rotate([0, 0, ang]).translate([a[0], a[1], z]))
    return m3.Manifold.batch_boolean(out, m3.OpType.Add)


def all_rods():
    rods = []
    for p in PANELS:
        j = json.load(open(f'{PARTS}/{p}_rods.json'))
        for r in j['rods']:
            r['panel'] = p
            rods.append(r)
    return rods


# ------------------------------------------------------------------ checks
def bore_axis_fit(tm, x):
    """rev D (open-top saddle bosses, bond-window slots): least-squares circle through the section vertices
    lying within 0.35 mm of the nominal bore circle (centre (0, SPAR_Z), radius sleeve_bore/2)."""
    sec = tm.section(plane_origin=[x, 0, 0], plane_normal=[1, 0, 0])
    if sec is None:
        return None
    P = np.vstack([e[:, 1:3] for e in sec.discrete])
    r0 = W.sleeve_bore(x) / 2
    d = np.hypot(P[:, 0], P[:, 1] - ZC)
    Q = P[np.abs(d - r0) < 0.06]          # vertices ON the bore circle only (slot edges excluded)
    if len(Q) < 8:
        return None
    A = np.c_[2 * Q[:, 0], 2 * Q[:, 1], np.ones(len(Q))]
    b = (Q ** 2).sum(1)
    cy, cz, c = np.linalg.lstsq(A, b, rcond=None)[0]
    return (cy, cz, math.sqrt(c + cy * cy + cz * cz))


def bore_axis(tm, x):
    """centre/radius of the innermost closed loop of the section at X=x (the bore)."""
    sec = tm.section(plane_origin=[x, 0, 0], plane_normal=[1, 0, 0])
    if sec is None:
        return None
    best = None
    for e in sec.discrete:
        yz = e[:, 1:3]
        # rev B.2: bores may be truncated teardrops -> fit the circle on the lower half only
        r0 = np.ptp(yz[:, 0]) / 2
        c = np.array([yz[:, 0].min() + r0, yz[:, 1].min() + r0])
        low = yz[yz[:, 1] <= c[1] + 1e-6]
        r = np.linalg.norm(low - c, axis=1)
        if len(low) > 8 and r.std() < 0.05 and abs(c[0]) < 1.0 and abs(r.mean() - r0) < 0.05:
            if best is None or r.mean() < best[2]:
                best = (c[0], c[1], r.mean())
    return best


def main():
    meshes = {n: load(n) for n in PART_FILES}
    rep = {'parts': {}, 'checks': {}}

    # ---- 1. per-part: watertight, bodies, bbox, mass
    for n, tm in meshes.items():
        f, mat, rho, orient = PART_FILES[n]
        shells = tm.split(only_watertight=False)
        rep['parts'][n] = dict(material=mat, watertight=bool(tm.is_watertight),
                               bodies=sum(1 for sh in shells if sh.volume > 0),
                               channel_cavities=sum(1 for sh in shells if sh.volume < 0),
                               bbox=[tm.bounds[0].round(2).tolist(), tm.bounds[1].round(2).tolist()],
                               volume_mm3=round(float(tm.volume), 1), mass_g=round(float(tm.volume) * rho, 2),
                               print_orientation=orient)

    # ---- 2. neighbour interpenetration (manifold intersection volumes)
    mans = {n: to_man(tm) for n, tm in meshes.items()}
    pairs = [('root_fitting', 'root_rib'), ('root_rib', 'P1'), ('root_fitting', 'P1'),
             ('P1', 'P2'), ('P2', 'P3'), ('P3', 'P4'),
             ('collar_1', 'P1'), ('collar_1', 'P2'), ('collar_2', 'P2'), ('collar_2', 'P3'),
             ('collar_3', 'P3'), ('collar_3', 'P4'), ('spar_tip_plug', 'P4'), ('P1', 'P3'), ('P2', 'P4')]
    inter = {}
    for a, b in pairs:
        I = mans[a] ^ mans[b]
        v = I.volume()
        ent = dict(volume_mm3=round(v, 2))
        if v > 1e-3:
            bb = I.bounding_box()
            ent['x_range'] = [round(bb[0], 2), round(bb[3], 2)]
            ent['z_range'] = [round(bb[2], 2), round(bb[5], 2)]
        inter[f'{a} x {b}'] = ent
    rep['checks']['intersections'] = inter

    # outboard panel must carry no veins inside the overlap strip. Rev C: the strip is skewed,
    # x in [X0 + s(y), X0 + OVERLAP + s(y)] (s = joint_edge_x(0, y)), from Y -10 to the TE.
    # 'vol_above_rim' = either panel's solid above the rim height inside the strip (only the
    # inboard panel's LE strip/rims may be there, all 0.8) and the two panels' common volume.
    stack = {}
    for pin, pout in (('P1', 'P2'), ('P2', 'P3'), ('P3', 'P4')):
        X0 = W.PANELS[pout][0]
        # strip from the outboard panel's front edge (y_le) aft: in front of it are only the bosses/collars
        strip2d = PL.side_region(X0, True).intersection(PL.side_region(X0 + W.OVERLAP, False)).intersection(
            PL.box(X0 - 10, W.boss_r(X0 + 6) - 0.8, X0 + 200, 400))
        strip = PL.extrude(strip2d, W.RIM_HEIGHT + 0.01, 20.0)
        hi_out = (mans[pout] ^ strip).volume()
        hi_in = (mans[pin] ^ strip).volume()
        common = mans[pin] ^ mans[pout]
        cb = common.bounding_box() if common.volume() > 1e-6 else None
        stack[f'{pin}/{pout} skewed overlap'] = dict(
            outboard_vol_above_rim_mm3=round(hi_out, 3), inboard_vol_above_rim_mm3=round(hi_in, 3),
            common_vol_mm3=round(common.volume(), 2),
            common_zmax=round(cb[5], 3) if cb else 0.0,
            ok=bool(hi_out < 1e-3 and hi_in < 1e-3 and (cb is None or cb[5] <= W.RIM_HEIGHT + 1e-3)))
    rep['checks']['overlap_vein_stacking'] = stack

    # ---- 3. bosses: no X overlap between neighbouring panels; collar fits between
    bosses = {p: json.load(open(f'{PARTS}/{p}_rods.json'))['bosses'] for p in PANELS}
    bchk = []
    for i, (pa, pb) in enumerate((('P1', 'P2'), ('P2', 'P3'), ('P3', 'P4'))):
        a_end = max(b[1] for b in bosses[pa]); b_start = min(b[0] for b in bosses[pb])
        cx = W.COLLAR_X[i]
        bchk.append(dict(joint=f'{pa}/{pb}', inboard_last_boss_end=round(a_end, 2),
                         outboard_first_boss_start=round(b_start, 2), gap=round(b_start - a_end, 2),
                         collar=[cx - W.COLLAR_L / 2, cx + W.COLLAR_L / 2],
                         ok=bool(a_end < cx - W.COLLAR_L / 2 and b_start > cx + W.COLLAR_L / 2)))
    xs0 = getattr(W, 'SPAR_SCARF_X', (W.SPAR_DOUBLER_X1,))[0]
    bchk.append(dict(note=f'P2 last boss end <= doubler scarf start {xs0}', value=max(b[1] for b in bosses['P2']),
                     ok=bool(max(b[1] for b in bosses['P2']) <= xs0)))
    bchk.append(dict(note='P4 tip boss end + 0.2 == spar end (tip-plug stop)', value=max(b[1] for b in bosses['P4']),
                     spar_x1=W.SPAR_X1, ok=bool(abs(max(b[1] for b in bosses['P4']) + W.COLLAR_GAP - W.SPAR_X1) < 0.05)))
    rep['checks']['bosses'] = bchk

    # ---- 4. bore continuity: every boss / socket / rib bore on Y=0, Z=SPAR_Z
    bores = []
    for p in PANELS:
        for (a, b) in bosses[p]:
            x = 0.5 * (a + b)
            r = bore_axis(meshes[p], x) or bore_axis_fit(meshes[p], x)
            bores.append(dict(part=p, x=round(x, 2), y=round(r[0], 3), z=round(r[1], 3), d=round(2 * r[2], 3),
                              spar_od=W.spar_od(x)))
    for n, x in (('root_rib', 41.8), ('collar_1', W.COLLAR_X[0]), ('collar_2', W.COLLAR_X[1]),
                 ('collar_3', W.COLLAR_X[2])):
        r = bore_axis(meshes[n], x)
        if r:
            bores.append(dict(part=n, x=x, y=round(r[0], 3), z=round(r[1], 3), d=round(2 * r[2], 3),
                              spar_od=W.spar_od(x)))
    # root fitting socket is a teardrop: check its lower half-circle via section bbox
    sec = meshes['root_fitting'].section(plane_origin=[25, 0, 0], plane_normal=[1, 0, 0])
    loops = [e for e in sec.discrete]
    inner = min(loops, key=lambda e: np.ptp(e[:, 1]))
    bores.append(dict(part='root_fitting', x=25, y=round(float(inner[:, 1].mean()), 3),
                      z=round(float(inner[:, 2].min() + 3.05), 3), d=round(float(np.ptp(inner[:, 1])), 3),
                      spar_od=W.spar_od(25), note='teardrop; z = bottom + r'))
    outer = max(loops, key=lambda e: np.ptp(e[:, 1]))
    rep['checks']['root_socket_walls'] = dict(
        side=round((np.ptp(outer[:, 1]) - np.ptp(inner[:, 1])) / 2, 2),
        top=round(float(outer[:, 2].max() - inner[:, 2].max()), 2),
        bottom=round(float(inner[:, 2].min() - outer[:, 2].min()), 2))
    dev = max(math.hypot(b['y'], b['z'] - ZC) for b in bores)
    clear = [round(b['d'] - b['spar_od'], 3) for b in bores]
    rep['checks']['bore_continuity'] = dict(max_axis_deviation_mm=round(dev, 3), bores=bores,
                                           diametral_clearance=clear)

    # ---- 5. carbon parts vs printed parts
    # rev D (03 T1 + 14 scarf): 6/4 X 8..310 (OD scarfed 6.0 -> 4.4 over X 295..310), 4/2.5 X 270..SPAR_X1
    x0c = getattr(W, 'SPAR_CORE_X0', W.SPAR_X0)
    spar = tube(x0c, W.SPAR_X1, W.SPAR_OD, W.SPAR_ID)
    xs0, xs1 = getattr(W, 'SPAR_SCARF_X', (W.SPAR_DOUBLER_X1, W.SPAR_DOUBLER_X1))
    ID_G = W.SPAR_DOUBLER_ID - 0.04       # geometry only: 0.02 radial overlap with the 4/2.5 (no coincident surfaces)
    dbl = tube(W.SPAR_DOUBLER_X0, xs0, W.SPAR_DOUBLER_OD, ID_G)
    if xs1 > xs0:
        cone = (m3.Manifold.cylinder(xs1 - xs0, W.SPAR_DOUBLER_OD / 2, 2.2, 64) - m3.Manifold.cylinder(xs1 - xs0, ID_G / 2, ID_G / 2, 64))
        dbl = dbl + cone.rotate([0, 90, 0]).translate([xs0, 0, ZC])
    carbon_spar = spar + dbl
    rods = all_rods()
    rods_chk = m3.Manifold.batch_boolean(
        [rod_cylinders(r['path'], r['z'], r['d'] / 2 - 0.02, trim=0.3) for r in rods], m3.OpType.Add)
    cchk = {}
    for n, mm in mans.items():
        v1 = (carbon_spar ^ mm).volume()
        v2 = (rods_chk ^ mm).volume()
        cchk[n] = dict(spar_clash_mm3=round(v1, 3), rod_clash_mm3=round(v2, 3))
    rep['checks']['carbon_vs_printed'] = cchk

    # ---- 6. rods list
    rod_tab = {}
    for r in rods:
        k = (r['panel'], r['d'])
        e = rod_tab.setdefault(k, dict(panel=r['panel'], d=r['d'], count=0, lengths=[]))
        e['count'] += 1
        e['lengths'].append(r['length'])
    rod_rows = sorted(rod_tab.values(), key=lambda e: (e['panel'], -e['d']))
    rod_mass = sum(math.pi * r['d'] ** 2 / 4 * r['length'] for r in rods) * W.CARBON_DENSITY
    rep['rods'] = dict(rows=rod_rows, total_length_mm=round(sum(r['length'] for r in rods), 0),
                       mass_geom_g=round(rod_mass, 2), n=len(rods),
                       per_rod=[dict(panel=r['panel'], label=r['label'], d=r['d'], length=r['length']) for r in rods])

    # ---- 7. mass roll-up
    tpu = sum(rep['parts'][p]['mass_g'] for p in PANELS)
    hw = sum(rep['parts'][n]['mass_g'] for n in ('collar_1', 'collar_2', 'collar_3', 'spar_tip_plug'))
    root = rep['parts']['root_fitting']['mass_g'] + rep['parts']['root_rib']['mass_g']
    # rev B.2: rods from the actual groove geometry (was a 4.56 g budget from the analysis)
    spar_g = math.pi / 4 * (W.SPAR_OD ** 2 - W.SPAR_ID ** 2) * (W.SPAR_X1 - getattr(W, 'SPAR_CORE_X0', W.SPAR_X0)) * W.CARBON_DENSITY
    _xx = np.linspace(xs0, xs1, 101)
    dbl_g = (math.pi / 4 * (W.SPAR_DOUBLER_OD ** 2 - W.SPAR_DOUBLER_ID ** 2) * (xs0 - W.SPAR_DOUBLER_X0)
             + np.trapezoid([math.pi / 4 * (W.spar_od_true(x) ** 2 - W.SPAR_DOUBLER_ID ** 2) for x in _xx], _xx)) * W.CARBON_DENSITY
    fab_mm2 = sum((json.load(open(f'{PARTS}/{p}_rods.json'))['fabric_area_mm2'] or 0)
                  + (json.load(open(f'{PARTS}/{p}_rods.json')).get('wrap') or {}).get('area_mm2', 0) for p in PANELS)   # + LE wrap flaps (C.3)
    # adhesive: rev C 1.0 g (CA/epoxy) + rev D bond windows (wicked epoxy ~0.02 g x boss roots) + gel CA at rod roots
    n_win = sum(len(json.load(open(f'{PARTS}/{p}_rods.json')).get('windows', [])) for p in PANELS)
    fixed = dict(spar=round(spar_g, 2), doubler=round(dbl_g, 2), rods=round(rod_mass, 2),
                 fabric=round(fab_mm2 * 1e-6 * W.FABRIC_GSM, 2), adhesive=round(1.0 + 0.02 * n_win + 0.1, 2))
    wing = tpu + hw + sum(fixed.values())
    rep['mass'] = dict(tpu_panels=round(tpu, 2), collars_plug=round(hw, 2), root_fitting_rib=round(root, 2),
                       **fixed, wing_excl_root=round(wing, 2), wing_incl_root=round(wing + root, 2),
                       target=W.TARGET_WING_MASS_G, delta_vs_target=round(wing - W.TARGET_WING_MASS_G, 2))

    # ---- 8. assembly STL (right), left mirror
    # Assembly STL only: P2 and P4 are lowered 0.01 mm so the shingle-overlap bottom faces
    # are not coplanar with P1/P3 (coplanar overlapping faces do not survive float32 STL).
    DZ = {'P2': -0.01, 'P4': -0.01}
    printed = m3.Manifold.batch_boolean([mm.translate([0, 0, DZ.get(n, 0.0)]) for n, mm in mans.items()],
                                        m3.OpType.Add)
    # visual rods (renderer only): capsules lying on the channel floor
    rods_vis = m3.Manifold.batch_boolean(
        [rod_capsules(r['path'], r['z'] + DZ.get(r['panel'], 0.0), r['d'] / 2, trim=r['d'] / 2) for r in rods],
        m3.OpType.Add)
    # rev C: assembly fills each enclosed channel with its rod (channel prism Z 0.4..pause 2,
    # rod + clearance wide) -> no internal voids, rods fused with the panels
    chan_fill = []
    for p in PANELS:
        j = json.load(open(f'{PARTS}/{p}_rods.json'))
        # 0.03 oversize in X/Y/Z: the fill overlaps the channel walls (no coplanar faces in float32)
        g = PL.unary_union([PL.band(np.array(r['path']), r['d'] + W.CHANNEL_CLEAR) for r in j['rods']]).buffer(0.03, join_style=2)
        chan_fill.append(PL.extrude(g, j['pause1_z'] - 0.03, j['pause2_z'] + 0.03).translate([0, 0, DZ.get(p, 0.0)]))
    rods_fill = m3.Manifold.batch_boolean(chan_fill, m3.OpType.Add)
    asm = m3.Manifold.batch_boolean([printed, carbon_spar, rods_fill], m3.OpType.Add)
    sys.path.insert(0, PARTS)
    from panel_lib import finalize
    asm_tm = finalize(asm)
    asm_tm.export(f'{OUT}/SOPDU_wing_right_assembly.stl')
    left = asm.mirror([1, 0, 0])
    left_tm = finalize(left)
    left_tm.export(f'{OUT}/SOPDU_wing_left_assembly.stl')
    asm_tm = trimesh.load(f'{OUT}/SOPDU_wing_right_assembly.stl'); left_tm = trimesh.load(f'{OUT}/SOPDU_wing_left_assembly.stl')
    rep['assembly'] = dict(right=dict(watertight=bool(asm_tm.is_watertight), bodies=len(asm_tm.split(only_watertight=False)),
                                      cavities=sum(1 for sh in asm_tm.split(only_watertight=False) if sh.volume < 0), bbox=asm_tm.bounds.round(2).tolist(),
                                      tris=len(asm_tm.faces)),
                           left=dict(watertight=bool(left_tm.is_watertight), bbox=left_tm.bounds.round(2).tolist()))
    # carbon meshes for the renderer
    for nm, mm in (('carbon_spar', carbon_spar), ('carbon_rods', rods_vis)):
        t_ = finalize(mm)                               # rev D: same float32-safe export as the parts
        if not t_.is_watertight:
            t_ = from_man(mm)
        if not t_.is_watertight:                          # renderer-only helper: per-rod union fallback
            def _one(r):
                for mk in (lambda: finalize(rod_capsules(r['path'], r['z'], r['d'] / 2, trim=r['d'] / 2)),
                           lambda: from_man(rod_capsules(r['path'], r['z'], r['d'] / 2, trim=r['d'] / 2)),
                           lambda: finalize(rod_capsules(r['path'], r['z'], r['d'] / 2, trim=r['d'] / 2, step=5.0)),
                           lambda: from_man(rod_cylinders(r['path'], r['z'], r['d'] / 2, 0.0))):
                    q = mk()
                    if q.is_watertight:
                        return q
                return q
            t_ = trimesh.util.concatenate([_one(r) for r in rods]) if nm == 'carbon_rods' else t_
        t_.export(f'{OUT}/_{nm}.stl')

    # ---- 9. print-ready parts (R and L), centred at (128,128), Z min 0
    def lay(n, tm):
        tm = tm.copy()
        if n == 'root_rib' or n.startswith('collar'):
            tm.apply_transform(trimesh.transformations.rotation_matrix(-math.pi / 2, [0, 1, 0]))  # +X -> +Z
        elif n == 'spar_tip_plug':
            tm.apply_transform(trimesh.transformations.rotation_matrix(math.pi / 2, [0, 1, 0]))   # +X -> -Z
        b = tm.bounds
        cy = (b[0][1] + b[1][1]) / 2
        if n in PANELS:
            # rev C.3: centre the FABRIC SHEET on the bed (LE wrap flap in front, 10 mm tape margin
            # behind the TE), same placement as make_print_prep.py's plate_Pn.stl
            w = json.load(open(f'{PARTS}/{n}_rods.json'))['wrap']
            cy = 0.5 * ((w['y_fold'] - w['flap_w']) + (b[1][1] + 10.0))
        tm.apply_translation([BED / 2 - (b[0][0] + b[1][0]) / 2, BED / 2 - cy, -b[0][2]])
        return tm

    pr = {}
    tags = {}
    for n, tm in meshes.items():
        R = lay(n, tm)
        if n in PANELS:          # rev D: L/R emboss tag (bed-frame offset of the global tag spot)
            off = R.bounds[0] - tm.bounds[0]
            gx, gy = PL.tag_spot(n)
            tx, ty = gx + off[0], gy + off[1]
            tags[n] = dict(global_xy=[round(gx, 1), round(gy, 1)])
        Lm = R.copy()
        Lm.apply_transform(trimesh.transformations.reflection_matrix([BED / 2, 0, 0], [1, 0, 0]))
        # fix_normals() flips channel cavities outward -> wrong volume; set shell signs explicitly
        _sh = Lm.split(only_watertight=False)
        _big = max(_sh, key=lambda s: abs(s.volume))
        for _s in _sh:
            if (_s is _big and _s.volume < 0) or (_s is not _big and _s.volume > 0):
                _s.invert()
        Lm = trimesh.util.concatenate(_sh)
        vol_ok = bool(abs(Lm.volume - R.volume) < 1e-3 * R.volume + 0.01)
        nb0 = sum(1 for sh in R.split(only_watertight=False) if sh.volume > 0)
        if n in PANELS:
            for side, mesh_, x_ in (('R', R, tx), ('L', Lm, BED - tx)):
                man = to_man(mesh_) + PL.tag_manifold(f'{n} {side}', x_, ty)
                new = PL.finalize(man)
                if side == 'R': R = new
                else: Lm = new
            tags[n]['bed_xy_R'] = [round(tx, 1), round(ty, 1)]
        R.export(f'{PRINT}/{n}_R.stl')
        Lm.export(f'{PRINT}/{n}_L.stl')
        e = R.extents
        rl = trimesh.load(f'{PRINT}/{n}_L.stl')
        rsh = trimesh.load(f'{PRINT}/{n}_R.stl').split(only_watertight=False)
        pr[n] = dict(footprint=[round(e[0], 1), round(e[1], 1)], height=round(e[2], 2),
                     fits_240=bool(e[0] <= 240 and e[1] <= 240),
                     zmin=round(float(R.bounds[0][2]), 4), L_watertight=bool(rl.is_watertight),
                     R_solid_bodies=nb0, tag_letter_bodies=sum(1 for sh in rsh if sh.volume > 0) - nb0,
                     L_cavities_inward=bool(all(sh.volume < 0 for sh in rl.split(only_watertight=False) if sh.volume < 0)),
                     L_volume_ok=vol_ok)
    rep['print'] = pr
    rep['emboss_tags'] = tags
    rep['rev'] = W.REV
    json.dump(rep, open(f'{OUT}/validation_rev{W.REV}.json', 'w'), indent=1, default=float)
    return rep


if __name__ == '__main__':
    rep = main()
    for n, p in rep['parts'].items():
        print(f"{n:14s} wt={p['watertight']} bodies={p['bodies']}+{p['channel_cavities']}cav bbox={p['bbox']} mass={p['mass_g']} g {p['material']}")
    for k in ('intersections', 'overlap_vein_stacking', 'bosses', 'root_socket_walls', 'carbon_vs_printed'):
        print('--', k); print(json.dumps(rep['checks'][k], indent=None))
    bc = rep['checks']['bore_continuity']
    print('-- bore axis max dev', bc['max_axis_deviation_mm'], 'clearances', bc['diametral_clearance'])
    print('-- rods', json.dumps({k: v for k, v in rep['rods'].items() if k != 'per_rod'}))
    print('-- mass', rep['mass'])
    print('-- assembly', rep['assembly'])
    print('-- print', json.dumps(rep['print']))
