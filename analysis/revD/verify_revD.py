"""Independent re-verification of the rev D wing deliverables (written separately from the generators;
re-derives everything from the STL / JSON outputs). Writes analysis/revD/verify_revD.json; exit 1 on any FAIL."""
import sys, os, json, math, glob, zipfile, re
sys.path.insert(0, '/home/rscl/sopdu-wing'); sys.path.insert(0, '/home/rscl/sopdu-wing/parts')
import numpy as np, trimesh, manifold3d as m3
from shapely.geometry import Polygon, Point, LineString, box
from shapely.ops import unary_union
import wingspec as W

R = '/home/rscl/sopdu-wing'; P = f'{R}/parts'; O = f'{R}/out'
res, fails = {}, []


def chk(name, ok, **info):
    res[name] = dict(ok=bool(ok), **info)
    if not ok:
        fails.append(name)
    print(('PASS ' if ok else 'FAIL ') + name, {k: v for k, v in info.items() if not isinstance(v, (list, dict)) or len(str(v)) < 160})


def man(tm):
    return m3.Manifold(m3.Mesh(np.asarray(tm.vertices, np.float32), np.asarray(tm.faces, np.uint32)))


def section_poly(tm, z):
    s = tm.section(plane_origin=[0, 0, z], plane_normal=[0, 0, 1])
    g = Polygon()
    if s is None:
        return g
    for e in s.discrete:
        if len(e) >= 4:
            g = g.symmetric_difference(Polygon(e[:, :2]).buffer(0))
    return g.buffer(0)


# 1. watertight: every STL deliverable
stls = sorted(glob.glob(f'{P}/*.stl') + glob.glob(f'{O}/print/*.stl') + glob.glob(f'{O}/coupons/stl/*.stl') + glob.glob(f'{O}/*.stl'))
bad = [os.path.relpath(f, R) for f in stls if not trimesh.load(f, force='mesh').is_watertight]
chk('watertight_all_stl', not bad, n=len(stls), not_watertight=bad)

# 2. mirrors: L = mirror(R) about x = 128, tags excluded (compare sections at Z 0.3 and 1.0 outside the tag box)
mir = {}
for f in sorted(glob.glob(f'{O}/print/*_R.stl')):
    n = os.path.basename(f)[:-6]
    a = trimesh.load(f); b = trimesh.load(f.replace('_R.stl', '_L.stl'))
    ok = abs(a.bounds[0][0] - (256 - b.bounds[1][0])) < 0.05 and abs(a.bounds[1][0] - (256 - b.bounds[0][0])) < 0.05 and np.allclose(a.bounds[:, 1:], b.bounds[:, 1:], atol=0.05)
    d = 0.0
    for z in (0.3, 1.0, 1.9):
        sa = section_poly(a, z); sb = section_poly(b, z)
        sbm = Polygon() if sb.is_empty else unary_union([Polygon([(256 - x, y) for x, y in p.exterior.coords], [[(256 - x, y) for x, y in r.coords] for r in p.interiors]).buffer(0) for p in (sb.geoms if hasattr(sb, 'geoms') else [sb])])
        d = max(d, sa.symmetric_difference(sbm).area)
    mir[n] = dict(bounds_mirror=bool(ok), sym_diff_mm2=round(d, 2))
tagged = {k: v for k, v in mir.items() if k.startswith('P')}
chk('mirrors_L_equals_mirror_R', all(v['bounds_mirror'] for v in mir.values()) and all(v['sym_diff_mm2'] < (60 if k.startswith('P') else 0.5) for k, v in mir.items()),
    detail=mir, note='panels differ only by the "Pn R" / "Pn L" tags (Z 0..0.8)')

# 3. bed fit: print files inside 0..256 (with fabric sheets from print_prep_report)
off = []
for f in glob.glob(f'{O}/print/*.stl') + glob.glob(f'{O}/coupons/stl/*.stl'):
    tm = trimesh.load(f); lo, hi = tm.bounds
    if lo[0] < 0 or lo[1] < 0 or hi[0] > 256 or hi[1] > 256 or abs(lo[2]) > 1e-4:
        off.append(os.path.basename(f))
pp = json.load(open(f'{O}/print_prep_report.json'))
sheets = {n: pp[n]['fabric_sheet_y_mm'] for n in ('P1', 'P2', 'P3', 'P4')}
chk('bed_fit', not off and all(v <= 252 for v in sheets.values()), off_bed=off, fabric_sheet_y_mm=sheets)

# 4. pauses / layer boundaries: every panel has faces at Z 0.4 (pause 1), 1.6 (pause 2), 2.0 (vein top); 3MF validation
zl = {}
for n in ('P1', 'P2', 'P3', 'P4'):
    tm = trimesh.load(f'{P}/{n}.stl')
    zf = np.round(tm.triangles_center[np.abs(tm.face_normals[:, 2]) > 0.999][:, 2], 3)
    zl[n] = all(any(abs(z - t) < 1e-3 for z in zf) for t in (0.4, 0.8, 1.6, 2.0))
v3 = json.load(open(f'{O}/3mf/validation.json'))
chk('pauses_and_3mf', all(zl.values()) and all(not r['errors'] for r in v3) and len(v3) == 8, panels=zl, n_3mf=len(v3))

# 5. channels: void at Z 1.0 along every rod; roofed at Z 1.8 except inside the declared windows; floor at Z 0.2
ch = {}
for n in ('P1', 'P2', 'P3', 'P4'):
    tm = trimesh.load(f'{P}/{n}.stl'); J = json.load(open(f'{P}/{n}_rods.json'))
    win = unary_union([Polygon(w) for w in J.get('windows', [])]) if J.get('windows') else Polygon()
    s02, s10, s18 = section_poly(tm, 0.2), section_poly(tm, 1.0), section_poly(tm, 1.8)
    bad_void = bad_roof = bad_floor = 0.0
    for r in J['rods']:
        pth = np.asarray(r['path']); seg = np.r_[0, np.cumsum(np.linalg.norm(np.diff(pth, axis=0), axis=1))]
        from shapely.ops import substring
        line = substring(LineString(pth), 0.15, seg[-1] - 0.15)
        core = line.buffer(0.4, cap_style=2)          # inside the 1.2 channel, flat ends
        bad_void += core.intersection(s10).area
        bad_floor += core.difference(s02).area
        bad_roof += core.difference(win.buffer(0.05)).difference(s18).area
    win_open = win.buffer(-0.1).intersection(s18).area if not win.is_empty else 0.0
    rod_in_boss = all(any(a - 0.5 <= np.asarray(r['path'])[0][0] <= b + 1.5 for a, b in J['bosses']) or r['root'] == 'rib' for r in J['rods'])
    ch[n] = dict(void_err=round(bad_void, 3), floor_err=round(bad_floor, 3), roof_err=round(bad_roof, 3), windows_closed_mm2=round(win_open, 3),
                 n_windows=len(J.get('windows', [])), rod_roots_in_bosses=rod_in_boss)
chk('channels_and_windows', all(v['void_err'] < 0.01 and v['floor_err'] < 0.01 and v['roof_err'] < 0.05 and v['windows_closed_mm2'] < 0.01 and v['rod_roots_in_bosses'] for v in ch.values()), detail=ch)

# 6. interferences (independent pass with manifold): printed parts pairwise, carbon spar (with scarf) and rods
names = ['P1', 'P2', 'P3', 'P4', 'root_fitting', 'root_rib', 'collar_1', 'collar_2', 'collar_3', 'spar_tip_plug']
M = {n: man(trimesh.load(f'{P}/{n}.stl')) for n in names}
pairs = {}
for i, a in enumerate(names):
    for b in names[i + 1:]:
        v = (M[a] ^ M[b]).volume()
        if v > 1e-3:
            pairs[f'{a} x {b}'] = round(v, 2)
expected = {'P1 x P2', 'P2 x P3', 'P3 x P4', 'P1 x collar_1', 'P2 x collar_1', 'P2 x collar_2', 'P3 x collar_2', 'P3 x collar_3', 'P4 x collar_3'}
unexp = {k: v for k, v in pairs.items() if k not in expected}
shingle_ok = all(pairs.get(k, 0) < 25 for k in ('P1 x P2', 'P2 x P3', 'P3 x P4'))
pegs_ok = all(pairs.get(k, 0) < 1.0 for k in expected if 'collar' in k)
chk('interferences', not unexp and shingle_ok and pegs_ok, pairs=pairs,
    note='expected: shingle overlap pads (both modelled at Z 0..0.8) and collar pegs in the 1.5 holes (0.05 mm press)')

# 7. masses: recomputed from STL volumes and analytic carbon, vs the interface json
dens = dict(P1=W.TPU_DENSITY, P2=W.TPU_DENSITY, P3=W.TPU_DENSITY, P4=W.TPU_DENSITY, root_fitting=W.PA6_CF_DENSITY, root_rib=W.PA6_CF_DENSITY,
            collar_1=W.PETG_CF_DENSITY, collar_2=W.PETG_CF_DENSITY, collar_3=W.PETG_CF_DENSITY, spar_tip_plug=W.PETG_CF_DENSITY)
mp = {n: trimesh.load(f'{P}/{n}.stl').volume * dens[n] for n in names}
rods_mm = sum(r['cut_length'] for n in ('P1', 'P2', 'P3', 'P4') for r in json.load(open(f'{P}/{n}_rods.json'))['rods'])
rods = rods_mm * math.pi / 4 * W.CARBON_DENSITY
s64 = math.pi / 4 * (36 - 16) * (295 - 8) * W.CARBON_DENSITY + np.trapezoid([math.pi / 4 * (W.spar_od_true(x) ** 2 - 16) for x in np.linspace(295, 310, 101)], np.linspace(295, 310, 101)) * W.CARBON_DENSITY
s42 = math.pi / 4 * (16 - 6.25) * (W.SPAR_X1 - W.SPAR_CORE_X0) * W.CARBON_DENSITY
fab = sum((json.load(open(f'{P}/{n}_rods.json'))['fabric_area_mm2'] + json.load(open(f'{P}/{n}_rods.json'))['wrap']['area_mm2']) for n in ('P1', 'P2', 'P3', 'P4')) * 1e-6 * W.FABRIC_GSM
tot = sum(mp.values()) + rods + s64 + s42 + fab + 1.48
I = json.load(open(f'{O}/revD_wing_interface.json'))
V = json.load(open(f'{O}/validation_revD.json'))['mass']
chk('masses', abs(tot - I['half_wing_mass_g']) < 0.1 and abs(tot - V['wing_incl_root']) < 0.1 and abs(I['half_wing_excl_root_fitting_rib_g'] - V['wing_excl_root']) < 0.1,
    recomputed_half_wing_g=round(tot, 2), interface=I['half_wing_mass_g'], validation=V['wing_incl_root'],
    parts={k: round(v, 2) for k, v in mp.items()}, rods=round(rods, 2), spar64=round(s64, 2), spar42=round(s42, 2), fabric=round(fab, 2))

# 8. thin features (sub-line regions < one 0.45 line) on the panels, per 0.2 layer, excluding the L/R tags (not in parts/)
thin = {}
for n in ('P1', 'P2', 'P3', 'P4'):
    tm = trimesh.load(f'{P}/{n}.stl'); worst = 0.0
    for z in np.arange(0.1, tm.bounds[1][2], 0.2):
        g = section_poly(tm, z)
        if g.is_empty: continue
        lost = g.difference(g.buffer(-0.215).buffer(0.215 + 1e-3))
        worst = max([worst] + [p.area for p in getattr(lost, 'geoms', [lost]) if not p.is_empty])
    thin[n] = round(worst, 3)
chk('thin_features_panels', all(v < 1.0 for v in thin.values()), max_island_below_one_line_mm2=thin,
    note='largest single island narrower than one 0.45 line; saddle lip tips and bore-tangent slivers are expected below ~0.6 mm2')

# 9. tags clear of veins / rods (tag polygons vs panel slice at Z 1.0, where only veins / bosses exist)
import panel_lib as PL
tg = {}
for n in ('P1', 'P2', 'P3', 'P4'):
    tm = trimesh.load(f'{P}/{n}.stl'); x, y = PL.tag_spot(n)
    t = PL.tag_polys(f'{n} R', x, y)
    s10 = section_poly(tm, 1.0); s02 = section_poly(tm, 0.2)
    fab = Polygon(json.load(open(f'{P}/{n}_rods.json')).get('fabric_area_mm2') and [(0, 0), (1, 0), (1, 1)])
    tg[n] = dict(spot=[round(x, 1), round(y, 1)], overlap_veins_mm2=round(t.buffer(0.5).intersection(s10).area, 3))
chk('emboss_tags_clear', all(v['overlap_veins_mm2'] < 1e-3 for v in tg.values()), detail=tg)

# 10. gull tip inside the planform envelope, spar end / tip boss / plug stop, first mode
o = trimesh.load(f'{P}/P4.stl'); fp = section_poly(o, 0.2)
pts = np.asarray(fp.exterior.coords)
viol = max(0.0, float(max(pts[:, 0]) - 590.0), float(max(p[1] - W.envelope_te(p[0]) for p in pts if p[1] > 5)))
fe = json.load(open(f'{R}/analysis/revD/p4_fea.json'))
f1 = fe['modes_B']['+ air added mass 0.05 kg/m^2'][0]
J4 = json.load(open(f'{P}/P4_rods.json'))
tip_ok = abs(max(b[1] for b in J4['bosses']) + W.COLLAR_GAP - W.SPAR_X1) < 0.05
plug = trimesh.load(f'{P}/spar_tip_plug.stl')
chk('gull_tip', viol < 0.05 and f1 >= 3 * 4.0 and tip_ok and plug.bounds[0][0] < W.SPAR_X1 - 4,
    envelope_violation_mm=round(viol, 3), first_mode_Hz_with_air=f1, criterion_Hz=12.0, tip_stop_gap=round(W.SPAR_X1 - max(b[1] for b in J4['bosses']), 2),
    rods=[(r['label'], r['cut_length']) for r in J4['rods']])

# 11. rods: cut + 0.5 = channel length, all rods 1.0, every rod on the cut plan exactly once
cp = json.load(open(f'{P}/rod_cut_plan.json'))
pieces = sorted(p['rod'] for b in cp['plan'] for p in b['pieces'])
labels = sorted(r['label'] for n in ('P1', 'P2', 'P3', 'P4') for r in json.load(open(f'{P}/{n}_rods.json'))['rods'])
lens_ok = all(abs(r['length'] - 0.5 - r['cut_length']) < 0.06 and r['d'] == 1.0 for n in ('P1', 'P2', 'P3', 'P4') for r in json.load(open(f'{P}/{n}_rods.json'))['rods'])
bars_ok = all(sum(p['cut_mm'] for p in b['pieces']) + W.ROD_KERF * len(b['pieces']) <= W.ROD_BAR_L + W.ROD_KERF for b in cp['plan'])
chk('rods_cut_plan', pieces == labels and lens_ok and bars_ok, n_rods=len(labels), bars=cp['bars_per_wing'])

# 12. spar / scarf / collars: no boss on the scarf, collar 2 fully on the bare 4 mm tube, bores on axis
B2 = json.load(open(f'{P}/P2_rods.json'))['bosses']
va = json.load(open(f'{O}/validation_revD.json'))['checks']
chk('spar_scarf_collars', max(b[1] for b in B2) < W.SPAR_SCARF_X[0] and W.COLLAR_X[1] - W.COLLAR_L / 2 > W.SPAR_SCARF_X[1] + 1.5
    and va['bore_continuity']['max_axis_deviation_mm'] < 0.2, last_P2_boss_end=round(max(b[1] for b in B2), 2),
    collar2_x=W.COLLAR_X[1], bore_axis_dev=va['bore_continuity']['max_axis_deviation_mm'])

# 13. sim: validation file all ok, interface sim_ready
sv = json.load(open(f'{R}/sim/validation.json'))
chk('sim_validation', sv['all_ok'] and I['sim']['sim_ready'], max_rel_js_py=sv['max_rel_js_py'], n_rows=len(sv['rows']))

# 14. coupons: watertight, on bed, C6 present with prediction under the G1 limit
C = json.load(open(f'{O}/coupons/coupons.json'))
chk('coupons', all(c['watertight'] and c['on_bed'] for c in C.values()) and C['C6_G1_root_6mm']['geometry']['predicted_defl_mm']['bonded_window'] <= 7.0
    and os.path.exists(f'{O}/coupons/TEST_CARDS.pdf'), n=len(C), total_print_min=round(sum(c['est_print_min'] for c in C.values()), 1))

json.dump(dict(fails=fails, results=res), open(f'{R}/analysis/revD/verify_revD.json', 'w'), indent=1, default=float)
print('\nFAILS:', fails or 'none')
sys.exit(1 if fails else 0)
