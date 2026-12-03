"""Rev D half-wing (right) mass properties + root interface -> out/revD_wing_interface.json.
Frame: wing frame (X span from the flap pivot, Y chord aft from the spar line, Z up; pivot axis along Y at
X 0, Z SPAR_Z). Printed parts: mesh volume centroid x density. Carbon: analytic tubes (6/4 incl. scarf,
telescoped 4/2.5), rods from their paths. Fabric: panel fabric polygons + LE wrap flaps (area centroid,
wrap at the spar). Adhesive: rev C 1.0 g spread along the spar + 0.02 g per bond window at its boss.
I_flap = sum m ((x)^2 + (z - SPAR_Z)^2) about the pivot axis; I_feather about the spar axis (X axis).
Usage: python3 analysis/revD/wing_mass_props.py [--note "..."]"""
import sys, json, math, time
sys.path.insert(0, '/home/rscl/sopdu-wing'); sys.path.insert(0, '/home/rscl/sopdu-wing/parts')
import numpy as np, trimesh
from shapely.geometry import Polygon
import wingspec as W
import panel_lib as PL

P = '/home/rscl/sopdu-wing/parts'; OUT = '/home/rscl/sopdu-wing/out'
ZC = W.SPAR_Z
items = []          # (group, name, mass_g, (x, y, z), material)


def add(group, name, m, c, mat, extra=None):
    items.append(dict(group=group, name=name, mass_g=float(m), cg=[float(v) for v in c], material=mat, **(extra or {})))


rho = dict(TPU=W.TPU_DENSITY, PA6=W.PA6_CF_DENSITY, PETG=W.PETG_CF_DENSITY, CF=W.CARBON_DENSITY)
for n, mat, r in [('P1', 'TPU 95A', rho['TPU']), ('P2', 'TPU 95A', rho['TPU']), ('P3', 'TPU 95A', rho['TPU']), ('P4', 'TPU 95A', rho['TPU']),
                  ('root_fitting', 'PA6-CF', rho['PA6']), ('root_rib', 'PA6-CF', rho['PA6']),
                  ('collar_1', 'PETG-CF', rho['PETG']), ('collar_2', 'PETG-CF', rho['PETG']), ('collar_3', 'PETG-CF', rho['PETG']),
                  ('spar_tip_plug', 'PETG-CF', rho['PETG'])]:
    tm = trimesh.load(f'{P}/{n}.stl')
    add('printed' if n.startswith('P') and len(n) == 2 else ('root' if n.startswith('root') else 'hardware'), n, tm.volume * r, tm.center_mass, mat)
# carbon tubes
A64 = math.pi / 4 * (W.SPAR_DOUBLER_OD ** 2 - W.SPAR_DOUBLER_ID ** 2)
xs0, xs1 = W.SPAR_SCARF_X
m_a = A64 * (xs0 - W.SPAR_DOUBLER_X0) * rho['CF']
xs = np.linspace(xs0, xs1, 200); od = np.array([W.spar_od_true(x) for x in xs]); Ax = math.pi / 4 * (od ** 2 - W.SPAR_DOUBLER_ID ** 2)
m_s = np.trapezoid(Ax, xs) * rho['CF']; x_s = np.trapezoid(Ax * xs, xs) / np.trapezoid(Ax, xs)
add('carbon', 'spar 6/4 pultruded X 8-310 (scarfed 295-310)', m_a + m_s,
    ((m_a * 0.5 * (W.SPAR_DOUBLER_X0 + xs0) + m_s * x_s) / (m_a + m_s), 0, ZC), 'CF pultruded 6x4')
A42 = math.pi / 4 * (W.SPAR_OD ** 2 - W.SPAR_ID ** 2)
add('carbon', f'spar 4/2.5 pultruded X {W.SPAR_CORE_X0:.0f}-{W.SPAR_X1}', A42 * (W.SPAR_X1 - W.SPAR_CORE_X0) * rho['CF'],
    (0.5 * (W.SPAR_CORE_X0 + W.SPAR_X1), 0, ZC), 'CF pultruded 4x2.5')
for n in ('P1', 'P2', 'P3', 'P4'):
    J = json.load(open(f'{P}/{n}_rods.json'))
    for r in J['rods']:
        p = np.asarray(r['path']); seg = np.linalg.norm(np.diff(p, axis=0), axis=1); mid = 0.5 * (p[1:] + p[:-1])
        L = r['cut_length']; c = (mid * seg[:, None]).sum(0) / seg.sum()
        add('rods', r['label'], math.pi / 4 * r['d'] ** 2 * L * rho['CF'], (c[0], c[1], W.FABRIC_Z + r['d'] / 2), 'CF rod 1.0 (uxcell)')
    # fabric: panel sheet (same as spec.fabric: outline from the fold line aft) + wrap flap wrapped round the spar
    import importlib
    tm = trimesh.load(f'{P}/{n}.stl')
    A = J['fabric_area_mm2']
    # sheet centroid ~ footprint of the panel's bed face aft of the fold line
    lo, hi = tm.bounds
    sec = tm.section(plane_origin=[0, 0, 0.2], plane_normal=[0, 0, 1])
    try:
        poly = max((Polygon(e[:, :2]).buffer(0) for e in sec.discrete), key=lambda g: g.area)
        cxy = (poly.centroid.x, poly.centroid.y)
    except Exception:
        cxy = (0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]))
    add('fabric', f'{n} fabric sheet', A * 1e-6 * W.FABRIC_GSM, (cxy[0], cxy[1], W.FABRIC_Z), f'Icarex PC31 {W.FABRIC_GSM:.0f} g/m2')
    w = J.get('wrap') or {}
    if w:
        add('fabric', f'{n} LE wrap flap', w['area_mm2'] * 1e-6 * W.FABRIC_GSM, (0.5 * sum(w['x_range']), 0.0, ZC), 'Icarex PC31')
    for (a, b) in J['bosses']:
        if J.get('windows'):
            pass
    nw = len(J.get('windows', []))
    for (a, b) in J['bosses'][:nw] if nw else []:
        add('adhesive', f'{n} bond-window epoxy @X{0.5 * (a + b):.0f}', 0.02, (0.5 * (a + b), 2.0, 2.5), 'laminating epoxy (wicked)')
add('adhesive', 'CA / epoxy (collars, bosses, scarf fillet, rod-root gel CA)', 1.1, (250.0, 2.0, ZC), 'CA + epoxy')

tot = sum(i['mass_g'] for i in items)
cg = np.sum([np.array(i['cg']) * i['mass_g'] for i in items], 0) / tot
Ifl = sum(i['mass_g'] * 1e-3 * ((i['cg'][0] * 1e-3) ** 2 + ((i['cg'][2] - ZC) * 1e-3) ** 2) for i in items)
Ife = sum(i['mass_g'] * 1e-3 * ((i['cg'][1] * 1e-3) ** 2 + ((i['cg'][2] - ZC) * 1e-3) ** 2) for i in items)
moving = [i for i in items if i['name'] != 'root_fitting']   # everything outboard of the pivot moves with the wing; the fitting too
groups = {}
for i in items:
    groups[i['group']] = round(groups.get(i['group'], 0) + i['mass_g'], 3)
excl_root = sum(i['mass_g'] for i in items if i['group'] != 'root')
res = dict(
    rev=W.REV, written=time.strftime('%Y-%m-%d %H:%M'), status='final (rev D wing integrator, end of run)' if '--final' in sys.argv else 'preliminary (rev D panels generated; docs/coupons pending)',
    frame='right wing; X span from the flap pivot, Y chord aft from the spar line, Z up (panel bed face Z=0); left wing = mirror in X',
    half_wing_mass_g=round(tot, 2), half_wing_excl_root_fitting_rib_g=round(excl_root, 2), target_excl_root_g=W.TARGET_WING_MASS_G,
    both_wings_g=round(2 * tot, 2), cg_mm=[round(v, 1) for v in cg],
    I_flap_about_pivot_kgm2=round(Ifl, 6), I_about_spar_axis_kgm2=round(Ife, 7),
    groups_g=groups, parts=[dict(i, mass_g=round(i['mass_g'], 3), cg=[round(v, 1) for v in i['cg']]) for i in items],
    root_interface=dict(
        pivot=dict(axis='Y', x=0.0, z=W.SPAR_Z, pin=f'hardened steel dowel {W.PIVOT_PIN_D:.0f} mm h6 (60 HRC), fitting bore {W.PIVOT_PIN_D + 0.2:.1f} (+ bronze/PTFE bushing option, 14/20 #5)'),
        pushrod_eye=dict(x=W.DRIVE_ARM_X, z=W.SPAR_Z, hole_d=W.PUSHROD_HOLE_D, horn_arm_mm=abs(W.DRIVE_ARM_X),
                         note='3x6 bearing / bushing at the eye recommended (20 #5); crank throws 5.5/6.8/8.0 mm -> +-20/25/30 deg on the 16 mm arm'),
        root_fitting=dict(stl='parts/root_fitting.stl', material=W.ROOT_MATERIAL, mass_g=round([i for i in items if i['name'] == 'root_fitting'][0]['mass_g'], 2),
                          envelope_mm=dict(x=[-18.6, 40.0], y=[-5.0, 5.0], z=[-1.6, 10.4]), thickness_y=10.0,
                          stroke_limit_deg=20, note='04: sized for +-20 deg at the gust load; rerun the fitting check before running +-25/30 deg strokes; replace every 25 flights (14), inspect every 5'),
        spar_socket=dict(x=[8.0, 40.0], bore=W.ROOT_SOCKET_BORE, spar='6/4 pultruded'),
        incidence_note='wing incidence is set by the body clevis (vehicle); wing frame Y axis = chord line at the root'),
    loads_for_vehicle=dict(note='per wing, from improve/04_root (rev C.3 loads; rev D wing is 8.6 g lighter -> inertial part lower)',
                           root_moment_cruise_Nm=[2.32, -0.90], root_moment_gust_Nm=[4.13, -2.59], pushrod_force_N=[145, 258]),
    wing_changes_for_vehicle=dict(
        D2_rod_roots='bond windows: every boss-rooted rod root bonded to the spar with wicked epoxy; root springs k = %.0f (6/4) / %.0f (4/2.5) N mm/rad; G1 10 g @ 100 mm: 5.58 / 5.76 mm (limit 7.0)' % (W.ROOT_K_DBL, W.ROOT_K_TUBE),
        D3_gull_tip='P4 pointed swept gull tip, spar ends X %.1f; first mode 32.9 Hz (29.9 with air) vs >= 12; FE twist at cruise 4.3-5.0 deg on P4 (strip model 8.2 -> 1.8)' % W.SPAR_X1,
        planform='chord(x) unchanged to X 512, then gull TE/LE (wingspec.trailing_edge_y / leading_edge_y); strip-model area (both wings) 0.2139 -> 0.2087 m2 (-2.4 %, the C.3 model used the full envelope incl. the finger slots); real membrane area per wing 93702 -> 96185 mm2 (+2.7 %, no slots)',
        washout='0 deg baseline; jig shims for 5/10 deg linear (collar 1 -> tip) in BUILD_NOTES step 11; sim option washout/washoutShape',
        stroke_limit='root fitting sized for +-20 deg at the gust load (04): re-check before +-25/30'),
    sim=dict(sim_ready=True, model='sim/model.js (rev D: v2 aero flag, washout, kRoot, gull strips, telescoped lineMass)',
             helper='sim/revd_eval.js: setup({aero, roots, washout, washoutShape, massKg, bodySCD, wingSCD, kT}) + evalPoint(ctx, {V, amp, f, alpha, fa, fp}); defaults v2 / bond-window roots / no washout',
             build_data='sim/build_data.json (python3 sim/build.py after any wing geometry change)',
             validation='python3 sim/validate.py -> all ok (v1 path bit-identical to the rev C port; rev D page derivation = analysis/revD_twist.py to 1e-4)',
             caveats=['gull-tip P4: strip model twist at X 460-520 is ~35 % above the FE (analysis/revD/p4_fea.json), at X 560-580 below it; P4 FE twist 4-5 deg at cruise',
                      'outer-wing stall at the old 12/20/3.5/6 cruise is worse than rev C.3 (v1 amax 24.5 vs 17.8 deg) because the gull tip twists less than the (unbuildable) fingers did -> re-sweep with washout 0/10 deg (linear to the tip)',
                      'unsteady: thrust x0.75-0.95, aero power x0.86-0.95 (12); v2 has no LEV overshoot']),
)
json.dump(res, open(f'{OUT}/revD_wing_interface.json', 'w'), indent=1)
print(json.dumps({k: v for k, v in res.items() if k not in ('parts',)}, indent=1)[:2500])
