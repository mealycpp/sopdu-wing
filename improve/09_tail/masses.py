"""Tail mass breakdown, body-frame CG, wing chordwise CG, and the CG the fuselage must achieve.
x = mm aft of the wing spar (root leading edge). Wing numbers from the rev C.3 STLs / BUILD_NOTES."""
import io, contextlib, json, math, sys
import numpy as np, trimesh
sys.path.insert(0, '/home/rscl/sopdu-wing')
import wingspec as W
with contextlib.redirect_stdout(io.StringIO()):
    import gen_tail as G
H = G.HERE; P = '/home/rscl/sopdu-wing/parts'
d = json.load(open(f'{H}/tail_parts.json')); res = json.load(open(f'{H}/tail_results.json'))
CF = W.CARBON_DENSITY
items = []
def add(name, m, x, where='tail'): items.append(dict(name=name, mass_g=round(m, 2), x_mm=round(x, 1), where=where))
# halves: TPU part COM in body frame (both halves same x)
half = G.to_body(trimesh.load(f'{H}/tail_half_R.stl'), 1)
add('tail half TPU x2', 2 * d['parts']['tail_half_R']['mass_g'], half.center_mass[0])
fab_c = G.OUT.centroid; add('ripstop x2', 2 * d['fabric']['mass_g'], G.HX + fab_c.y)
rod_l = sum(r['length'] for r in d['rays']); rod_x = sum(r['length'] * np.mean(np.asarray(r['path'])[:, 1]) for r in d['rays']) / rod_l
add('1.0 rods x2 (6 per half)', 2 * d['rod_mass_g_per_half'], G.HX + rod_x)
add('hinge tubes 4/2.5 x2', 2 * d['tube']['mass_g'], G.HX)
add('hub PETG-CF', d['parts']['tail_hub']['mass_g'], G.HX - 12)
add('horns x2', 2 * d['parts']['tail_horn']['mass_g'], G.HX)
BOOM_X0, BOOM_X1 = 170.0, G.HX - 30 + 25          # boom from the fuselage socket (assumed 30 mm engagement from x 170) into the hub
boom_g = (BOOM_X1 - BOOM_X0) * math.pi / 4 * (6 ** 2 - 4 ** 2) * CF
add('boom 6/4 carbon %.0f mm' % (BOOM_X1 - BOOM_X0), boom_g, 0.5 * (BOOM_X0 + BOOM_X1))
push_g = 2 * (290 * math.pi / 4 * 1.0 ** 2 * CF + 0.25)          # uxcell 1.0 rod + 2 wire Z-ends each
add('pushrods x2 (1.0 carbon + 0.8 wire ends)', push_g, 300.0)
add('adhesive (CA/epoxy)', 1.0, G.HX + 30)
tail_m = sum(i['mass_g'] for i in items); tail_mx = sum(i['mass_g'] * i['x_mm'] for i in items)
add('2 x Emax ES9051 servo (in fuselage)', 8.6, 150.0, 'fuselage')
# wing chordwise CG (one half), wing frame Y = body x
wing = []
for nm in ('P1', 'P2', 'P3', 'P4'):
    t = trimesh.load(f'{P}/{nm}.stl'); wing.append((t.volume * W.TPU_DENSITY, t.center_mass[1]))
wing.append((6.85 + 7.35 + 0.94, 0.0))                        # spar, doubler, collars/plug on the spar line
rods = []
for nm in ('P1', 'P2', 'P3', 'P4'):
    for r in json.load(open(f'{P}/{nm}_rods.json'))['rods']:
        p = np.asarray(r['path']); rods.append((r['length'], p[:, 1].mean()))
rl = sum(a for a, _ in rods); wing.append((4.31, sum(a * b for a, b in rods) / rl))
xs = np.linspace(40, 590, 500); cs = np.array([W.chord(x) for x in xs])
wing.append((2.89 + 1.0, np.trapezoid(cs * cs / 2, xs) / np.trapezoid(cs, xs)))   # fabric + glue at the area centroid
wing.append((6.19, 0.0)); wing.append((4.41, 95.0))                                  # root fitting (on the pivot), root rib (along the chord)
wm = sum(a for a, _ in wing); wx = sum(a * b for a, b in wing) / wm
out = dict(items=items, tail_mass_g=round(tail_m, 2), tail_x_mm=round(tail_mx / tail_m, 1), tail_moment_gmm=round(tail_mx),
           wing_half_mass_g=round(wm, 2), wing_x_mm=round(wx, 1))
AUW = 350.0; XCG = res['xcg_mm']; FWD, AFT = res['cg_fwd_limit_mm'], res['cg_aft_limit_mm']
m_rest = AUW - tail_m - 2 * wm
for nm, xc in (('target', XCG), ('fwd_limit', FWD), ('aft_limit', AFT)):
    out[f'rest_x_for_{nm}_mm'] = round((AUW * xc - tail_mx - 2 * wm * wx) / m_rest, 1)
out['rest_mass_g'] = round(m_rest, 1)
out['note'] = 'rest = fuselage, battery, motor/gearbox, crank, electronics, servos (everything except the 2 wings and the tail group)'
# battery-shift equivalent: a 50 g pack moved 10 mm shifts the CG by 50*10/350 = 1.4 mm
# pitch inertia estimate (about the CG), and pitch response to the first flapping harmonic
I = (tail_mx and sum(i['mass_g'] * 1e-3 * ((i['x_mm'] - XCG) * 1e-3) ** 2 for i in items if i['where'] == 'tail'))
I += 2 * sum(a * 1e-3 * ((b - XCG) * 1e-3) ** 2 for a, b in wing) + 2 * wm * 1e-3 * 0.06 ** 2          # wing chord spread
I += m_rest * 1e-3 * 0.07 ** 2                                                                       # rest: radius of gyration 70 mm (assumed)
w = 2 * math.pi * 3.5
M1 = res['flap_moment_1st_harmonic_Nm_12ms']
out['Iyy_kgm2'] = I; out['pitch_osc_deg_12ms'] = math.degrees(M1 / (I * w * w))
# tail pitch damping: M_q = -q eta aS l_t^2 / V ; time constant I / |M_q|
q = 0.5 * 1.225 * 144; Mq = q * 0.8 * res['TD']['aS'] * (res['TD']['x_t'] - XCG / 1000) ** 2 / 12.0
out['Mq_Nms'] = Mq; out['pitch_damping_tau_s'] = I / Mq
json.dump(out, open(f'{H}/tail_masses.json', 'w'), indent=1)
for i in items: print(i)
print({k: v for k, v in out.items() if k != 'items'})
