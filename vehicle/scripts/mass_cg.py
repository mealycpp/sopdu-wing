"""Rev D full-vehicle mass & CG table (BODY frame: x aft of the spar/pivot line, y right, z up).
Real parts where they exist (drive STL/hardware, body STLs, 09 tail items); wing from out/revD_wing_interface.json
when published, else the lead's estimate. Battery position solved for the CG target (no ballast).
python3 mass_cg.py [battery: 3S450|2S650] [gps 0|1] [xcg_target_mm]"""
import json, math, os, sys, numpy as np
ROOT = '/home/rscl/sopdu-wing'; V = f'{ROOT}/vehicle'
BG = json.load(open(f'{V}/body/body_geom.json')); I_W = BG['I_W']; YP = BG['YP']
ci, si = math.cos(math.radians(I_W)), math.sin(math.radians(I_W))
U = np.array([ci, 0, -si]); WV = np.array([si, 0, ci])
def wing2body(P, side=1):
    X, Y, Z = P; b = X * np.array([0, 1.0, 0]) + Y * U + (Z - 4.4) * WV + np.array([0, YP, 0]); b[1] *= side; return b
def drive2body(P):
    X, Y, Z = P; return np.array([Y * ci + Z * si, X, -Y * si + Z * ci])
# ---------- wing
WI = f'{ROOT}/out/revD_wing_interface.json'
wing_src = 'ESTIMATE (lead): half-wing 40.0 g + PA6-CF root fitting 5.19 + rib 3.70; CG = rev C.3 wing CG (08 mass_cg.json)'
half_wing, root_fit, rib, wcg = 40.0, 5.19, 3.70, np.array([212.2, 48.1, 2.5])
if os.path.exists(WI):
    w = json.load(open(WI))
    half_wing = float(w['half_wing_excl_root_fitting_rib_g']); root_fit = float(w['root_interface']['root_fitting']['mass_g'])
    rib = float(w['half_wing_mass_g']) - half_wing - root_fit; wcg = np.array(w['cg_mm'])
    wing_src = f"out/revD_wing_interface.json ({w['written']}, {w['status']})"
W1 = half_wing + root_fit + rib
rows = []
def add(group, name, g, pos, src): rows.append(dict(group=group, item=name, g=round(float(g), 2), x=round(float(pos[0]), 1), y=round(float(pos[1]), 1), z=round(float(pos[2]), 1), source=src))
for s, lab in ((1, 'R'), (-1, 'L')):
    add('wing', f'wing {lab}: half-wing + root fitting (PA6-CF) + rib', W1, wing2body(wcg, s), wing_src)
# ---------- drive (ESC listed separately at its install position)
DM = json.load(open(f'{V}/drive/mass_revD.json')); DC = json.load(open(f'{V}/drive/drive_cg.json'))
esc = next(h for h in DM['hardware'] if h['item'].startswith('ESC'))['total_g']
dcg = (DC['mass'] * np.array(DC['cg_drive']) - esc * np.array([0, -30, -95])) / (DC['mass'] - esc)
add('drive', 'flapping drive (printed 48.7 g + motor + bearings/pins, ex ESC)', DM['drive_total_g'] - esc, drive2body(dcg), 'vehicle/drive/mass_revD.json + STL centroids')
add('drive', 'ESC 12 A BLHeli_S (neck avionics shelf)', esc, [-115, 0, -17], '17_power source; counted in the 89.7 g drive')
# ---------- body
TAG = f"_i{int(round(I_W)):02d}"
for n, p in BG['parts'].items():
    if n.startswith('drive_mount') and TAG not in n: continue      # other incidence options are not installed
    add('body', n.replace('.stl', ''), p['mass_g'], p['centroid'], f"STL volume x {p['material']}")
film_area = sum(p['area_m2'] for n, p in BG['parts'].items() if not n.startswith('drive_mount'))
add('body', f'covering film Oralight 43 g/m2 ({film_area:.3f} m2)', 43.0 * film_area, [-30, 0, -40], '43 g/m2 x printed-shell area (08 assumption)')
add('body', 'mount bonding (epoxy) + 6 x M2 self-tap', 1.0, [-10, 0, -70], 'estimate')
# ---------- tail (09 items, x aft of spar), boom re-cut to the rev D socket
TM = json.load(open(f'{ROOT}/improve/09_tail/tail_masses.json'))['items']
zt = {'tail': 2.0}
for it in TM:
    if it['name'].startswith('boom') or it['name'].startswith('2 x Emax') or it['name'].startswith('pushrods'): continue
    add('tail', it['name'], it['mass_g'], [it['x_mm'], 0, BG['BOOM']['z'] + 18.0], 'improve/09_tail tail_masses.json')
bx0 = BG['BOOM']['socket'][0] + 1.5; bx1 = 452.0
add('tail', f'boom 6/4 pultruded CF x {bx1 - bx0:.0f} mm (socket x {bx0:.0f} -> hub)', 1.55e-3 * math.pi / 4 * (36 - 16) * (bx1 - bx0), [(bx0 + bx1) / 2, 0, BG['BOOM']['z']], 'computed 1.55 g/cc')
add('tail', 'tail pushrods 2 x 1.0 CF x 540 + 0.8 wire ends', 2 * (1.55e-3 * math.pi / 4 * 1.0 * 540 + 0.15), [190, 0, BG['BOOM']['z']], 'computed')
add('avionics', '2 x Emax ES9051 tail servos (av deck)', 8.6, [-75, 0, -50], '09 (4.3 g each)')
add('avionics', 'flight controller Matek F411-WSE (neck shelf)', 8.5, [-135, 0, -17], '17_power (vendor)')
add('avionics', 'receiver ExpressLRS EP2 + antenna (neck shelf)', 1.0, [-120, 0, -15], '17_power (vendor)')
add('power', 'XT30 pair + battery/power leads + servo/signal leads', 5.5, [-100, 0, -40], '17_power (1.0 vendor + 4.5 estimate)')
add('solar', 'P1 solar harness (2 x 0.2 mm2 pairs via the fitting slots) + JST-PH (cells optional, D8)', 1.0, [-20, 0, -30], 'estimate')
add('misc', 'Dual Lock, zip ties, glue, battery strap', 3.0, [-60, 0, -50], '17_power estimate')
batt_opt = sys.argv[1] if len(sys.argv) > 1 else '3S450'; gps = int(sys.argv[2]) if len(sys.argv) > 2 else 0
xcg_t = float(sys.argv[3]) if len(sys.argv) > 3 else 25.0
if gps: add('avionics', 'GPS + compass Matek M10Q-5883 (optional, in the head)', 7.5, [-190, 0, -12], '17_power (vendor)')
BATT = {'3S450': (45.0, 'Tattu 450 mAh 3S 75C long (07 vendor)'), '2S650': (43.0, 'Tattu 650 mAh 2S (17 vendor)')}[batt_opt]
M0 = sum(r['g'] for r in rows); mx0 = sum(r['g'] * r['x'] for r in rows)
xb = (xcg_t * (M0 + BATT[0]) - mx0) / BATT[0]
lim = (BG['BATT']['nose_x'] + 36, BG['BATT']['x'][1] - 36)
xb_c = min(max(xb, lim[0]), lim[1])
add('power', f'LiPo {BATT[1]} on the neck tray', BATT[0], [xb_c, 0, BG['BATT']['deck_z'] + 9], f'position solved for CG {xcg_t} mm (tray range {lim[0]:.0f}..{lim[1]:.0f})')
M = sum(r['g'] for r in rows); cg = np.array([sum(r['g'] * r[k] for r in rows) / M for k in 'xyz'])
Iyy = sum(r['g'] * ((r['x'] - cg[0]) ** 2 + (r['z'] - cg[2]) ** 2) for r in rows) * 1e-9   # kg m^2 (point masses)
groups = {}
for r in rows: groups[r['group']] = groups.get(r['group'], 0) + r['g']
out = dict(I_W=I_W, battery=batt_opt, gps=bool(gps), AUW_g=round(M, 1), cg_mm=np.round(cg, 1).tolist(), xcg_target=xcg_t, battery_x=round(xb_c, 1), battery_x_unclamped=round(xb, 1),
           groups={k: round(v, 1) for k, v in groups.items()}, Iyy_kgm2_pointmass=round(Iyy, 5), wing_source=wing_src, rows=rows)
json.dump(out, open(f'{V}/mass_cg_{batt_opt}_gps{gps}.json', 'w'), indent=1)
if __name__ == '__main__':
    for r in rows: print(f"{r['group']:9s} {r['item'][:70]:70s} {r['g']:7.2f}  x {r['x']:7.1f} z {r['z']:6.1f}")
    print('groups', out['groups']); print('AUW', out['AUW_g'], 'CG', out['cg_mm'], 'battery x', out['battery_x'], '(unclamped', out['battery_x_unclamped'], ')', 'Iyy', out['Iyy_kgm2_pointmass'])
