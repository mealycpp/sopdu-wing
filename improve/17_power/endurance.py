"""Power chain + battery/endurance trade -> power_budget.csv, endurance.csv.
Inputs: mass_budget.json (budget.py), power_model.json (power_model.js = sim/model.js at the real AUW)."""
import csv, json, os
HERE = os.path.dirname(os.path.abspath(__file__))
MB = json.load(open(os.path.join(HERE, 'mass_budget.json')))
PM = json.load(open(os.path.join(HERE, 'power_model.json')))

# efficiencies: (nominal, conservative)
ETA = {'gearbox+linkage': (0.82, 0.75),   # 3 spur stages 0.95-0.97 each x crank/pushrod 0.95
       'motor': (0.75, 0.65),             # small outrunner at part load; MDPI Actuators 10(3):52 measured 0.8 on a micro flapper motor
       'esc': (0.93, 0.90)}
AVI = {'flight controller F411 (+BEC loss)': (0.6, 0.8), 'ELRS receiver (telemetry on)': (0.15, 0.3), 'GPS M10Q': (0.15, 0.25),
       'tail servos 2x ES9051 (average, active trim)': (0.5, 1.2), 'MPPT quiescent': (0.05, 0.1)}
FEATHER_SERVO_W_PER_WING = (3.0, 6.0)    # electrical; shaft avg+ ~0.4 W/wing at 0.15 N m peak (model); servo near 75 % stall torque
SOLAR_W = (2 * 0.30 * 0.9 * 0.7, 0.0)    # 2 modules x 0.30 W full sun x MPPT 0.9 x ~0.7 mean incidence while flapping; conservative: no sun
USABLE = {450: (0.80, 0.75), 650: (0.80, 0.75), 850: (0.80, 0.75)}
VNOM = 7.4

def chain(Pshaft_wing, col, feather):
    eta = ETA['gearbox+linkage'][col] * ETA['motor'][col] * ETA['esc'][col]
    Pdrive = Pshaft_wing / eta
    Pavi = sum(v[col] for v in AVI.values())
    Pf = 2 * FEATHER_SERVO_W_PER_WING[col] if feather else 0.0
    return eta, Pdrive, Pavi, Pf, Pdrive + Pavi + Pf

pts = {}
for p in PM['points']: pts[(p['tag'], round(p['auw_g'], 1))] = p
def nearest(tag, auw):
    k = min((k for k in pts if k[0] == tag), key=lambda k: abs(k[1] - auw)); return pts[k]
def reopt(auw, kind):
    k = min(PM['reopt'], key=lambda a: abs(float(a) - auw)); return PM['reopt'][k][kind], float(k)

rows = []
for mah in (450, 650, 850):
    for feather in (False, True):
        key = '%d%s' % (mah, '+feather' if feather else '')
        for col, cname in ((0, 'nominal'), (1, 'conservative')):
            auw = MB['auw'][key][col]
            cases = []
            if not feather:
                cases.append(('fixed cruise 12 m/s +-20 deg 3.5 Hz 6 deg (LES thrust)', nearest('cruise 12/20/3.5/6', auw)))
                r, a = reopt(auw, 'lesRule'); cases.append(('re-optimised at this AUW (LES rule)', r))
            else:
                cases.append(('feathered 11 m/s +-35 4 Hz 6 deg th0 20 psi 60 (normal thrust)', nearest('feather 11/35/4/6 th20 psi60', auw)))
                r, a = reopt(auw, 'featherNormal'); cases.append(('feathered re-optimised at this AUW (normal thrust)', r))
            for cname2, p in cases:
                if p is None: continue
                LW = p['Lmean_N'] / (auw * 1e-3 * 9.81)
                eta, Pd, Pa, Pf, Pe = chain(p['P'], col, feather)
                Ps = SOLAR_W[col]
                Wh = mah * 1e-3 * VNOM * USABLE[mah][col]
                rows.append(dict(battery_mAh=mah, feathering=feather, estimate=cname, AUW_g=round(auw, 1), case=cname2,
                    V=p['V'], stroke=p['amp'], f=p['f'], incidence=p['alpha'], th0=p['fa'], psi=p['fp'],
                    L_over_W=round(LW, 3), stall_pct=round(100 * p['stall']), T_normal=round(p['T'], 3), T_LES=round(p['Tles'], 3), drag=round(p['drag'], 3),
                    P_aero_W=round(p['Paero'], 2), P_inertial_W=round(p['Pin'], 2), P_shaft_W=round(p['P'], 2), eta_drive=round(eta, 3),
                    P_drive_elec_W=round(Pd, 1), P_avionics_W=round(Pa, 2), P_feather_servos_W=round(Pf, 1), P_solar_W=round(Ps, 2),
                    P_battery_W=round(Pe - Ps, 1), I_A=round((Pe - Ps) / VNOM, 2), usable_Wh=round(Wh, 2),
                    endurance_min=round(60 * Wh / (Pe - Ps), 1), rod_MPa=round(p['rod']), spar_MPa=round(max(p['sRoot'], p['sD'])),
                    hinge_moment_pk_Nm=round(p['hingeMomentPk_Nm'], 2)))
with open(os.path.join(HERE, 'endurance.csv'), 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
with open(os.path.join(HERE, 'power_budget.csv'), 'w', newline='') as fh:
    w = csv.writer(fh); w.writerow(['stage', 'item', 'nominal', 'conservative', 'unit', 'basis'])
    for k, v in ETA.items(): w.writerow(['efficiency', k, v[0], v[1], '-', 'stated assumption'])
    w.writerow(['efficiency', 'drive chain product', round(ETA['gearbox+linkage'][0] * ETA['motor'][0] * ETA['esc'][0], 3), round(ETA['gearbox+linkage'][1] * ETA['motor'][1] * ETA['esc'][1], 3), '-', 'product'])
    for k, v in AVI.items(): w.writerow(['avionics', k, v[0], v[1], 'W', 'estimate from typical draw'])
    w.writerow(['feather', 'feather servo electrical per wing', *FEATHER_SERVO_W_PER_WING, 'W', 'estimate; model shaft load in power_model.json'])
    w.writerow(['solar', '2x MPT6-75 in flight', round(SOLAR_W[0], 2), SOLAR_W[1], 'W', '0.30 W/module full sun (Robo Raven III paper) x 0.9 x 0.7'])
    for m, u in USABLE.items(): w.writerow(['battery', '2S %d usable fraction' % m, *u, '-', 'of nominal 7.4 V x mAh'])
for r in rows:
    print('%3d %-5s %-12s AUW %5.1f | %-58s V%4.1f A%4.1f f%4.2f a%4.1f LW %.3f st%3d | Psh %5.1f Pbat %5.1f | %5.1f min' % (
        r['battery_mAh'], r['feathering'], r['estimate'], r['AUW_g'], r['case'], r['V'], r['stroke'], r['f'], r['incidence'], r['L_over_W'], r['stall_pct'], r['P_shaft_W'], r['P_battery_W'], r['endurance_min']))
