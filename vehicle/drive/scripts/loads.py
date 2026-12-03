"""Drive loads, Lewis tooth stress, pins/bearings/pushrod, motor operating points.  -> ../loads.json"""
import json, math, numpy as np, os
from crank_load import crank_load
from gears import lewis_Y
from design import GEARS, RATIO, R_CRANK, L_ROD
import motor as MOT
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
ETA = 0.96
UTS = {'PAHT-CF': 92.0, 'PETG-CF': 35.0}          # Bambu TDS, X-Y, dry
ALLOW_FAT = {k: 0.35 * v for k, v in UTS.items()}  # sustained (>1e6 cycles), printed, assumed knock-down
ALLOW_ST = {k: 0.50 * v for k, v in UTS.items()}   # short excursions (x30 point)
res = {'ratio': RATIO, 'points': {}}
from crank_load import HT
for key in HT['points']:
    c = crank_load(key); f = c['f']
    Tw = np.abs(c['Tc']).max()                     # per crank, peak
    T_A = Tw * (1 + 1 / ETA)                       # crank-A shaft carries both wings (in phase)
    n_crank = f * 60
    meshes = []
    def mesh(name, T_gear, zg, zp, m, b, n_pinion_rpm, pin_mat='PAHT-CF', gear_mat='PAHT-CF'):
        rg = m * zg / 2; Ft = T_gear / (rg * 1e-3)
        v = 2 * math.pi * n_pinion_rpm / 60 * (m * zp / 2 * 1e-3); Kv = (6.1 + v) / 6.1
        sp = Kv * Ft / (b * m * lewis_Y(zp)); sg = Kv * Ft / (b * m * lewis_Y(zg))
        d = dict(mesh=name, T_gear_Nm=round(T_gear, 3), Ft_N=round(Ft, 1), v_mps=round(v, 2), Kv=round(Kv, 2), b=b, m=m,
                 sigma_pinion=round(sp, 1), sigma_gear=round(sg, 1),
                 SF_pinion_fat=round(ALLOW_FAT.get(pin_mat, np.nan) / sp, 2) if pin_mat in ALLOW_FAT else None,
                 SF_gear_fat=round(ALLOW_FAT[gear_mat] / sg, 2), SF_pinion_UTS=round(UTS[pin_mat] / sp, 2) if pin_mat in UTS else None,
                 cycles_per_flap_pinion=round(n_pinion_rpm / n_crank, 2))
        meshes.append(d); return d
    g = GEARS
    # A-B mesh (gear B driven by A): T on B = Tw, 40:40
    mesh('final A -> B (40:40 m1.25)', Tw, 40, 40, 1.25, g['final']['bB'], n_crank)
    i3 = 40 / 16; i2 = 53 / 13; i1 = 56 / 12
    mesh('c2 pinion 16T -> final A (m1.25)', T_A, 40, 16, 1.25, g['c2_pin']['b'], n_crank * i3)
    T_c2 = T_A / i3 / ETA
    mesh('c1 pinion 13T -> c2 53T (m0.8)', T_c2, 53, 13, 0.8, g['c1_pin']['b'], n_crank * i3 * i2)
    T_c1 = T_c2 / i2 / ETA
    mesh('motor 12T -> c1 56T (m0.8)', T_c1, 56, 12, 0.8, g['c1_big']['b'], n_crank * i3 * i2 * i1, pin_mat='POM (bought)')
    # pins / bearings
    F = np.abs(c['F']).max()
    pin = dict(rod_F_pk_N=round(F, 1), rod_F_mean_N=round(float(np.mean(c['F'])), 1),
               crank_pin_4mm_double_shear_MPa=round(F / (2 * math.pi * 4 ** 2 / 4), 1),
               horn_pin_M2_double_shear_MPa=round(F / (2 * math.pi * 1.6 ** 2 / 4), 1),          # M2 minor ~1.6
               horn_eye_bearing_MPa=round(F / (2.0 * 10.0), 1),
               rod_684_static_ratio=round(225 / F, 2), rod_684_L10_hours=round((640 / F) ** 3 * 1e6 / (f * 3600), 0),
               root_fitting_design_rod_N=194.0, ratio_to_fitting_design=round(F / 194.0, 2))
    # pushrod buckling (PAHT-CF X-Y E 3860; section 4 (Y) x 13 (in-plane), pinned-pinned 45)
    I_weak = (8 - 2.5) * 4 ** 3 / 12; Pcr = math.pi ** 2 * 3860 * I_weak / L_ROD ** 2     # rev D: 8 wide body with 2.5 slot
    pin.update(rod_Euler_N=round(Pcr, 0), rod_buckling_SF=round(Pcr / F, 2), rod_axial_MPa=round(F / (4 * 5.5), 1))
    # rev D pivot boss (r 5, 3.05 bore) as a cantilever: half the pin load at 8 mm from the plate root
    Fpin = F * 1.05; Mb = Fpin / 2 * 8.0; Zb = math.pi * (10 ** 4 - 3.05 ** 4) / (32 * 10)
    pin.update(pivot_boss_MPa=round(Mb / Zb, 1), pivot_pin_3mm_bending_MPa=round(Fpin / 2 * 3.0 / (math.pi * 3 ** 3 / 32), 0))
    # motor operating point, 3S, ratio as built, rotor-only flywheel
    mo = MOT.run(key, RATIO, Vbatt=11.1)
    mo2 = MOT.run(key, RATIO, Vbatt=7.4)
    clean = lambda d: {k: (round(float(v), 3) if isinstance(v, (float, np.floating)) else v) for k, v in d.items()}
    res['points'][key] = dict(f=f, A=c['A'], crank_r=c['geom']['r'], rod_L=c['geom']['L'], T_crank_pk_per_wing=round(Tw, 3),
                              T_crank_mean_per_wing=round(float(c['Tc'].mean()), 3), T_crank_min=round(float(c['Tc'].min()), 3),
                              M_wing_pk=round(float(np.abs(c['Mw']).max()), 3), M_wing_mean=round(float(c['Mw'].mean()), 3),
                              P_wings_W=round(2 * c['Pmean'], 2), P_model_aero_W=round(2 * c['Paero_model'], 2),
                              P_model_inert_norecov_W=round(2 * c['Pin_model'], 2),
                              meshes=meshes, pins=pin, motor_3S=clean(mo), motor_2S=clean(mo2))
json.dump(res, open(os.path.join(OUT, 'loads.json'), 'w'), indent=1, default=float)
for k, p in res['points'].items():
    print(f"== {k}: f {p['f']} A {p['A']} r {p['crank_r']:.2f}  Tcrank pk/mean {p['T_crank_pk_per_wing']}/{p['T_crank_mean_per_wing']} N m per wing, P wings {p['P_wings_W']} W")
    for m in p['meshes']:
        print('   ', m['mesh'], 'Ft', m['Ft_N'], 'v', m['v_mps'], 'sig p/g', m['sigma_pinion'], m['sigma_gear'], 'SFfat p/g', m['SF_pinion_fat'], m['SF_gear_fat'])
    print('   pins', p['pins'])
    for lab in ('motor_3S', 'motor_2S'):
        o = p[lab]; print(f"   {lab}: duty {o['duty']} reached {o['reached']} f {o['f_got']:.2f} rpm {o['rpm_motor']:.0f} ripple {o['ripple_pct']:.1f}% I mean/rms/pk {o['I_mean']:.2f}/{o['I_rms']:.2f}/{o['I_pk']:.2f} Ibatt {o['I_batt']:.2f} Pbatt {o['P_batt']:.1f} eta {o['eta_sys']:.2f}")
