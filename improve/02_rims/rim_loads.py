"""02_rims: load-based check of the non-rod TPU (rims, LE strip, solar frame, peg pads, P4 barbs, vein TPU round channels).
Loads: loads.json (sim/model.js at 12 m/s/+-20/3.5 Hz/6 deg and 6 m/s/+-30/4.5 Hz/14 deg) + fabric pretension bound.
Writes rim_loads.json. Run: node loads.js && python rim_loads.py"""
import sys, json, math
sys.path.insert(0, '/home/rscl/sopdu-wing'); sys.path.insert(0, '/home/rscl/sopdu-wing/parts')
import numpy as np
import wingspec as W
HERE = '/home/rscl/sopdu-wing/improve/02_rims'
LD = json.load(open(f'{HERE}/loads.json'))
xs = np.array(LD['xs']); gap = np.array(LD['gap'], float); fing = np.array(LD['finger'])
cs = math.cos(math.radians(W.VEIN_SWEEP_DEG))
ET = {'nom': 20000.0, 'soft': 10000.0, 'stiff': 40000.0}     # fabric E*t N/m (project value 20000; +-2x)
E_TPU = {'datasheet_XY': 9.2, 'nominal': 26.0, 'stiff': 60.0}  # MPa (Bambu TDS XY 9.2; project nominal 26; PolyFlex-class 60)
S_TPU = 29.6                                                  # MPa tensile, Bambu TPU 95A TDS (X-Y); Z 23.2
S_TPU_Z = 23.2
T0S = (0.0, 25.0, 50.0)                                       # fabric pretension bound N/m (hand-taut on the bed; not measured)
# chordwise load shape of the strip model (sim/model.js makeGeom): sqrt((1-xi)/xi), mean 1 on xi in [0.005,1]
xi = np.linspace(0.005, 1, 60); sh = np.sqrt((1 - xi + 1e-3) / xi); sh /= np.trapezoid(sh, xi)
shape = lambda x: float(np.interp(x, xi, sh))


def membrane_T(p, L_mm, Et, T0=0.0):
    """Cylindrical membrane strip span L under p with pretension T0: T = pL^2/(8d), T = T0 + Et*8d^2/(3L^2)."""
    L = L_mm * 1e-3
    if p <= 0: return T0, 0.0
    f = lambda d: p * L * L / (8 * d) - T0 - Et * 8 * d * d / (3 * L * L)
    lo, hi = 1e-9, L
    for _ in range(200):
        m = 0.5 * (lo + hi)
        lo, hi = (m, hi) if f(m) > 0 else (lo, m)
    d = 0.5 * (lo + hi)
    return p * L * L / (8 * d), d * 1e3


out = dict(inputs=dict(Et_N_per_m=ET, E_TPU_MPa=E_TPU, TPU_strength_MPa=dict(XY=S_TPU, Z=S_TPU_Z,
           src='Bambu TPU 95A Technical Data Sheet (ISO 527)'), pretension_bound_N_per_m=T0S,
           LE_local_pressure_factor_xi0p05=round(shape(0.05), 2)), ops={})
rods = {p: json.load(open(f'{HERE}/gen/out_baseline/{p}_rods.json')) for p in ('P1', 'P2', 'P3', 'P4')}
pan = json.load(open(f'{HERE}/gen/out_baseline/revC_panels.json'))['panels']

for op, R in LD['ops'].items():
    qcn = np.array(R['qcnPk']); dp = np.array(R['dpPk'])
    o = dict(V=R['V'], amp=R['amp'], f=R['f'], alpha=R['alpha'], L_W=round(R['LW'], 3))
    # ---------------- A. membrane between rods (main panels, X < 470)
    rows = []
    for j, x in enumerate(xs):
        if fing[j] or x >= 470: continue
        L = gap[j] * cs
        p_mean = qcn[j] + dp[j]
        p_le = qcn[j] * shape(0.05) + dp[j]          # local peak near the LE strip (xi 0.05)
        for T0 in T0S:
            T, d = membrane_T(p_mean, L, ET['nom'], T0); Tl, dl = membrane_T(p_le, L, ET['nom'], T0)
            rows.append(dict(x=float(x), span=round(L, 1), p_mean=round(p_mean), p_LE=round(p_le), T0=T0,
                             T_mean=round(T, 1), sag_mean=round(d, 2), T_LE=round(Tl, 1), sag_LE=round(dl, 2)))
    Tmax = max(r['T_LE'] for r in rows if r['T0'] == 0); Tmax50 = max(r['T_LE'] for r in rows if r['T0'] == 50)
    o['A_membrane'] = dict(p_mean_peak_Pa=round(float(max(qcn + dp))), p_LE_local_peak_Pa=round(max(r['p_LE'] for r in rows)),
        T_max_N_per_m_T0_0=Tmax, T_max_N_per_m_T0_50=Tmax50,
        sag_max_mm=max(r['sag_mean'] for r in rows if r['T0'] == 0),
        fabric_strain_max_pct={k: round(100 * Tmax50 / v, 3) for k, v in ET.items()},
        TPU_stress_strain_compatible_MPa={f'{ke}_{kE}': round(E * Tmax50 / Et, 3) for ke, Et in ET.items() for kE, E in E_TPU.items()},
        note='TPU bonded to the fabric is strain-controlled: sigma = E_TPU * T/Et, independent of the TPU width', rows=rows)
    # ---------------- B. trailing-edge scallop edge cable (free edge). Pressure -> 0 at the TE (shape(1)=0),
    # so the only chordwise tension reaching the free edge is the pretension T0c.
    import panel_lib as PL
    tn = np.array(PL.TIP_NODES); Lsc = float(np.diff(tn).max()); s = PL.SCALLOP
    B = dict(scallop_span_max_mm=round(Lsc, 1), scallop_depth_mm=s, cases=[])
    for T0 in T0S[1:]:
        F = T0 * (Lsc * 1e-3) ** 2 / (8 * s * 1e-3)                  # N, cable tension along the rim
        for w in (0.9, 0.45):
            A = w * W.RIM_HEIGHT
            for weff_lbl, weff in (('upper bound: fabric only under the rim', w), ('shear-lag band L/4', Lsc / 4)):
                for kE in ('nominal', 'stiff'):
                    E = E_TPU[kE]; k = E * A + ET['nom'] * 1e-3 * weff      # N per unit strain
                    eps = F / k
                    tau = E * A * eps / (2 * w * 5.0)                         # TPU share into the bond over 5 mm, 2 faces
                    B['cases'].append(dict(T0=T0, rim_w=w, w_eff=weff_lbl, E_TPU=E, F_edge_N=round(F, 2),
                        strain_pct=round(100 * eps, 2), sigma_TPU_MPa=round(E * eps, 2), SF_vs_29p6=round(S_TPU / max(E * eps, 1e-9), 1),
                        bond_shear_MPa=round(tau, 3)))
    o['B_TE_edge_cable'] = B
    # ---------------- C. LE strip between bosses (no-wrap bound; with the C.3 wrap the fabric loop carries it to the spar)
    gaps_b = []
    for p, J in rods.items():
        b = sorted(J['bosses'])
        gaps_b += [b[i + 1][0] - b[i][1] for i in range(len(b) - 1)]
    S = max(gaps_b)
    Tc = max(Tmax, 50.0)   # chordwise tension at the LE: <= spanwise peak (pressure is carried spanwise) or the pretension bound
    C = dict(max_free_span_between_bosses_mm=round(S, 1), T_chordwise_bound_N_per_m=round(Tc, 1), cases=[])
    for b in (2.0, 0.9, 0.45):
        h = W.RIM_HEIGHT; w = Tc * 1e-3
        for kE in ('nominal', 'stiff'):
            EI = E_TPU[kE] * h * b ** 3 / 12
            C['cases'].append(dict(width=b, E_TPU=E_TPU[kE], inplane_beam_sigma_MPa=round(w * S * S / 12 / (h * b * b / 6), 1),
                                   inplane_defl_mm=round(w * S ** 4 / (384 * EI), 1),
                                   fabric_strain_controlled_sigma_MPa=round(E_TPU[kE] * Tc / ET['nom'], 3)))
    C['reading'] = ('As an in-plane beam the TPU strip deflects >> 1 mm at any width (2.0 included): it never carried the LE '
                    'tension. Rev C.3 wrap: the fabric loop round the spar carries it; the strip only sees fabric strain.')
    o['C_LE_strip'] = C
    # ---------------- D. peg pads: spanwise centrifugal of each outboard panel at peak flap rate (collar pegs locate;
    # bosses are CA'd to the spar, so this is the un-bonded worst case)
    om = R['phid_max']; D_ = {}
    rod_lm = math.pi / 4 * 1.0 ** 2 * W.CARBON_DENSITY
    for p in ('P2', 'P3', 'P4'):
        J = rods[p]; m = pan[p]['mass_g'] + sum(r['length'] for r in J['rods']) * rod_lm + (J['fabric_area_mm2'] + J['wrap']['area_mm2']) * W.FABRIC_GSM * 1e-6
        x0, x1 = W.PANELS[p]; r_cg = 0.5 * (x0 + x1) * 1e-3 + 0.03       # + ~mean skew offset
        F = m * 1e-3 * om ** 2 * r_cg
        D_[p] = dict(panel_mass_g=round(m, 2), F_centrifugal_N=round(F, 3),
                     peg_bearing_MPa=round(F / (2 * W.COLLAR_PEG_D * W.PEG_PAD_H), 3),
                     tearout_MPa=round(F / (2 * 2 * (W.PEG_PAD_R - W.COLLAR_PEG_D / 2) * W.PEG_PAD_H), 3))
    o['D_peg_pads'] = D_
    # ---------------- E. solar cell on P1 (cell mass assumed 3-6 g; not specified in the project)
    x_c = 0.5 * (W.SOLAR_FRAME['x0'] + W.SOLAR_FRAME['x1']); j = int(np.argmin(abs(xs - x_c)))
    A_cell = (W.SOLAR_FRAME['x1'] - W.SOLAR_FRAME['x0']) * (W.SOLAR_FRAME['y1'] - W.SOLAR_FRAME['y0'])
    y_m = 0.5 * (W.SOLAR_FRAME['y0'] + W.SOLAR_FRAME['y1']) / W.chord(x_c)
    p_cell = qcn[j] * shape(y_m) + dp[j]
    acc = R['amp'] * math.pi / 180 * (2 * math.pi * R['f']) ** 2 * x_c * 1e-3
    perim = 2 * ((W.SOLAR_FRAME['x1'] - W.SOLAR_FRAME['x0']) + (W.SOLAR_FRAME['y1'] - W.SOLAR_FRAME['y0']))
    F_cell = p_cell * A_cell * 1e-6 + 0.006 * acc
    o['E_solar'] = dict(p_on_cell_Pa=round(p_cell), flap_accel_m_s2=round(acc, 1), F_cell_peak_N=round(F_cell, 2),
                        bond_line_N_per_mm=round(F_cell / perim, 4),
                        frame_lip_bond_MPa={w: round(F_cell / perim / w, 4) for w in (0.9, 0.45)},
                        note='cell mass 6 g assumed (upper bound); the cell also rests on and is bonded to the P1 vein tops')
    # ---------------- F. P4 barbs: TPU cantilever 0.8 x 0.8 from the rachis, tributary pressure
    p_f = float(max((qcn + dp)[fing])) if fing.any() else float(max(qcn + dp))
    Lb, trib = 10.0, 25.0
    F_ = dict(p_finger_peak_Pa=round(p_f), barb_len_mm=Lb, tributary_mm=trib, cases=[])
    for kE in ('datasheet_XY', 'nominal', 'stiff'):
        EI = E_TPU[kE] * 0.8 ** 4 / 12
        wl = p_f * 1e-6 * trib
        F_['cases'].append(dict(E_TPU=E_TPU[kE], EI_Nmm2=round(EI, 2), tip_defl_mm=round(wl * Lb ** 4 / (8 * EI), 1)))
    F_['reading'] = 'deflection >= barb length: the barbs carry no pressure; the membrane spans rachis-to-rim by tension'
    o['F_barbs'] = F_
    # ---------------- G. vein TPU round the channel: roof/walls when the fabric pulls away from the rod
    wline = max(qcn + dp) * 1e-6 * max(gap) * cs                       # N/mm along the vein
    rod_inertia = 1.217e-3 * 1e-3 * R['amp'] * math.pi / 180 * (2 * math.pi * R['f']) ** 2 * 0.58   # N/mm at the tip
    wl = wline + rod_inertia
    o['G_vein_TPU'] = dict(line_load_N_per_mm=round(wl, 5), roof_bending_MPa=round(wl * 1.2 ** 2 / 8 / (0.4 ** 2 / 6), 3),
                           wall_tension_MPa=round(wl / 2 / 0.45, 4),
                           TPU_share_of_vein_EI_pct=round(100 * 26 * ((2.1 * 2.0 ** 3 - 1.2 * 1.2 ** 3) / 12) / (120e3 * math.pi / 64), 2),
                           reading='walls 1 line, roof 2 layers, floor 2 layers are process minima; stresses are ~0.01-0.1 MPa')
    out['ops'][op] = o
json.dump(out, open(f'{HERE}/rim_loads.json', 'w'), indent=1)
for op, o in out['ops'].items():
    A = o['A_membrane']
    print(op, 'L/W', o['L_W'], '| p_mean', A['p_mean_peak_Pa'], 'p_LE', A['p_LE_local_peak_Pa'], '| T max', A['T_max_N_per_m_T0_0'], '/', A['T_max_N_per_m_T0_50'],
          'N/m | eps', A['fabric_strain_max_pct'], '| sigma_TPU', {k: v for k, v in A['TPU_stress_strain_compatible_MPa'].items() if k.startswith('nom')})
    print('   TE cable', [(c['T0'], c['rim_w'], c['w_eff'][:5], c['E_TPU'], c['F_edge_N'], c['strain_pct'], c['sigma_TPU_MPa'], c['bond_shear_MPa']) for c in o['B_TE_edge_cable']['cases']])
    print('   LE strip', o['C_LE_strip']['max_free_span_between_bosses_mm'], o['C_LE_strip']['T_chordwise_bound_N_per_m'], [(c['width'], c['E_TPU'], c['inplane_beam_sigma_MPa'], c['inplane_defl_mm'], c['fabric_strain_controlled_sigma_MPa']) for c in o['C_LE_strip']['cases']])
    print('   pegs', o['D_peg_pads']); print('   solar', o['E_solar']); print('   barbs', o['F_barbs']['p_finger_peak_Pa'], o['F_barbs']['cases']); print('   vein', o['G_vein_TPU'])
