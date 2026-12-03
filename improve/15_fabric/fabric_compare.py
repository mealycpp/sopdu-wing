"""SOPDU rev C.3 membrane trade study (agent 15_fabric).

Wing-mass and porosity (lift-loss) numbers for candidate membrane materials.
Inputs are vendor/literature values cited in REPORT.md; derived values are marked.
Run: python3 fabric_compare.py  -> fabric_compare.json + printed table.
"""
import json, math, sys
sys.path.insert(0, '/home/rscl/sopdu-wing')
import numpy as np
import wingspec as W

OZ_YD2 = 33.906          # g/m^2 per oz/yd^2
CFM = 0.3048 / 60.0      # 1 ft^3/ft^2/min -> m/s
RHO = 1.225

# ---- half-wing fabric area (rev C.3, incl. LE wrap flap): validation_revC mass.fabric 3.2 g at FABRIC_GSM 31
A_F = 3.2 / W.FABRIC_GSM               # m^2
# planform area of one half-wing (spar line to TE, X 40..590) for the mean pressure check
xs = np.linspace(40, 590, 1101)
S_half = np.trapezoid([W.chord(x) for x in xs], xs) * 1e-6
AUW = 0.350 * 9.81
V = 12.0                               # recommended cruise
f_flap, amp = 3.5, math.radians(20)
r75 = 0.75 * 0.59
V_eff_max = math.hypot(V, 2 * math.pi * f_flap * amp * r75)

# ---- candidates: gsm, air-permeability (v_test m/s at dp_test Pa) or None=0, thickness mm, notes
# perm: 'cfm' at 125 Pa (ASTM D737 / 0.5 in H2O), 'cm3' = cm^3/cm^2/s (test dp not given; 125 Pa assumed)
C = [
 # name, gsm, (perm value, unit), thickness_mm, extra_g (per half wing, e.g. 2nd layer adhesive)
 ('Icarex PC31 (PU 2-side coated polyester)', 37.0, (0.02, 'cm3'), 0.05, 0.0),
 ('Polymax 42-Z seconds (coated polyester, US)', 42.0, (None, None), 0.06, 0.0),
 ('RBTR 0.75 oz MEMBRANE 10 ripstop nylon (calendered)', 0.75 * OZ_YD2, (4.4, 'cfm'), 0.04, 0.0),
 ('RBTR 0.56 oz MEMBRANE 7 ripstop nylon', 19.0, (56.3, 'cfm'), 0.03, 0.0),
 ('Kite spinnaker nylon 0.75 oz (Norlon-75 class)', 1.4 * OZ_YD2, (4.5, 'cfm'), 0.05, 0.0),
 ('DCF CT1E.08 0.51 oz (Dyneema composite)', 17.3, (0.0, 'cfm'), 0.04, 0.0),
 ('Mylar/PET film 12 um (48 ga)', 1390 * 12e-6 * 1000 / 1000 * 1000 / 1000, (0.0, 'cfm'), 0.012, 0.0),
 ('Tulle (40-60 gsm, 1 mm holes) + 12 um PET film', 50.0 + 16.7, (0.0, 'cfm'), 0.26, 0.5),
]
# PET density 1.39 g/cm3 -> 12 um = 16.7 g/m^2 (fix the expression above for clarity)
C[6] = ('Mylar/PET film 12 um (48 ga)', 1.39 * 12.0, (0.0, 'cfm'), 0.012, 0.0)

base_fabric_g = 3.2
rows = []
for name, gsm, (pv, pu), t, extra in C:
    m = gsm * A_F + extra
    if pv is None:
        K = None
    else:
        v = pv * CFM if pu == 'cfm' else pv * 1e-2   # cm3/cm2/s = cm/s -> m/s
        K = v / 125.0                                # m/(s Pa), Darcy (linear) fit through the test point
    if K is None:
        fl = fq = None
    else:
        # first-order thin-plate estimate: leak velocity w = K dp, dp ~ q CL, alpha_eff ~ CL/(2 pi)
        # lift loss fraction  f = w / (V alpha_eff) = 2 pi K q / V = pi rho V K  (CL cancels)
        fl = math.pi * RHO * V_eff_max * K
        # quadratic (Forchheimer) regime: v = v_test sqrt(dp/125); evaluate at mean cruise dp
        dp = AUW / (2 * S_half)
        w = K * 125 * math.sqrt(dp / 125)
        CL = dp / (0.5 * RHO * V * V)
        fq = w / (V * CL / (2 * math.pi))
    rows.append(dict(material=name, gsm=round(gsm, 1), thickness_mm=t,
                     half_wing_fabric_g=round(m, 2), delta_vs_spec_g=round(m - base_fabric_g, 2),
                     delta_AUW_both_wings_g=round(2 * (m - base_fabric_g), 2),
                     K_m_per_s_Pa=K, lift_loss_linear_pct=None if fl is None else round(100 * fl, 3),
                     lift_loss_quadratic_pct=None if fq is None else round(100 * fq, 3),
                     nozzle_gap_mm_layer3=round(0.2 - t, 3)))

# membrane sag scaling (revC_twist model: sag ~ (p L^4/(64 Et))^(1/3) -> sag ~ Et^-1/3), baseline Et 20 kN/m, 1.08 mm
sag = {Et: round(1.08 * (20000 / Et) ** (1 / 3), 2) for Et in (5000, 10000, 20000, 42000, 100000)}

# bond demand: membrane tension from the analysis peak pressure and sag (T = p L^2 / (8 d))
p_pk, L, d = 166.0, 0.0427, 1.08e-3
T = p_pk * L * L / (8 * d)            # N/m
out = dict(A_fabric_half_m2=round(A_F, 4), S_half_planform_m2=round(S_half, 4),
           mean_dp_Pa=round(AUW / (2 * S_half), 1), V=V, V_eff_max=round(V_eff_max, 2),
           rows=rows, sag_mm_vs_Et_N_per_m=sag,
           bond_demand=dict(tension_N_per_mm=round(T / 1000, 4),
                            shear_MPa_on_2p1mm_vein=round(T / 1000 / 2.1, 4),
                            literature_peel_N_per_mm_tulle_PLA_LohPei=round(34.35 / 25, 2)))
json.dump(out, open('/home/rscl/sopdu-wing/improve/15_fabric/fabric_compare.json', 'w'), indent=1)

print(f"fabric area/half-wing {A_F:.4f} m2, planform/half {S_half:.4f} m2, mean dp {out['mean_dp_Pa']} Pa, Veff {V_eff_max:.2f}")
print(f"{'material':52s} gsm   g/half  dAUW  lossLin%  lossQuad%  gap")
for r in rows:
    print(f"{r['material'][:52]:52s} {r['gsm']:5.1f} {r['half_wing_fabric_g']:6.2f} {r['delta_AUW_both_wings_g']:+5.2f} "
          f"{str(r['lift_loss_linear_pct']):>9s} {str(r['lift_loss_quadratic_pct']):>9s} {r['nozzle_gap_mm_layer3']:5.2f}")
print('sag vs Et', sag)
print('bond demand', out['bond_demand'])
