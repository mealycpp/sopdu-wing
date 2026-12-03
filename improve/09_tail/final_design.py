"""Final tail numbers for the recommended V-fan tail. Writes tail_results.json, figures."""
import json, math
import numpy as np
import tail_design as T, scan
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

TAIL = dict(xa=0.40, cr=0.198, ct=0.165, s=0.154, sweep_le=20, gam=35, yr=0.014, hf=0.28, y_cut=0.034, x_cut=0.033)
XCG = 0.030           # recommended CG, m aft of the wing spar (root leading edge)
I_W = 4.0             # wing root incidence to the body datum, deg (body ~level at 12 m/s)
SERVO_T = 0.0834      # Emax ES9051 stall torque at 4.8 V, N m (servodatabase: 11.81 oz-in)
VMAX = 14.0           # 12 m/s cruise + gust/dive margin

def main():
    global TD, ev, out, rows
    TD = T.tail_derivs(TAIL)
    ev = scan.evaluate(TAIL)
    c = T.MAC
    out = dict(tail=TAIL, wing=dict(S=T.S_W, MAC=c, AR=T.AR_W, b=T.B_W, x_ac_wing_mm=None), TD=TD,
               np_nom_mm=[x * 1000 for x in ev['np_nom']], np_pes_mm=[x * 1000 for x in ev['np_pes']],
               cg_aft_limit_mm=ev['aft'] * 1000, cg_fwd_limit_mm=ev['fwd'] * 1000, xcg_mm=XCG * 1000, speeds=scan.SPEEDS)
    # wing a.c. from the polar (mean over speeds)
    acs = []
    for V in scan.SPEEDS:
        P = T.polar(V); acs.append(-np.gradient(P['M'], P['a'])[8:20].mean() / np.gradient(P['L'], P['a'])[8:20].mean())
    out['wing']['x_ac_wing_mm'] = float(np.mean(acs) * 1000)
    # volume coefficients (projected, about the recommended CG)
    g = math.radians(TAIL['gam']); lt = TD['x_t'] - XCG
    Sh, Sv = TD['S'] * math.cos(g) ** 2, TD['S'] * math.sin(g) ** 2
    out['volumes'] = dict(S_t=TD['S'], S_t_over_S=TD['S'] / T.S_W, l_t=lt, Vh_geom=TD['S'] * math.cos(g) * lt / (T.S_W * c),
                          Vh_eff_cos2=Sh * lt / (T.S_W * c), Vv_eff_sin2=Sv * (TD['x_y'] - XCG) / (T.S_W * T.B_W),
                          aS_per_rad=TD['aS'], aS_ratio=TD['aS'] / TD['S'])
    # static margin and trim per speed at the recommended CG
    rows = []
    for k, V in enumerate(scan.SPEEDS):
        r = T.trim(TAIL, TD, V, XCG, eta=0.8, kap=1.0, h=0.04, cm0=0.0, i_w=I_W)
        rp = T.trim(TAIL, TD, V, XCG, eta=0.6, kap=1.0, h=0.04, cm0=-0.03, i_w=I_W)
        rm = T.trim(TAIL, TD, V, XCG, eta=0.6, kap=1.0, h=0.04, cm0=+0.03, i_w=I_W)
        rows.append(dict(SM_nom=(ev['np_nom'][k] - XCG) / c, SM_pes=(ev['np_pes'][k] - XCG) / c, **r,
                         delta_cm0_minus=rp['delta'], delta_cm0_plus=rm['delta']))
    out['trim'] = rows
    # fixed tail setting: servo neutral = cruise trim (12 m/s)
    out['tail_setting_deg'] = rows[0]['delta']
    # directional / lateral
    cnb_t = -TD['Yb'] * (TD['x_y'] - XCG) / (T.S_W * T.B_W)
    cnb_f = -1.3 * T.FUS['vol'] / (T.S_W * T.B_W)
    out['directional'] = dict(Cn_beta_tail=cnb_t, Cn_beta_fus=cnb_f, Cn_beta=cnb_t + cnb_f,
                              Cn_delta_diff_per_rad=-TD['Y_dy'] * (TD['x_y'] - XCG) / (T.S_W * T.B_W),
                              Cl_delta_diff_per_rad=TD['R_dy'] / (T.S_W * T.B_W),
                              beta_trim_per_10deg_diff=math.degrees(-TD['Y_dy'] * math.radians(10) / -TD['Yb']) if TD['Yb'] else None)
    # servo torque: VLM hinge derivative + CP-shift allowance (low-AR CP moves aft with alpha: +0.10 c_half),
    # worst case at VMAX with |alpha_local| = 15 + 6 (flapping heave) deg ... capped by panel CN_max 1.0
    q = 0.5 * T.RHO * VMAX ** 2
    S_half = TD['S'] / 2; c_half = (TAIL['cr'] + TAIL['ct']) / 2
    a_loc = math.radians(15 + 6)
    N_half = min(q * TD['aS_d'] / 2 * a_loc, q * S_half * 1.0)
    hm_vlm = abs(TD['hm_d']) * q * a_loc
    hm_shift = N_half * 0.10 * c_half
    hm_tot = hm_vlm + hm_shift
    out['servo'] = dict(q_Pa=q, N_half_N=N_half, hinge_vlm_Nm=hm_vlm, hinge_cp_shift_Nm=hm_shift, hinge_total_Nm=hm_tot,
                        required_with_SF2_Nm=2 * hm_tot, servo='Emax ES9051 4.3 g, 0.083 N m @4.8 V',
                        servo_margin=SERVO_T / (2 * hm_tot),
                        hinge_to_cp_mm=TD['hm_d'] / (TD['aS_d'] / 2) * 1000)
    # pitch oscillation from the flapping moment (body response, Iyy estimate filled by masses.py)
    P = T.polar(12); out['flap_moment_1st_harmonic_Nm_12ms'] = float(np.interp(4.5, P['a'], P['M1']))
    json.dump(out, open('tail_results.json', 'w'), indent=1, default=float)

    # ---------- figures ----------
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.2))
    ax[0].plot(scan.SPEEDS, out['np_nom_mm'], 'o-', label='neutral point, nominal (eta 0.8, deps x1, h 40)')
    ax[0].plot(scan.SPEEDS, out['np_pes_mm'], 's--', label='neutral point, pessimistic (eta 0.6, deps x1.5, h 60)')
    ax[0].axhline(out['wing']['x_ac_wing_mm'], color='k', lw=0.8, ls=':', label='wing a.c. (model)')
    ax[0].axhspan(ev['fwd'] * 1000, ev['aft'] * 1000, color='g', alpha=0.15, label='allowed CG band')
    ax[0].axhline(XCG * 1000, color='g', lw=2, label='recommended CG 30 mm')
    ax[0].set_xlabel('flight speed, m/s'); ax[0].set_ylabel('mm aft of wing spar (root LE)'); ax[0].legend(fontsize=7); ax[0].grid(alpha=.3)
    ax[0].set_title(f'NP and CG band (MAC {c*1000:.0f} mm)')
    ax[1].plot(scan.SPEEDS, [r['delta'] for r in rows], 'o-', label='tail incidence, nominal')
    ax[1].fill_between(scan.SPEEDS, [r['delta_cm0_minus'] for r in rows], [r['delta_cm0_plus'] for r in rows], alpha=.2, label='Cm0 = -0.03..+0.03, eta 0.6')
    ax[1].plot(scan.SPEEDS, [r['alpha_t'] for r in rows], 's--', label='tail angle of attack')
    ax[1].plot(scan.SPEEDS, [r['body_pitch'] for r in rows], '^-', label='body pitch (i_w 4 deg)')
    ax[1].set_xlabel('flight speed, m/s'); ax[1].set_ylabel('deg'); ax[1].legend(fontsize=7); ax[1].grid(alpha=.3)
    ax[1].set_title('trim at CG 30 mm')
    plt.tight_layout(); plt.savefig('np_trim.png', dpi=130)
    print(json.dumps({k: out[k] for k in ('volumes', 'directional', 'servo', 'tail_setting_deg', 'cg_fwd_limit_mm', 'cg_aft_limit_mm')}, indent=1, default=float))
    print(out['wing'])
    for r in rows: print({k: round(v, 3) if isinstance(v, float) else v for k, v in r.items()})

if __name__ == '__main__':
    main()
