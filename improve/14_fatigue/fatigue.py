"""SOPDU wing rev C.3 -- fatigue / durability estimates. Inputs: loads.json (loads.js, validated sim model),
fit_fe.json / fit_fe2.json (root fitting FE re-analysis). Literature data used are listed in REPORT.md.
Every estimate prints its assumption set; ranges are carried as (low, nominal, high)."""
import json, math, numpy as np
HERE = '/home/rscl/sopdu-wing/improve/14_fatigue'
L = json.load(open(f'{HERE}/loads.json')); FE = json.load(open(f'{HERE}/fit_fe.json'))
CYC_FLIGHT = 3.5 * 600            # 2100 cycles / 10 min at 3.5 Hz
MIX = {'cruise': 0.9, 'climb': 0.1}   # assumed mission: 90 % cruise, 10 % high-power (normal-force-thrust point)
R = {}

def life_mix(N):   # Miner: flights to failure for the mission mix; N = dict op -> cycles to failure
    D = sum(MIX[o] * CYC_FLIGHT / N[o] for o in MIX)
    return 1.0 / D

# ---------------------------------------------------------------- 1. PETG(-CF) root fitting
# PETG FFF, longitudinal raster, R = 0.4, 5 Hz (J. Compos. Sci. 2021, 5(3), 76): Smax -> log10 Nf
petg = [(50, 3.73), (49, 3.80), (48, 4.09), (47, 4.17), (46, 4.25), (44, 4.43), (43, 4.49), (40, 4.63), (38, 4.74),
        (35, 4.83), (33, 4.91), (30, 4.99), (25, 5.11), (23, 5.20), (20, 5.27)]
SU = 52.0
def goodman_ar(sa, sm, su=SU): return sa / (1 - max(sm, 0) / su)
x = np.array([math.log10(goodman_ar(0.3 * s, 0.7 * s)) for s, _ in petg]); y = np.array([n for _, n in petg])
# Basquin on the equivalent fully reversed amplitude: log N = a + m log sar (fit on the long-life half, Smax <= 40)
sel = np.array([s <= 40 for s, _ in petg])
m_, a_ = np.polyfit(x[sel], y[sel], 1)
def N_petg(sa, sm, knock=1.0):
    sar = goodman_ar(sa / knock, sm / knock)
    return 10 ** (a_ + m_ * math.log10(sar))
R['petg_fit'] = dict(slope_logN_per_logS=m_, intercept=a_, sar_range=[10 ** x.min(), 10 ** x.max()],
                     note='Basquin fit to Goodman-equivalent amplitudes of the R=0.4 PETG data, Smax 20-40 MPa')
fit = {}
for op in ('cruise', 'climb', 'old'):
    h = FE[f'base_{op}']['hot']
    sa, sm = h['amp'], abs(h['mean'])   # bottom fibre carries the tensile mean (mirror of the top-fibre values)
    fit[op] = dict(sa=sa, sm=sm, sar=goodman_ar(sa, sm), N_petg=N_petg(sa, sm), N_cf_knock=N_petg(sa, sm, 0.8))
fit['flights_mix_petg'] = life_mix({o: fit[o]['N_petg'] for o in MIX})
fit['flights_mix_knock'] = life_mix({o: fit[o]['N_cf_knock'] for o in MIX})
fit['flights_cruise_only_knock'] = fit['cruise']['N_cf_knock'] / CYC_FLIGHT
try:
    F2 = json.load(open(f'{HERE}/fit_fe2.json'))
    for dw in ('0.6', '1.0', '1.4'):
        N = {}
        for op in MIX:
            h = F2[f'dw{dw}_{op}']['hot']; N[op] = N_petg(h['amp'], abs(h['mean']), 0.8)
        fit[f'socket_wall_plus{dw}'] = dict(flights_mix_knock=life_mix(N), cruise_amp=F2[f'dw{dw}_cruise']['hot']['amp'],
                                            climb_amp=F2[f'dw{dw}_climb']['hot']['amp'],
                                            dmass_g=F2[f'dw{dw}_cruise']['mass_g'] - F2['dw0.0_cruise']['mass_g'])
except FileNotFoundError:
    pass
R['root_fitting'] = fit
# pushrod / eye bearing at cruise (pivot moment / 16 mm arm)
R['pushrod_N'] = {op: [v / 0.016 for v in L[op]['mPivot_Nm']] for op in ('cruise', 'climb', 'old')}

# ---------------------------------------------------------------- 2. doubler-end bond (X 310) -- shear lag
def doubler_tau(sig310, E=100e3, Ga=1000.0, ta=0.05):
    # inner 4/2.5 alone at X>310 carries sig310 (extreme fibre); inboard the 6/4 + 4/2.5 share by EI
    Iin, Iout = (4 ** 4 - 2.5 ** 4), (6 ** 4 - 4 ** 4)
    share_out = Iout / (Iin + Iout)
    rm_in = (2.0 + 1.25) / 2; t1, t2 = 0.75, 1.0
    dsig = sig310 * share_out * rm_in / 2.0          # drop of the inner tube's mean-radius axial stress at the extreme meridian
    dN = dsig * t1                                    # N/mm of circumference transferred into the doubler
    beta = math.sqrt(Ga / ta * (1 / (E * t1) + 1 / (E * t2)))
    return dict(dN=dN, beta=beta, tau_peak=beta * dN)
dbl = {}
for op in ('cruise', 'climb', 'old'):
    s = L[op]['spar310_MPa']
    cases = {k: [doubler_tau(v, **kw)['tau_peak'] for v in s] for k, kw in
             (('nominal', {}), ('soft_thick', dict(E=70e3, Ga=700, ta=0.15)), ('stiff_thin', dict(E=120e3, Ga=1200, ta=0.03)))}
    dbl[op] = dict(sig310=s, tau=cases)
# bonded-joint S-N (Tavakoli et al. 2001: 10^7-cycle lap-shear fatigue strength = 41-51 % of static at RT):
# tau/tau_s = 1 - (1 - f7) * log10(N) / 7 ; compare the ELASTIC peak with the elastic peak of a 12.5 mm
# single-lap coupon at its static failure (~2.5 x its 15-20 MPa average) -> equivalent ratio = tau_pk / (2.5 * tau_s)
def N_bond(tau_range_peak, tau_s=17.0, f7=0.45, kpk=2.5):
    r = tau_range_peak / (kpk * tau_s)
    if r >= 1: return 1.0
    return 10 ** (7 * (1 - r) / (1 - f7))
for op in ('cruise', 'climb'):
    dbl[op]['N'] = {k: N_bond(max(abs(v[0]), abs(v[1]))) for k, v in dbl[op]['tau'].items()}
dbl['flights_mix'] = {k: life_mix({o: dbl[o]['N'][k] for o in MIX}) for k in ('nominal', 'soft_thick', 'stiff_thin')}
# tweak: scarf the doubler end over Ls (outer tube ground to a 0.2 mm feather edge): transfer spread over Ls,
# peak ~ dN/Ls x 1.3 (residual end peak) -- nominal case
for Ls in (10.0, 15.0):
    tk = {}
    for op in MIX:
        dN = doubler_tau(max(L[op]['spar310_MPa'], key=abs))['dN']
        tk[op] = 1.3 * dN / Ls
    dbl[f'scarf{Ls:.0f}'] = dict(tau=tk, flights_mix=life_mix({o: N_bond(tk[o]) for o in MIX}))
R['doubler_end'] = dbl

# ---------------------------------------------------------------- 3. carbon vein rods
# normalized S-N for UD carbon/epoxy in reversed bending: S/Su = 1 - b log10 N (b 0.07..0.10 compression-limited)
def N_cf(smax, Su, b): r = smax / Su; return 10 ** ((1 - r) / b) if r < 1 else 1
rods = {}
for op in ('cruise', 'climb', 'old'):
    st = [r for r in L[op]['rod'] if not r['finger']]
    w = max(st, key=lambda r: max(abs(r['smin']), r['smax']))
    smax = max(abs(w['smin']), w['smax'])
    rods[op] = dict(x=w['x'], smin=w['smin'], smax=w['smax'],
                    N={f'Su{Su}_b{b}': N_cf(smax, Su, b) for Su in (1000, 1500) for b in (0.07, 0.10)})
rods['flights_mix'] = {k: life_mix({o: rods[o]['N'][k] for o in MIX}) for k in rods['cruise']['N']}
# inboard rods on the doubler panels (P1/P2, X<310): the worst one
for op in ('cruise', 'climb'):
    st = [r for r in L[op]['rod'] if r['x'] < 310]
    w = max(st, key=lambda r: max(abs(r['smin']), r['smax'])); rods[op]['inboard'] = dict(x=w['x'], smin=w['smin'], smax=w['smax'])
R['rods'] = rods

# ---------------------------------------------------------------- 4. TPU at the vein root (boss / vein junction)
E_TPU = (9.2, 26.0, 60.0); E_ROD = 120e3; c_tpu = 1.0   # vein box centroid at Z 1.0, top 2.0 / base 0.0
T0 = 50.0   # J/m^2 elastomer fatigue threshold (Lake & Lindley); TPU likely higher -> conservative
def tpu_root(smin, smax, Kt, a_flaw=0.2):
    k = np.array([smin, smax]) / (E_ROD * 0.5)         # rod curvature 1/mm (the vein follows the rod)
    eps = k * c_tpu * Kt
    out = {}
    for E in E_TPU:
        Wmax = 0.5 * E * 1e6 * max(abs(eps)) ** 2         # J/m^3 at the peak
        Tmax = 2 * math.pi * Wmax * a_flaw * 1e-3          # J/m^2, edge crack (k ~ pi)
        out[E] = Tmax
    return dict(eps_min=float(eps[0]), eps_max=float(eps[1]), eps_amp=float((eps[1] - eps[0]) / 2), T_by_E=out)
tpu = {}
for op in ('cruise', 'climb', 'old'):
    w = R['rods'][op]
    tpu[op] = {f'Kt{Kt}': tpu_root(w['smin'], w['smax'], Kt) for Kt in (1.0, 1.4, 2.5)}
R['tpu_root'] = tpu

# ---------------------------------------------------------------- 5. rod root in the boss mouth (beam on elastic foundation)
EI = E_ROD * math.pi * 1.0 ** 4 / 64
def bef(Mmin, Mmax, k):
    lam = (k / (4 * EI)) ** 0.25
    q = [2 * M * lam ** 2 for M in (Mmin, Mmax)]      # N/mm line load at the mouth
    th = [4 * M * lam ** 3 / k for M in (Mmin, Mmax)] # rad
    y = [2 * M * lam ** 2 / k for M in (Mmin, Mmax)]  # mm
    return dict(lam_inv=1 / lam, q=q, p_MPa=[abs(v) / 0.6 for v in q], theta=th, y=y)
mouth = {}
for op in ('cruise', 'climb'):
    w = R['rods'][op]
    Mmin, Mmax = [s * math.pi * 1.0 ** 3 / 32 for s in (w['smin'], w['smax'])]
    mouth[op] = {f'k{k}': bef(Mmin, Mmax, k) for k in (15.0, 65.0)}
    # cyclic shear strain in the 0.4-0.45 roof/wall at the mouth (stick, no slip): gamma = (d/2) dtheta / t
    for k in (15.0, 65.0):
        b = mouth[op][f'k{k}']; dth = abs(b['theta'][1] - b['theta'][0]) + 0.2 / 7.0   # + rattle through the 0.2 clearance
        g = 0.5 * dth / 0.45
        b['dtheta'] = dth; b['gamma_range'] = g
        b['T_J_m2'] = {E: 2 * math.pi * 0.5 * (E / 3) * 1e6 * (g / 2) ** 2 * 0.4e-3 for E in E_TPU}   # amplitude, flaw 0.4 (pause-2 weld line)
        b['slip_mm_per_cycle'] = 0.5 * dth * 2
        # Archard depth after 100 flights if the contact slips (k_w 1e-5..1e-4 mm^3/Nm)
        p = max(b['p_MPa']); s_m = b['slip_mm_per_cycle'] * 1e-3 * CYC_FLIGHT * 100
        b['wear_100fl_mm'] = [kw * p * s_m for kw in (1e-5, 1e-4)]
R['boss_mouth'] = mouth

# ---------------------------------------------------------------- 6. membrane tension -> fabric/TPU bond and LE wrap
XS = np.linspace(60, 580, 27)
def tension(op, Et=20000.0):
    out = []
    for j, x in enumerate(XS):
        p = L[op]['pPeak_Pa'][j]
        Lm = (22 if x < 250 else 44 if x >= 400 else 33) * math.cos(math.radians(14)) * 1e-3
        dl = (3 * p * Lm / (64 * Et)) ** (1 / 3)
        out.append(p * Lm / (8 * dl))       # N/m
    return out
tens = {op: max(tension(op)) for op in ('cruise', 'climb', 'old')}
R['membrane_T_N_per_m'] = tens
R['rim_bond_tau_MPa'] = {op: T * 1e-3 / 0.9 for op, T in tens.items()}           # 0.9 mm rim land
R['wrap_land_tau_MPa'] = {op: T * 1e-3 / 6.0 * 3 for op, T in tens.items()}      # 6 mm land, x3 shear-lag peak

# ---------------------------------------------------------------- 7. collars (sustained clamp strain from the 0.075 radial interference)
col = {}
for name, od in (('collar1_6mm', 6.0), ('collar2_3_4mm', 4.0)):
    ri = od / 2 - 0.075; rm0 = ri + 0.6; rm1 = od / 2 + 0.6
    eps = 0.6 * (1 / rm0 - 1 / rm1)
    col[name] = dict(eps_sustained=eps, sigma_MPa=3500 * eps)
    for cl in (0.03,):
        ri2 = od / 2 - cl; e2 = 0.6 * (1 / (ri2 + 0.6) - 1 / rm1); col[name][f'clamp{cl}'] = dict(eps=e2, sigma=3500 * e2)
R['collars'] = col

json.dump(R, open(f'{HERE}/fatigue_results.json', 'w'), indent=1, default=float)
def p(*a): print(*a)
p('PETG fit: logN = %.2f + %.2f log(sar)' % (a_, m_))
for op in ('cruise', 'climb', 'old'): p('root fitting', op, {k: round(v, 1) if v < 1e4 else '%.2e' % v for k, v in fit[op].items()})
p('root fitting flights (mix): PETG %.0f, PETG-CF knock 0.8: %.0f; cruise-only knock %.0f' % (fit['flights_mix_petg'], fit['flights_mix_knock'], fit['flights_cruise_only_knock']))
for k in [k for k in fit if k.startswith('socket')]: p(k, fit[k])
p('pushrod N', R['pushrod_N'])
for op in ('cruise', 'climb', 'old'): p('doubler', op, dbl[op]['sig310'], {k: [round(t, 1) for t in v] for k, v in dbl[op]['tau'].items()}, dbl[op].get('N'))
p('doubler flights mix', dbl['flights_mix'], 'scarf', dbl['scarf10'], dbl['scarf15'])
for op in ('cruise', 'climb', 'old'): p('rods', op, rods[op])
p('rod flights mix', rods['flights_mix'])
for op in ('cruise', 'climb'): p('tpu', op, json.dumps(tpu[op]))
for op in ('cruise', 'climb'): p('mouth', op, json.dumps(mouth[op]))
p('membrane T', tens, 'rim tau', R['rim_bond_tau_MPa'], 'wrap tau', R['wrap_land_tau_MPa'])
p('collars', col)
