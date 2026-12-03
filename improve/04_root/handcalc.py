"""Hand checks around the FE: pin / eye bearing, knuckle torque bearing, pin bending, pushrod
geometry, for drive arm 16 vs 22 mm and knuckle length 10 vs 14 mm. -> handcalc.json"""
import json, math
L = json.load(open('/home/rscl/sopdu-wing/improve/04_root/loads.json'))['res']
C = {'cruise': L['cruise 12/±20/3.5/6']['at_max'], 'gust+3': L['cruise + gust +3 m/s']['at_max'],
     'old 3.1 N m design': dict(Mh=3340.0, V=10.0, Tq=0.0)}
PIN_D, EYE_D = 3.2, 2.0
out = {}
for arm in (16.0, 22.0):
    for kl in (10.0, 14.0):
        for name, c in C.items():
            Fe = abs(c['Mh']) / arm                      # pushrod / eye reaction
            Fp = abs(c['V']) + Fe                        # pin reaction (same sign in the down/upstroke peaks)
            Tq = abs(c.get('Tq', 0.0))
            p_pin = Fp / (PIN_D * kl) + 6 * Tq / (PIN_D * kl ** 2)      # direct + linear (torque) bearing
            p_eye = Fe / (EYE_D * 10.0)
            span = kl + 4.0                               # clevis cheek centres (2 x 2 mm cheeks/shims)
            Mpin = Fp * span / 8 + Tq / 2
            s_pin = 32 * Mpin / (math.pi * 3.0 ** 3)
            out[f"arm{arm:.0f}_knuckle{kl:.0f}_{name}"] = dict(pushrod_N=round(Fe, 1), pin_N=round(Fp, 1), Tq_Nmm=round(Tq),
                pin_bearing_MPa=round(p_pin, 1), eye_bearing_MPa=round(p_eye, 1), pin_bending_MPa_3mm_steel=round(s_pin))
for arm in (16.0, 22.0, 23.4):
    out[f"stroke_arm{arm}"] = dict(pushrod_travel_pm20_mm=round(2 * arm * math.sin(math.radians(20)), 2),
                                    crank_radius_mm=round(arm * math.sin(math.radians(20)), 2))
out["crank_for_old_pm30_at_16"] = dict(travel=round(2 * 16 * math.sin(math.radians(30)), 2),
                                       arm_for_pm20_with_that_crank=round(16 * math.sin(math.radians(30)) / math.sin(math.radians(20)), 1))
# gust alleviation factor (Pratt): mu = 2 (W/S) / (rho c a g), Kg = 0.88 mu / (5.3 + mu)
WS = 0.35 * 9.81 / 0.214; c = 0.214 / 2 / 0.59; a = 2 * math.pi * 6.7 / 8.7
mu = 2 * WS / (1.225 * c * a * 9.81)
out["gust_alleviation"] = dict(W_S_Npm2=round(WS, 1), cbar_m=round(c, 3), CLa=round(a, 2), mu=round(mu, 2),
                               Kg=round(0.88 * mu / (5.3 + mu), 3), Ude_mps=10.0, Ug_effective_mps=3.0)
json.dump(out, open('/home/rscl/sopdu-wing/improve/04_root/handcalc.json', 'w'), indent=1)
for k, v in out.items():
    print(k, v)
