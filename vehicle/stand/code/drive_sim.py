"""Crank speed ripple with the bench drive: goBILDA 5203 19.2:1 (12 V: 312 rpm, 24.3 kg-cm stall, 9.2 A stall),
24 V supply, MD10C, 1 kHz PI speed loop on the encoder, 10 A software current limit.
Load = model crank torque vs crank angle (predictions.json, aero + wing inertia, both wings).
J_eff = reflected rotor+gear inertia (estimate 1e-3 kg m^2, uncertain x2) + optional flywheel."""
import json, sys, numpy as np, os
H = os.path.dirname(os.path.abspath(__file__))
d = {p['id']: p for p in json.load(open(os.path.join(H, '..', 'predictions.json')))['points']}
V0, w0, Ts, Is = 12.0, 312 / 60 * 2 * np.pi, 24.3 * 0.0980665, 9.2
R, Ke, Kt = V0 / Is, V0 / w0, Ts / Is
def run(pid, J, Vs=24.0, Ilim=10.0, bw=25.0, cpr=537.7):
    """phase-locked loop: PID on crank-angle error vs theta_ref = 2 pi f t, encoder-quantised angle, 1 kHz"""
    p = d[pid]; T = np.array(p['phase']['crank_torque_Nm']); f = p['f_hz']; n = len(T)
    wref = 2 * np.pi * f; th_g = np.linspace(0, 2 * np.pi, n, endpoint=False)
    wb = 2 * np.pi * bw; Kd = 2 * wb * J * R / Kt; Kp = wb ** 2 * J * R / Kt; Ki = Kp * wb / 10   # V per rad, V per rad/s
    dt = 1e-3; sub = 10; w = wref; th = 0.0; integ = 0.0; ws = []; Is_ = []; Vs_ = []; q = 2 * np.pi / cpr; thq_prev = 0.0; wf = wref
    for k in range(int(4.0 / dt)):
        t = k * dt; thq = np.floor(th / q) * q
        wf += ((thq - thq_prev) / dt - wf) * 0.3; thq_prev = thq          # filtered speed from counts
        e = wref * t - thq; integ += e * dt
        V = Ke * wref + Kp * e + Ki * integ + Kd * (wref - wf)
        V = max(-Vs, min(Vs, V))
        for _ in range(sub):
            i = (V - Ke * w) / R
            if abs(i) > Ilim: i = np.sign(i) * Ilim
            Tl = np.interp(th % (2 * np.pi), th_g, T, period=2 * np.pi)
            w += (Kt * i - Tl) / J * dt / sub; th += w * dt / sub
        if t > 2.0: ws.append(w); Is_.append(i); Vs_.append(V)
    ws = np.array(ws); Is_ = np.array(Is_); Vs_ = np.array(Vs_)
    return dict(ripple_pct=round(100 * (ws.max() - ws.min()) / 2 / ws.mean(), 1), I_peak=round(np.abs(Is_).max(), 1),
                I_mean=round(Is_.mean(), 2), V_peak=round(Vs_.max(), 1), P_el_mean=round((Vs_ * Is_).mean(), 1))
out = {}
for J, bw in ((5e-4, 15), (1e-3, 15), (2e-3, 15), (1e-3, 25)):
    for pid in ('B3', 'C5', 'F3', 'F4', 'A2'):
        out[f'J{J:g}_bw{bw}_{pid}'] = r = run(pid, J, bw=bw); print(J, bw, pid, r)
json.dump(dict(motor='goBILDA 5203-2402-0019 19.2:1 @24 V, MD10C, 1 kHz phase-locked PID (bw 15 or 25 Hz) on encoder angle, 10 A limit', results=out), open(os.path.join(H, '..', 'drive_sim.json'), 'w'), indent=1)
