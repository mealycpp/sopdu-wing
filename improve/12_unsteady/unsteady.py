#!/usr/bin/env python3
"""Strip-wise unsteady (Theodorsen / Garrick) correction to the SOPDU quasi-steady flapping model.

Reads qs_dump.json (written by dump_qs.js from sim/model.js + sim/sweep.js setup(), i.e. the same
rev C.2 geometry, layout, areal mass and unit beam deflections the sweep uses), re-implements the
model.js run() loop in Python (validated against model.js to ~1e-9), then adds, per strip:

  * pitch-rate (3/4-chord) term     alpha_Q = alpha_e + b(1/2 - a) alpha_p' / V,   a = -1 (pivot = LE spar)
  * Theodorsen lift deficiency       circulatory angle alpha_C = sum_n C(n k) * alpha_Q,n e^{i n w t}
                                     (Theodorsen 1935, NACA TR 496), k = pi f c / V per strip,
                                     or the finite-AR Jones/DeLaurier fit C'(k) (DeLaurier 1993)
  * added (apparent) mass            N_am = rho pi b^2 (h'' cos alpha_p + V alpha_p' - b a alpha_p'')
  * leading-edge suction, Garrick    S ~ (C(k) Q - b alpha_p'/2)^2 (Garrick 1936, NACA TR 567),
                                     used where model.js uses its quasi-steady LE-suction estimate
  * passive twist re-solved with the unsteady loads (fixed point over the whole cycle).

Nonlinear parts of model.js are kept: q = 1/2 rho (V^2 + w^2), CN = CLa sin a cos^2 a + 2 sin a |sin a|,
the circulatory part is evaluated at alpha_C, the cross-flow part at the quasi-steady alpha_e.
Run:  python3 unsteady.py      (outputs: results.json, table.md, fig_*.png in this folder)
"""
import json, os, sys
import numpy as np
from scipy.optimize import brentq, root
from scipy.special import hankel2
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(HERE, "qs_dump.json")))
RHO, AR = 1.225, 6.7
CLA = D["CLA"]; mA = D["mA"]; Iflap = D["Iflap"]
U = D["unit"]; XS = np.array([u["x"] for u in U]); NS = len(XS)
C_MM = np.array([u["c"] for u in U]); DA = np.array([u["da"] for u in U]); DI = np.array([u["di"] for u in U])
DX = (XS[1] - XS[0]) * 1e-3
NT = 72
DEG = np.pi / 180


def theodorsen(k):
    k = np.asarray(k, float)
    out = np.ones_like(k, dtype=complex)
    m = k > 1e-9
    H1, H0 = hankel2(1, k[m]), hankel2(0, k[m])
    out[m] = H1 / (H1 + 1j * H0)
    return out


def jones_delaurier(k, ar=AR):
    """Finite-aspect-ratio modified Theodorsen function as used by DeLaurier (1993):
    F' = 1 - C1 k^2/(k^2 + C2^2),  G' = -C1 C2 k/(k^2 + C2^2),  C1 = 0.5 AR/(2.32 + AR), C2 = 0.181 + 0.772/AR.
    (Constants quoted from DeLaurier's paper as recalled; not re-verified against the original here.)"""
    k = np.asarray(k, float)
    C1, C2 = 0.5 * ar / (2.32 + ar), 0.181 + 0.772 / ar
    return (1 - C1 * k**2 / (k**2 + C2**2)) + 1j * (-C1 * C2 * k / (k**2 + C2**2))


def CN_circ(a):  return CLA * np.sin(a) * np.cos(a) ** 2
def CN_cross(a): return 2.0 * np.sin(a) * np.abs(np.sin(a))


def spec_deriv(y, om):
    Y = np.fft.rfft(y); n = np.arange(len(Y))
    return np.fft.irfft(1j * n * om * Y, len(y)), np.fft.irfft(-(n * om) ** 2 * Y, len(y))


def ck_filter(y, kfun, k1):
    """Apply C(n k1) to harmonic n of the periodic signal y (mean: C(0) = 1)."""
    Y = np.fft.rfft(y); n = np.arange(len(Y))
    return np.fft.irfft(Y * kfun(n * k1), len(y))


def run(op, prate=False, am=False, ck=None, couple=True, mtw=False, garrick_suction=None, return_hist=False):
    """ck: None | 'theo' | 'jones'. garrick_suction defaults to (ck or prate)."""
    V, f = op["V"], op["f"]; a0 = op["alpha"] * DEG; A = op["amp"] * DEG
    om = 2 * np.pi * f
    t = np.arange(NT) / NT / f
    phi = A * np.cos(om * t); phid = -A * om * np.sin(om * t); phidd = -A * om**2 * np.cos(om * t)
    if "TH" not in op and (prate or am or ck or mtw):                             # new point: start the coupled solve from the QS twist
        op = dict(op, TH=run(op, return_hist=True)["_hist"]["th"].tolist())
    TH_qs = np.array(op["TH"]) if "TH" in op else np.zeros((NT, NS))   # (NT, NS) model.js twist
    kfun = {None: None, "theo": theodorsen, "jones": jones_delaurier}[ck]
    gs = (ck is not None or prate) if garrick_suction is None else garrick_suction
    Lz = np.zeros(NT); Fx = np.zeros(NT); Fs = np.zeros(NT); Pa = np.zeros(NT)
    hist = dict(ae=np.zeros((NT, NS)), ac=np.zeros((NT, NS)), th=np.zeros((NT, NS)),
                Ncirc=np.zeros((NT, NS)), Nam=np.zeros((NT, NS)), N=np.zeros((NT, NS)), k=np.zeros(NS))
    for j in range(NS):
        r = XS[j] * 1e-3; c = C_MM[j]; cm = c * 1e-3; b = cm / 2
        k1 = om * b / V; hist["k"][j] = k1
        w = -r * phid; hdd = -r * phidd                       # downward velocity / acceleration of the strip
        q = 0.5 * RHO * (V * V + w * w); ag = a0 + np.arctan2(w, V); dpIn = mA * hdd
        th = TH_qs[:, j].copy()

        def loads(th):
            ap = a0 - th
            apd, apdd = spec_deriv(ap, om)
            corr_pr = (0.75 * cm * apd / V) if prate else 0.0      # b(1/2-a) alpha' / V with a = -1
            aQ = ag - th + corr_pr
            aC = ck_filter(aQ, kfun, k1) if kfun else aQ
            Nam = (RHO * np.pi * b * b * (hdd * np.cos(ap) + V * apd + b * apdd)) if am else np.zeros(NT)
            ptw = mA * b * apdd if mtw else 0.0                    # membrane's own twist inertia (optional)
            return ap, apd, aC, Nam, ptw

        def resid(th):
            ap, apd, aC, Nam, ptw = loads(th)
            return th - np.arctan2(DA[j] * q * (CN_circ(aC) + CN_cross(ag - th)) + DI[j] * (Nam / cm + dpIn + ptw), c)

        if not (prate or am or ck or mtw):
            # pure QS: re-solve exactly as model.js (validation of the port)
            th = np.array([brentq(lambda x: x - np.arctan2(DA[j] * q[i] * (CN_circ(ag[i] - x) + CN_cross(ag[i] - x))
                                                           + DI[j] * dpIn[i], c), -np.pi / 2 + 1e-3, np.pi / 2 - 1e-3,
                                  xtol=2e-12) for i in range(NT)])
        elif couple:
            sol = root(resid, th, method="hybr", tol=1e-12)
            if not sol.success or np.max(np.abs(resid(sol.x))) > 1e-8:
                sol = root(resid, th, method="lm", tol=1e-12)
            assert np.max(np.abs(resid(sol.x))) < 1e-7, (j, np.max(np.abs(resid(sol.x))))
            th = sol.x
        ap, apd, aC, Nam, _ = loads(th)
        ae = ag - th
        Ncirc = q * cm * (CN_circ(aC) + CN_cross(ae))
        N = Ncirc + Nam
        aS = aC - (0.25 * cm * apd / V if (gs and prate) else 0.0)   # Garrick: C(k)Q - b alpha'/2
        att = np.abs(ae) <= 18 * DEG
        S = np.where(att, q * cm * CLA * np.sin(aS) ** 2 * np.cos(aS), 0.0)
        pit = ap
        Lz += N * np.cos(pit) * np.cos(phi) * DX
        Fx += -N * np.sin(pit) * DX
        Fs += S * np.cos(pit) * DX
        Pa += N * np.cos(pit) * w * DX
        hist["ae"][:, j] = ae; hist["ac"][:, j] = aC; hist["th"][:, j] = th
        hist["Ncirc"][:, j] = Ncirc; hist["Nam"][:, j] = Nam; hist["N"][:, j] = N
    Pi = Iflap * phidd * phid
    W = 0.35 * 9.81
    outer = XS >= 400
    amax = np.max(np.abs(hist["ae"][:, outer]), axis=1) / DEG
    acmax = np.max(np.abs(hist["ac"][:, outer]), axis=1) / DEG
    res = dict(L=2 * Lz.mean(), LW=2 * Lz.mean() / W, T=2 * Fx.mean(), S=2 * Fs.mean(), Tles=2 * (Fx.mean() + Fs.mean()),
               Paero=2 * Pa.mean(), P=2 * Pa.mean() + 2 * np.maximum(Pi, 0).mean(),
               Lpk=2 * Lz.max(), Lmin=2 * Lz.min(),
               stall=float(np.mean(amax > 18)), amax=float(amax.max()), acmax=float(acmax.max()),
               tw_mid=[float(hist["th"][NT // 4, jj] / DEG) for jj in (0, 13, 26)])
    if return_hist:
        res["_hist"] = hist; res["_Lz"] = 2 * Lz; res["_Fx"] = 2 * (Fx + Fs); res["_t"] = t
    return res


def garrick_check():
    """Rigid 2D strip, pure small plunge, linear CN: thrust/power ratio vs. Garrick (1936)
    closed form  T = pi rho b w^2 h0^2 (F^2+G^2),  P = pi rho b V w^2 h0^2 F."""
    V, c, h0 = 10.0, 0.2, 0.002; b = c / 2; rows = []
    for k in (0.05, 0.1, 0.2, 0.4, 0.8):
        om = 2 * k * V / c; t = np.arange(256) / 256 * 2 * np.pi / om
        hd = -h0 * om * np.sin(om * t)                          # h = h0 cos, downward
        aQ = hd / V
        aC = ck_filter(aQ, theodorsen, k)
        L = 0.5 * RHO * V**2 * c * 2 * np.pi * aC              # 2D, linear
        S = 0.5 * RHO * V**2 * c * 2 * np.pi * aC**2
        Cc = theodorsen(np.array([k]))[0]
        lag = np.angle(np.fft.rfft(L)[1] / np.fft.rfft(hd)[1])     # phase of lift vs plunge velocity
        assert abs(lag - np.angle(Cc)) < 1e-9, (lag, np.angle(Cc))   # lift lags by arg C(k) < 0
        rows.append(dict(k=k, phase_num_deg=lag / DEG, T_num=S.mean(), T_garrick=np.pi * RHO * b * om**2 * h0**2 * abs(Cc) ** 2,
                         P_num=(L * hd).mean(), P_garrick=np.pi * RHO * b * V * om**2 * h0**2 * Cc.real,
                         F=Cc.real, G=Cc.imag))
    return rows


def main():
    ops = D["ops"]
    out = {"garrick_check": garrick_check(), "ops": {}}
    for g in out["garrick_check"]:
        assert abs(g["T_num"] / g["T_garrick"] - 1) < 1e-6 and abs(g["P_num"] / g["P_garrick"] - 1) < 1e-6, g
    VAR = [("QS (model.js port)", {}),
           ("+ pitch-rate (3/4 c)", dict(prate=True)),
           ("+ added mass", dict(prate=True, am=True)),
           ("+ Theodorsen C(k), 2D  [full]", dict(prate=True, am=True, ck="theo")),
           ("+ Jones/DeLaurier C'(k), AR 6.7", dict(prate=True, am=True, ck="jones")),
           ("full 2D, twist frozen at QS", dict(prate=True, am=True, ck="theo", couple=False)),
           ("C(k) only (no added mass, no pitch rate)", dict(ck="theo")),
           ("full 2D + membrane twist inertia (structural)", dict(prate=True, am=True, ck="theo", mtw=True))]
    hists = {}
    for name, op in ops.items():
        rows = []
        for vname, kw in VAR:
            r = run(op, return_hist=(vname.startswith("+ Theodorsen") or vname.startswith("QS")), **kw)
            if "_hist" in r:
                hists[(name, vname[:2])] = r
            rows.append((vname, {k: v for k, v in r.items() if not k.startswith("_")}))
        qs = rows[0][1]
        # validation of the Python port against model.js
        sw = op["sweep"]
        val = dict(LW=(qs["LW"], sw["LW"]), T=(qs["T"], sw["T"]), Tles=(qs["Tles"], sw["Tles"]), P=(qs["P"], sw["P"]))
        out["ops"][name] = dict(op={k: op[k] for k in ("V", "amp", "f", "alpha")}, validation=val, variants=rows)
        print(name, "port check (py, model.js):", {k: (round(a, 6), round(b, 6)) for k, (a, b) in val.items()})
    # per-strip reduced frequency
    for name, op in ops.items():
        k = np.pi * op["f"] * C_MM * 1e-3 / op["V"]
        Cc = theodorsen(k)
        out["ops"][name]["k_span"] = dict(x=XS.tolist(), c=C_MM.tolist(), k=k.tolist(), absC=np.abs(Cc).tolist(),
                                          phase_deg=(np.angle(Cc) / DEG).tolist())
        # peak added-mass / peak circulatory normal force per strip (full 2D variant)
        h = hists[(name, "+ ")]["_hist"]
        out["ops"][name]["am_ratio_span"] = (np.max(np.abs(h["Nam"]), 0) / np.max(np.abs(h["Ncirc"]), 0)).tolist()
    json.dump(out, open(os.path.join(HERE, "results.json"), "w"), indent=1)

    # ---------- table ----------
    L = ["| point | variant | L/W | T normal N | T +suction N | P aero W | P total W | peak L N | stall % | max α_e outer ° | max α_C outer ° | twist X60/320/580 mid-down ° |",
         "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for name, o in out["ops"].items():
        q0 = o["variants"][0][1]
        for vname, r in o["variants"]:
            d = lambda key: "" if vname.startswith("QS") else f" ({(r[key] / q0[key] - 1) * 100:+.0f}%)"
            L.append(f"| {name} | {vname} | {r['LW']:.3f}{d('LW')} | {r['T']:.3f} | {r['Tles']:.3f}{d('Tles')} | {r['Paero']:.1f}{d('Paero')} | "
                     f"{r['P']:.1f} | {r['Lpk']:.1f} | {r['stall'] * 100:.0f} | {r['amax']:.1f} | {r['acmax']:.1f} | "
                     + "/".join(f"{v:.1f}" for v in r["tw_mid"]) + " |")
    L += ["", "| point | X mm | chord mm | k = πfc/V | abs C(k) | phase C(k) ° | peak N_am / peak N_circ |", "|---|---|---|---|---|---|---|"]
    for name, o in out["ops"].items():
        ks = o["k_span"]
        for jj in (0, 6, 13, 20, 26):
            L.append(f"| {name} | {ks['x'][jj]:.0f} | {ks['c'][jj]:.0f} | {ks['k'][jj]:.3f} | {ks['absC'][jj]:.3f} | {ks['phase_deg'][jj]:.1f} | {o['am_ratio_span'][jj]:.2f} |")
    L += ["", "Garrick (1936) pure-plunge check, rigid 2D strip (numeric / closed form):", "",
          "| k | F | G | T num/Garrick | P num/Garrick |", "|---|---|---|---|---|"]
    for g in out["garrick_check"]:
        L.append(f"| {g['k']} | {g['F']:.4f} | {g['G']:.4f} | {g['T_num'] / g['T_garrick']:.6f} | {g['P_num'] / g['P_garrick']:.6f} |")
    open(os.path.join(HERE, "table.md"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))

    # ---------- plots ----------
    fig, ax = plt.subplots(1, 3, figsize=(14, 4))
    for name, col in (("cruise12", "C0"), ("old6", "C3")):
        ks = out["ops"][name]["k_span"]; lab = {"cruise12": "12 m/s ±20° 3.5 Hz", "old6": "6 m/s ±30° 4.5 Hz"}[name]
        ax[0].plot(ks["x"], ks["k"], col, label=lab)
        ax[1].plot(ks["x"], ks["absC"], col, label=lab + "  |C|")
        ax[1].plot(ks["x"], np.abs(jones_delaurier(np.array(ks["k"]))), col + "--", label=lab + "  |C'| Jones AR 6.7")
        ax[2].plot(ks["x"], out["ops"][name]["am_ratio_span"], col, label=lab)
    ax[0].set_ylabel("k = π f c / V"); ax[1].set_ylabel("lift-deficiency magnitude"); ax[2].set_ylabel("peak N_am / peak N_circ")
    for a in ax: a.set_xlabel("span station X (mm)"); a.grid(alpha=.3); a.legend(fontsize=7)
    ax[0].axhline(0.1, color="k", lw=.6, ls=":"); ax[0].text(70, 0.105, "k = 0.1", fontsize=7)
    fig.suptitle("Reduced frequency, Theodorsen deficiency and added-mass share along the span")
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig_k_span.png"), dpi=130)

    fig, ax = plt.subplots(2, 2, figsize=(12, 7), sharex="col")
    for col, name in enumerate(("cruise12", "old6")):
        a, b = hists[(name, "QS")], hists[(name, "+ ")]
        ph = a["_t"] * ops[name]["f"]
        ax[0, col].plot(ph, a["_Lz"], "k", label="quasi-steady (model.js)")
        ax[0, col].plot(ph, b["_Lz"], "C1", label="Theodorsen + added mass + pitch rate")
        ax[0, col].axhline(0.35 * 9.81, color="g", ls=":", label="weight")
        ax[1, col].plot(ph, a["_Fx"], "k", label="QS, normal + LE suction")
        ax[1, col].plot(ph, b["_Fx"], "C1", label="unsteady, normal + Garrick suction")
        ax[0, col].set_title({"cruise12": "12 m/s, ±20°, 3.5 Hz, 6°", "old6": "6 m/s, ±30°, 4.5 Hz, 14° (QS stalled 83 %)"}[name])
        ax[0, col].set_ylabel("lift, both wings (N)"); ax[1, col].set_ylabel("thrust, both wings (N)")
        ax[1, col].set_xlabel("phase (cycles, 0 = top of stroke)")
        for r in (0, 1): ax[r, col].grid(alpha=.3); ax[r, col].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig_time.png"), dpi=130)

    fig, ax = plt.subplots(1, 2, figsize=(12, 4))
    for col, name in enumerate(("cruise12", "old6")):
        a, b = hists[(name, "QS")]["_hist"], hists[(name, "+ ")]["_hist"]
        ph = np.arange(NT) / NT
        for jj, ls in ((13, "--"), (26, "-")):
            ax[col].plot(ph, a["ae"][:, jj] / DEG, "k" + ls, label=f"QS α_e X{XS[jj]:.0f}")
            ax[col].plot(ph, b["ac"][:, jj] / DEG, "C1" + ls, label=f"unsteady α_C X{XS[jj]:.0f}")
        ax[col].axhspan(-18, 18, color="g", alpha=.06); ax[col].set_xlabel("phase (cycles)"); ax[col].set_ylabel("angle (°)")
        ax[col].set_title(name); ax[col].grid(alpha=.3); ax[col].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig_alpha.png"), dpi=130)


def kmap():
    """Unsteady/QS ratios over V x f at the cruise stroke and incidence (±20°, 6°)."""
    Vs, fs = [8, 9, 10, 11, 12], [3.0, 3.5, 4.0, 4.5, 5.0]
    rows = []
    for V in Vs:
        for f in fs:
            op = dict(V=V, f=f, amp=20, alpha=6)
            qs = run(op, return_hist=True); th = qs.pop("_hist")["th"]
            for k_ in ("_Lz", "_Fx", "_t"): qs.pop(k_)
            op["TH"] = th.tolist()
            u2 = run(op, prate=True, am=True, ck="theo")
            u3 = run(op, prate=True, am=True, ck="jones")
            rows.append(dict(V=V, f=f, k_root=np.pi * f * 0.21 / V, stall_qs=qs["stall"], LW_qs=qs["LW"],
                             Tles_qs=qs["Tles"], P_qs=qs["Paero"],
                             LW_2d=u2["LW"], Tles_2d=u2["Tles"], P_2d=u2["Paero"], stall_2d=u2["stall"],
                             LW_j=u3["LW"], Tles_j=u3["Tles"], P_j=u3["Paero"]))
            print(rows[-1])
    json.dump(rows, open(os.path.join(HERE, "kmap.json"), "w"), indent=1)
    L = ["| V | f | k root | stall % QS | L/W QS | L/W 2D | L/W Jones | T+suct QS N | T+suct 2D | T+suct Jones | drag N | P aero QS W | P 2D | P Jones |",
         "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        dr = 0.5 * RHO * r["V"] ** 2 * 0.00882
        L.append(f"| {r['V']} | {r['f']} | {r['k_root']:.3f} | {r['stall_qs'] * 100:.0f} | {r['LW_qs']:.3f} | {r['LW_2d']:.3f} | {r['LW_j']:.3f} | "
                 f"{r['Tles_qs']:.3f} | {r['Tles_2d']:.3f} | {r['Tles_j']:.3f} | {dr:.3f} | {r['P_qs']:.1f} | {r['P_2d']:.1f} | {r['P_j']:.1f} |")
    open(os.path.join(HERE, "kmap.md"), "w").write("\n".join(L) + "\n")
    att = [r for r in rows if r["stall_qs"] == 0]
    fig, ax = plt.subplots(1, 3, figsize=(14, 4))
    for key, a, lab in (("LW", ax[0], "L/W"), ("Tles", ax[1], "thrust incl. LE suction"), ("P", ax[2], "aero power")):
        for suf, mk, nm in (("2d", "o", "Theodorsen 2D"), ("j", "s", "Jones/DeLaurier AR 6.7")):
            k_ = [r["k_root"] for r in rows]; y = [r[f"{key}_{suf}"] / r[f"{key}_qs"] for r in rows]
            col = ["C2" if r["stall_qs"] == 0 else "C3" for r in rows]
            a.scatter(k_, y, c=col, marker=mk, s=22, label=nm + " (green: QS stall-free, red: stalled)")
        a.axhline(1, color="k", lw=.6); a.set_xlabel("root reduced frequency k = π f c_root / V"); a.set_ylabel(lab + "  unsteady / QS")
        a.grid(alpha=.3)
    ax[1].legend(fontsize=7)
    fig.suptitle("±20°, 6° incidence: V 8-12 m/s x f 3-5 Hz")
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig_kmap.png"), dpi=130)


if __name__ == "__main__":
    main()
    if "--nomap" not in sys.argv:
        kmap()
