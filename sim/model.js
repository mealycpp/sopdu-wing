/* REV D model (sim/model.js): rev C.3 model + OPTIONAL extensions, each OFF by default so that the v1 path is
 * bit-identical to the validated port (sim/validate.py):
 *   p.aero = {model: 'v2', ...}  -- upgraded section aerodynamics (improve/11_aero_model, below)
 *   p.washout / washoutShape / washoutX0 / washoutX1 / washoutArr -- built-in rigid washout (improve/05_washout)
 *   p.kRoot (N mm/rad, number or function of x) -- rod-root rotational spring (improve/20_redteam, D2)
 *   lineMass opt.coreX0 / opt.sparX1 -- telescoped spar (03 T1) and the shortened gull-tip spar (D3)
 * model_v2 header: OPTIONAL
 * upgraded section aerodynamics, selected by p.aero = {model: 'v2', ...} in run(). Without p.aero
 * (or with p.aero.model !== 'v2') every line executed is the original sim/model.js code path, so
 * results are bit-identical to sim/model.js (checked in validate_v2.js, tolerance 1e-12).
 * v2 section model (per strip, alpha = alpha_eff = geometric + plunge - passive twist):
 *  (1) static separation point f(alpha), Leishman-Beddoes exponential fit
 *        f = 1 - 0.3 exp((|a| - a1)/S1)        |a| <= a1
 *        f = 0.04 + 0.66 exp((a1 - |a|)/S2)    |a| >  a1
 *      [Leishman & Beddoes, J. AHS 34(3):3-17, 1989; as Eq. 1.33 in Damiani & Hayman,
 *       NREL/TP-5000-66347, 2019 (OpenFAST UnsteadyAero theory manual)]
 *  (2) normal force, attached/separated blend (Oye; Hansen, Gaunaa & Madsen, Riso-R-1354(EN), 2004):
 *        CN = f * CN_att(a) + (1 - f) * CN_fs(a)
 *        CN_att = CLa sin a cos^2 a           (v1 attached term; v1 cross-flow term optional)
 *        CN_fs  = CD90 sin a                  (flat plate, fully separated; CD90 = 1.98 for 2-D,
 *                 Hoerner, Fluid-Dynamic Drag 1965; finite AR: CDmax = 1.11 + 0.018 AR, Viterna &
 *                 Janetzke NASA TM-82944 1982 -> 1.23 at AR 6.7; AR 6 plate measured 1.155,
 *                 Ortiz, Rival & Wood, Energies 8:2438, 2015). Default CD90 = 1.20.
 *  (3) leading-edge suction with efficiency collapsing past stall (LB chord force ~ eta (sqrt(f) - 0.2),
 *      the Gonzalez 2014 variant, NREL/TP-5000-66347 Eq. 1.40, normalised here to eta at f = 1):
 *        CS = eta_s max(0, (sqrt(f) - 0.2) / 0.8) CLa sin^2 a cos a
 *      i.e. the v1 Polhamus suction form x a suction efficiency that is eta_s attached and 0 once fully
 *      separated (f = 0.04), with no hard cut-off. eta_s recovery factor 0.85-0.95 (same manual). Default 0.90.
 *  (4) optional dynamic-stall delay: first-order lag of f in semichord time s = 2 U t / c,
 *        f_dyn(n) = f_st(a_n) + (f_dyn(n-1) - f_st(a_n)) exp(-ds / Tf)
 *      (Oye 1991 time lag of separation; LB 1989 boundary-layer lag Tf, 3.0 for NACA 0012), solved
 *      implicitly with the twist at each phase, marched over `cycles` periods (last one reported).
 *      The lag acts on the normal force only. Suction uses min(f_dyn, f_st): this simple model has no
 *      LB leading-edge-separation criterion (CN' > CN1), so a lagged f would keep "attached" suction
 *      alive to 40-60 deg; using the static f is the conservative choice.
 * ---------------------------------------------------------------------------------------------
 * SOPDU wing simulator -- quasi-steady flapping strip model with self-consistent passive twist.
 * Faithful port of analysis/sanity.py (CN, beam_tip_defl, twist_strip, run) and of the
 * rev C vein section in analysis/revC_twist.py (EI_C, areal mass). Same constants, same
 * discretisation (27 stations x 72 phases, 60 beam nodes), same root solver (scipy brentq,
 * xtol 2e-12, rtol 4*eps, 100 iter).
 * Extensions beyond the Python model (used only when the inputs leave the Python envelope):
 *   - per-station vein pitch (tributary load width) instead of one global pitch,
 *   - rod coverage fraction: rod EI over the inboard cov*L of each vein, TPU-only beyond,
 *   - thrust, power, rod and spar stress, membrane sag, effective AoA (post-processing only;
 *     they do not feed back into twist or lift).
 * Works in the browser (window.SOPDU) and in node (module.exports). */
(function (G) {
  'use strict';
  const RHO_AIR = 1.225, g = 9.81, RHO_CF = 1.55e-3, E_CF = 120e3, LAYER = 0.2, FABRIC_Z = 0.4;
  const NB = 60;                                   // beam nodes (sanity.py xi)
  const XS = linspace(60, 580, 27, true);          // strip stations (sanity.py run)

  function linspace(a, b, n, endpoint) {
    const o = new Float64Array(n), d = endpoint ? (b - a) / (n - 1) : (b - a) / n;
    for (let i = 0; i < n; i++) o[i] = a + i * d;
    if (endpoint && n > 1) o[n - 1] = b;
    return o;
  }
  function trapz(y, x) { let s = 0; for (let i = 0; i < y.length - 1; i++) s += (x[i + 1] - x[i]) * (y[i] + y[i + 1]) / 2; return s; }
  function interp(x, xp, fp) {
    if (x <= xp[0]) return fp[0];
    const n = xp.length; if (x >= xp[n - 1]) return fp[n - 1];
    let k = 0; while (xp[k + 1] < x) k++;
    return fp[k] + (fp[k + 1] - fp[k]) * (x - xp[k]) / (xp[k + 1] - xp[k]);
  }

  // scipy.optimize.brentq (Zeros/brentq.c), same defaults
  function brentq(f, xa, xb, xtol = 2e-12, rtol = 4 * 2.220446049250313e-16, iter = 100) {
    let xpre = xa, xcur = xb, xblk = 0, fblk = 0, spre = 0, scur = 0;
    let fpre = f(xpre), fcur = f(xcur);
    if (fpre === 0) return xpre; if (fcur === 0) return xcur;
    if (Math.sign(fpre) === Math.sign(fcur)) return Math.abs(fpre) < Math.abs(fcur) ? xpre : xcur; // no bracket: clamp
    for (let i = 0; i < iter; i++) {
      if (fpre !== 0 && fcur !== 0 && Math.sign(fpre) !== Math.sign(fcur)) { xblk = xpre; fblk = fpre; spre = scur = xcur - xpre; }
      if (Math.abs(fblk) < Math.abs(fcur)) { xpre = xcur; xcur = xblk; xblk = xpre; fpre = fcur; fcur = fblk; fblk = fpre; }
      const delta = (xtol + rtol * Math.abs(xcur)) / 2, sbis = (xblk - xcur) / 2;
      if (fcur === 0 || Math.abs(sbis) < delta) return xcur;
      if (Math.abs(spre) > delta && Math.abs(fcur) < Math.abs(fpre)) {
        let stry;
        if (xpre === xblk) stry = -fcur * (xcur - xpre) / (fcur - fpre);
        else {
          const dpre = (fpre - fcur) / (xpre - xcur), dblk = (fblk - fcur) / (xblk - xcur);
          stry = -fcur * (fblk * dblk - fpre * dpre) / (dblk * dpre * (fblk - fpre));
        }
        if (2 * Math.abs(stry) < Math.min(Math.abs(spre), 3 * Math.abs(sbis) - delta)) { spre = scur; scur = stry; }
        else { spre = sbis; scur = sbis; }
      } else { spre = sbis; scur = sbis; }
      xpre = xcur; fpre = fcur;
      if (Math.abs(scur) > delta) xcur += scur; else xcur += (sbis > 0 ? delta : -delta);
      fcur = f(xcur);
    }
    return xcur;
  }

  // sanity.py beam_tip_defl, generalised to EI per node (scalar EI gives the identical result)
  function beam(EI, L, w) {
    const n = w.length, ds = L / (n - 1), V = new Float64Array(n), M = new Float64Array(n);
    let a = 0; for (let i = n - 1; i >= 0; i--) { a += w[i]; V[i] = a * ds; }
    a = 0; for (let i = n - 1; i >= 0; i--) { a += V[i]; M[i] = a * ds; }
    let th = 0, s = 0;
    for (let i = 0; i < n; i++) { th += M[i] / (typeof EI === 'number' ? EI : EI[i]); s += th * ds; }
    return { tip: s * ds, M0: M[0] };
  }

  // beam() with the deflection at every node (gull-tip strips need it at the LE point)
  function beamDefl(EI, L, w) {
    const n = w.length, ds = L / (n - 1), V = new Float64Array(n), M = new Float64Array(n), d = new Float64Array(n);
    let a = 0; for (let i = n - 1; i >= 0; i--) { a += w[i]; V[i] = a * ds; }
    a = 0; for (let i = n - 1; i >= 0; i--) { a += V[i]; M[i] = a * ds; }
    let th = 0, s = 0;
    for (let i = 0; i < n; i++) { th += M[i] / EI; s += th * ds; d[i] = s * ds; }
    return { d, M0: M[0] };
  }

  function makeGeom(geo) {
    const X = linspace(40, 590, 111, true);
    const chord = x => interp(x, geo.planX, geo.planC);
    const C = X.map(chord), LM = C.map(c => c - geo.membraneY0);
    let A_mem = trapz(LM, X); A_mem -= 4 * 4 * 120;
    const m_fab = A_mem * 1e-6 * geo.fabricGsm;
    const S_half = trapz(C, X) * 1e-6 + 0.040 * 0.210, S = 2 * S_half;
    const cs = Math.cos(geo.sweepDeg * Math.PI / 180);
    const xi = linspace(0.005, 1, NB, true);
    const shape = xi.map(v => Math.sqrt((1 - v + 1e-3) / v));
    const nrm = trapz(shape, xi); for (let i = 0; i < NB; i++) shape[i] /= nrm;
    const AR = geo.AR || 6.7, CLA = 2 * Math.PI * AR / (AR + 2);
    const CN = a => CLA * Math.sin(a) * Math.cos(a) ** 2 + 2.0 * Math.sin(a) * Math.abs(Math.sin(a));
    // rev D gull tip: optional leading-edge table (Y of the LE behind the spar line; 0 = on the spar). A strip
    // with LE > 0 is a cantilever from the spar to the TE loaded only on its chord [LE, TE]; its twist uses the
    // relative deflection TE - LE over the chord (run()). Absent -> 0 everywhere (v1 behaviour).
    const le = geo.leX ? (x => interp(x, geo.leX, geo.leY)) : (x => 0);
    const shapeFn = v => { const q = Math.min(1, Math.max(0.005, v)); return Math.sqrt((1 - q + 1e-3) / q) / nrm; };
    return { geo, chord, le, shapeFn, A_mem, m_fab, S, cs, shape, CN, CLA };
  }

  // v2 section aerodynamics (see header). Returns null for the v1 path.
  const D2R = Math.PI / 180;
  const AERO_V2_DEFAULTS = { a1: 15, S1: 3, S2: 6, cd90: 1.20, etaS: 0.90, crossflow: false, dyn: false, Tf: 3.0, cycles: 5 };
  function aeroV2(GM, opt) {
    if (!opt || opt.model !== 'v2') return null;
    const o = Object.assign({}, AERO_V2_DEFAULTS, opt), a1 = o.a1 * D2R, S1 = o.S1 * D2R, S2 = o.S2 * D2R, CLA = GM.CLA;
    const fst = a => { const x = Math.abs(a); return x <= a1 ? 1 - 0.3 * Math.exp((x - a1) / S1) : 0.04 + 0.66 * Math.exp((a1 - x) / S2); };
    const cnAtt = o.crossflow ? GM.CN : (a => CLA * Math.sin(a) * Math.cos(a) ** 2);
    const cn = (a, f) => f * cnAtt(a) + (1 - f) * o.cd90 * Math.sin(a);
    const cs = (a, f) => o.etaS * Math.max(0, (Math.sqrt(Math.max(f, 0)) - 0.2) / 0.8) * CLA * Math.sin(a) ** 2 * Math.cos(a);
    return { o, fst, cn, cs, cnAtt };
  }

  // TPU box section about its own centroid (revC_twist.tpu_EI), E in MPa -> N mm^2
  function tpuEI(E, b_out, h_out, b_in, z0, z1) {
    const A1 = b_out * h_out, c1 = h_out / 2, A2 = b_in * (z1 - z0), c2 = 0.5 * (z0 + z1);
    const A = A1 - A2, c = (A1 * c1 - A2 * c2) / A;
    const I = b_out * h_out ** 3 / 12 + A1 * (c1 - c) ** 2 - (b_in * (z1 - z0) ** 3 / 12 + A2 * (c2 - c) ** 2);
    return E * I;
  }
  const rodEI = d => E_CF * Math.PI * d ** 4 / 64;
  const channelDepth = (d, cl = 0.10) => Math.ceil(Math.round((d + cl) / LAYER * 1e6) / 1e6) * LAYER;
  const pause2 = (dmax, cl = 0.10) => FABRIC_Z + channelDepth(dmax, cl);
  // closed-channel vein section (wingspec REV C/C.2): width d + clear + 2 wall, channel (d + clear) x (pause2 - 0.4), 2 roof layers
  function section(d, cl = 0.10, wall = 0.45) { const p2 = +pause2(d, cl).toFixed(3), top = +(p2 + 2 * LAYER).toFixed(3), b = d + cl + 2 * wall, bi = d + cl;
    return { p2, top, b, bi, Ibox: (b * top ** 3 - bi * (p2 - FABRIC_Z) ** 3) / 12, Isolid: b * top ** 3 / 12 }; }
  const panelOf = x => x < 177.5 ? 0 : x < 312.5 ? 1 : x < 447.5 ? 2 : 3;   // revC_twist.EI_C boundaries

  /* Station inputs from the UI state.
   * st: {d[27], pitch[27], cov[27], Etpu, tpuInEI (bool)}
   * returns {EIa, EIb, d, pitch, cov, p2, top} per station */
  function stationInputs(st) {
    const n = XS.length, pmax = [0, 0, 0, 0];
    for (let j = 0; j < n; j++) { const p = panelOf(XS[j]); pmax[p] = Math.max(pmax[p], st.d[j]); }
    const o = { EIa: new Float64Array(n), EIb: new Float64Array(n), p2: new Float64Array(n), top: new Float64Array(n),
      d: Float64Array.from(st.d), pitch: Float64Array.from(st.pitch), cov: Float64Array.from(st.cov),
      gap: st.gap ? Array.from(st.gap) : Array.from(st.pitch), finger: st.finger ? Array.from(st.finger) : new Array(n).fill(false) };
    for (let j = 0; j < n; j++) {
      const cl = st.clear != null ? st.clear : 0.10, wl = st.wall != null ? st.wall : 0.45;
      const d = st.d[j], dm = pmax[panelOf(XS[j])], p2 = +pause2(dm, cl).toFixed(3), top = +(p2 + 2 * LAYER).toFixed(3);
      const tE = st.tpuInEI === false ? 0 : tpuEI(st.Etpu, d + cl + 2 * wl, top, d + cl, 0.4, p2);
      o.EIa[j] = rodEI(d) + tE;
      // beyond the rod: solid TPU vein (the channel is assumed to stop with the rod)
      o.EIb[j] = st.Etpu * (d + cl + 2 * wl) * top ** 3 / 12;
      o.p2[j] = p2; o.top[j] = top;
    }
    // fingers (rev C.1): strip keeps the 1.0-rod reference EI, the finger design enters through
    // the equivalent pitch (schedule 0.7 -> 91.5 mm, 0.6 -> 169.8 mm) x the finger compliance ratio
    if (st.finger && st.fingers) {
      const cl = st.clear != null ? st.clear : 0.10, wl = st.wall != null ? st.wall : 0.45, sc = section(1.0, cl, wl);
      const fr = fingerRatio(st.fingers, st.Etpu, st.fingerFrac, st.fingerD, cl, wl);
      o.fingerRatio = fr;
      for (let j = 0; j < n; j++) if (st.finger[j]) {
        o.EIa[j] = o.EIb[j] = rodEI(1.0) + st.Etpu * sc.Ibox;
        o.pitch[j] = (XS[j] >= 540 ? 169.8 : 91.5) * fr.mean; o.cov[j] = 1; o.gap[j] = null;
      }
    }
    return o;
  }

  // rev C.1 finger check (analysis/revC_twist.py finger_ratio): tip compliance of each spanwise
  // finger (rod d over the inboard frac of the rachis + solid TPU tail) / the analysis-schedule
  // finger (0.8 / 0.7 / 0.6 rod by X, TPU box), mean over the fingers. 200 nodes, uniform load.
  // I_BOX / I_SOLID from the actual channel section of the finger rod (revC_twist.py: rev C.1 1.17 / 1.333, C.2 from CHANNEL_CLEAR)
  function deflVar(EI, L, n) {
    const ds = L / (n - 1), V = new Float64Array(n), M = new Float64Array(n);
    let a = 0; for (let i = n - 1; i >= 0; i--) { a += 1; V[i] = a * ds; }
    a = 0; for (let i = n - 1; i >= 0; i--) { a += V[i]; M[i] = a * ds; }
    let th = 0, s = 0; for (let i = 0; i < n; i++) { th += M[i] / EI[i] * ds; s += th; }
    return s * ds;
  }
  function fingerRatio(F, E, frac, d, cl = 0.10, wall = 0.45) {
    const n = 200, rs = [], sc = section(1.0, cl, wall), I_BOX = sc.Ibox, I_SOLID = sc.Isolid;
    for (let k = 0; k < F.len.length; k++) {
      const Lf = F.len[k], x0 = F.rootX[k], x1 = F.tipX[k], ref = new Float64Array(n), act = new Float64Array(n);
      for (let i = 0; i < n; i++) {
        const s = i / (n - 1), x = x0 + (x1 - x0) * s, dr = x < 480 ? 0.8 : x < 540 ? 0.7 : 0.6;
        ref[i] = rodEI(dr) + E * I_BOX;
        act[i] = s <= frac ? rodEI(d) + E * I_BOX : E * I_SOLID;
      }
      rs.push(deflVar(act, Lf, n) / deflVar(ref, Lf, n));
    }
    return { mean: rs.reduce((a, b) => a + b, 0) / rs.length, each: rs };
  }

  /* Station layout from the rodded vein roots (analysis/revC_twist.py lay_C1):
   *   pitch = mean rod spacing in a 66 mm window, d = rod of the vein rooted at or inboard of x,
   *   gap = actual membrane span between neighbouring rods (for sag).
   * tip: 'fingers' -> X >= 480 handled by fingerRatio (pitch placeholder 22, flagged);
   *      'strips'  -> X >= 450 chordwise strips at the 22 mm grid with the P4 rod (sanity.py / rev C). */
  function layout(roots, dOfRoot, tipModel, tipD) {
    const n = XS.length, d = new Array(n), pitch = new Array(n), gap = new Array(n), finger = new Array(n).fill(false);
    for (let j = 0; j < n; j++) {
      const x = XS[j];
      if (tipModel === 'fingers' && x >= 480) { d[j] = tipD; pitch[j] = 22; gap[j] = 22; finger[j] = true; continue; }
      if (tipModel === 'strips' && x >= 450) { d[j] = tipD; pitch[j] = 22; gap[j] = 22; continue; }
      // 'gull' (rev D): no special tip zone; P4 fan / lead rods are passed in roots[] as equivalent 14-deg roots
      let c = 0; for (const r of roots) if (r >= x - 33 && r < x + 33) c++;
      pitch[j] = 66 / Math.max(c, 1);
      let k = 0; for (let i = 0; i < roots.length; i++) if (roots[i] <= x) k = i;
      d[j] = dOfRoot[k];
      let i = 0; while (i < roots.length && roots[i] < x) i++;
      gap[j] = Math.max(roots[Math.min(i, roots.length - 1)] - roots[Math.max(i - 1, 0)], 22);
    }
    return { d, pitch, gap, finger };
  }

  /* p: {f, V, alpha0 (rad), phiAmp (rad), weight (N), mA (kg/m^2), si: stationInputs(), nt,
   *     lineMass (kg/m per station, optional, for spar/inertia), Et (membrane E*t, N/m)} */
  function run(GM, p) {
    const XSr = p.xs || XS, RHO = p.rho || RHO_AIR;   // p.xs / p.rho: bird model and flight dynamics (defaults = sanity.py)
    const nt = p.nt || 72, f = p.f, om = 2 * Math.PI * f, n = XSr.length, si = p.si;
    const { chord, cs, shape, CN } = GM, Y0 = GM.geo.membraneY0;
    const dx = (XSr[1] - XSr[0]) * 1e-3;
    const unit = [];
    for (let j = 0; j < n; j++) {
      const x = XSr[j], c = chord(x), L = (c - Y0) / cs, b = si.pitch[j] * cs;
      let EI = si.EIa[j];
      if (si.cov[j] < 0.999999) { EI = new Float64Array(NB); for (let k = 0; k < NB; k++) EI[k] = (k / (NB - 1)) <= si.cov[j] + 1e-12 ? si.EIa[j] : si.EIb[j]; }
      const wa = new Float64Array(NB), wi = new Float64Array(NB);
      for (let k = 0; k < NB; k++) { wa[k] = shape[k] * 1e-6 * b; wi[k] = 1e-6 * b; }
      const kr = (p.kRoot && (typeof p.kRoot === 'function' ? p.kRoot(x) : p.kRoot)) || 0;
      const le = GM.le ? GM.le(x) : 0;
      if (le > Y0) {   // gull-tip strip: cantilever spar -> TE, load on [LE, TE], twist from TE - LE
        const Lf = (c + le - Y0) / cs, sle = (le - Y0) / cs, ds = Lf / (NB - 1);
        const EIf = typeof EI === 'number' ? EI : EI[0];
        const wa2 = new Float64Array(NB), wi2 = new Float64Array(NB);
        for (let k = 0; k < NB; k++) { const sk = k * ds; if (sk >= sle) { const v = (sk - sle) / (Lf - sle); wa2[k] = GM.shapeFn(v) * 1e-6 * b; wi2[k] = 1e-6 * b; } }
        const A = beamDefl(EIf, Lf, wa2), I = beamDefl(EIf, Lf, wi2);
        const at = (D_, s_) => { const u_ = s_ / ds, k0 = Math.min(NB - 2, Math.floor(u_)); return D_[k0] + (D_[k0 + 1] - D_[k0]) * (u_ - k0); };
        const ex = kr ? (Lf - sle) / kr : 0;
        unit.push({ c, L: Lf, da: A.d[NB - 1] - at(A.d, sle) + A.M0 * ex, di: I.d[NB - 1] - at(I.d, sle) + I.M0 * ex, Ma: A.M0, Mi: I.M0 });
        continue;
      }
      const A = beam(EI, L, wa), I = beam(EI, L, wi);
      // rod-root rotational spring (D2): extra TE deflection = root moment x L / k (0 / absent = clamped)
      const extra = kr ? L / kr : 0;
      unit.push({ c, L, da: A.tip + A.M0 * extra, di: I.tip + I.M0 * extra, Ma: A.M0, Mi: I.M0 });
    }
    // built-in (rigid) washout, improve/05_washout: nose-down geometric twist wo(x), added to the incidence in
    // both the geometric angle and the force-direction pitch. p.washout = full value (rad); p.washoutShape:
    // 'linear' (0 at washoutX0 (default 177.5, collar 1) -> full at washoutX1 (default 590)), 'elliptic'
    // (1 - sqrt(1 - eta^2)), 'outer' (0 inboard of 312.5, linear to 590), 'hand' (05 rev C: 0 at 177.5 ->
    // full at the P4 first boss X 458, constant outboard). p.washoutArr overrides (rad per station).
    // washout 0 -> wo = 0 exactly (bit-identical to v1).
    const wo = new Float64Array(n);
    if (p.washoutArr) for (let j = 0; j < n; j++) wo[j] = p.washoutArr[j];
    else if (p.washout) {
      const sh = p.washoutShape || 'linear';
      const x0 = p.washoutX0 != null ? p.washoutX0 : (sh === 'outer' ? 312.5 : 177.5), x1 = p.washoutX1 != null ? p.washoutX1 : (sh === 'hand' ? 458 : 590);
      for (let j = 0; j < n; j++) {
        const eta = Math.min(1, Math.max(0, (XSr[j] - x0) / (x1 - x0)));
        wo[j] = p.washout * (sh === 'elliptic' ? 1 - Math.sqrt(1 - eta * eta) : eta);
      }
    }
    const t = linspace(0, 1 / f, nt, false);
    const TH = [], AE = [], NN = [], WP = [], A0 = [], PHI = [], Lz = new Float64Array(nt), Fx = new Float64Array(nt), Fs = new Float64Array(nt), Pa = new Float64Array(nt), Pi = new Float64Array(nt), Mroot = new Float64Array(nt);
    const lm = p.lineMass, r0 = 0.040, rD = 0.310;
    let Iflap = 0; if (lm) for (let j = 0; j < n; j++) Iflap += lm[j] * (XSr[j] * 1e-3) ** 2 * dx;
    let rodMax = 0, rodMaxX = 0, MspRoot = 0, MspD = 0, qcnPk = new Float64Array(n), dpPk = new Float64Array(n);
    const A2 = aeroV2(GM, p.aero), DYN = !!(A2 && A2.o.dyn), NCYC = DYN ? Math.max(1, A2.o.cycles | 0) : 1;
    const FD = new Float64Array(n).fill(NaN), F0 = new Float64Array(n).fill(NaN), FSEP = [], dtStep = 1 / (f * nt);
    let perErr = 0;
    for (let cyc = 0; cyc < NCYC; cyc++) {
    const LAST = cyc === NCYC - 1;
    if (DYN && LAST) { rodMax = 0; rodMaxX = 0; MspRoot = 0; MspD = 0; qcnPk.fill(0); dpPk.fill(0); }
    for (let i = 0; i < nt; i++) {
      const tt = t[i];
      const phi = p.phiAmp * Math.cos(om * tt), phid = -p.phiAmp * om * Math.sin(om * tt), phidd = -p.phiAmp * om * om * Math.cos(om * tt);
      // optional active root feathering: rigid whole-wing pitch about the spar axis added to the
      // incidence, theta_f(t) = featherAmp cos(om t + featherPhase); flap phi = A cos(om t), so
      // phase +90 deg = nose-down at mid-downstroke. Servo torque / power are not modelled.
      const a0 = p.alpha0 + (p.featherAmp ? p.featherAmp * Math.cos(om * tt + (p.featherPhase || 0)) : 0);
      const th_i = new Float64Array(n), ae_i = new Float64Array(n), nn_i = new Float64Array(n), w_i = new Float64Array(n), fs_i = A2 ? new Float64Array(n) : null;
      let lift = 0, fx = 0, fs = 0, pa = 0, mr = 0, m0 = 0, mD = 0;
      for (let j = 0; j < n; j++) {
        const r = XSr[j] * 1e-3, u = unit[j], c = u.c, a0j = a0 - wo[j];
        const w = -r * phid, q = 0.5 * RHO * (p.V * p.V + w * w), ag = a0j + Math.atan2(w, p.V);
        // bird option: upstroke wing flexion, outer span beyond upSpan x tip radius carries no load on the upstroke
        const folded = p.upSpan != null && phid > 0 && XSr[j] > p.upSpan * XSr[n - 1];
        const aDown = -r * phidd, dpIn = p.mA * aDown;
        let CNx = CN, fOf = null;
        if (A2) {
          if (DYN) {
            const Ek = Math.exp(-(2 * Math.sqrt(p.V * p.V + w * w) * dtStep / (c * 1e-3)) / A2.o.Tf), fp0 = FD[j];
            fOf = a => { const s_ = A2.fst(a); return isNaN(fp0) ? s_ : s_ + (fp0 - s_) * Ek; };
          } else fOf = A2.fst;
          CNx = a => A2.cn(a, fOf(a));
        }
        const fth = th => th - Math.atan2(u.da * q * CNx(ag - th) + u.di * dpIn, c);
        // bird option (idealisation): active twist prescribed so that alpha_eff = clamp(alpha_g, atLo, atHi)
        const th = p.activeTwist ? ag - Math.min(p.activeTwist.hi, Math.max(p.activeTwist.lo, ag))
          : brentq(fth, p.lo != null ? p.lo : -Math.PI / 2 + 1e-3, p.hi != null ? p.hi : Math.PI / 2 - 1e-3);
        const cn = folded ? 0 : CNx(ag - th);
        if (A2) { const fz = fOf(ag - th); fs_i[j] = fz; if (DYN) { if (i === 0) { if (LAST && !isNaN(F0[j])) perErr = Math.max(perErr, Math.abs(fz - F0[j])); F0[j] = fz; } FD[j] = fz; } }
        th_i[j] = th; ae_i[j] = ag - th; w_i[j] = w; nn_i[j] = q * cn * c * 1e-3;   // N per m of span
        const Nn = q * cn * c * 1e-3, pit = a0j - th;
        lift += Nn * Math.cos(pit) * Math.cos(phi) * dx;
        fx += -Nn * Math.sin(pit) * dx;
        // leading-edge suction estimate (Polhamus attached-flow suction Kp sin^2(a) cos(a), Kp = CLa),
        // along the chord towards the LE; only where |a_eff| <= suctionStall (lost once separated)
        const ae = ag - th;
        if (A2) { if (!folded) fs += q * c * 1e-3 * A2.cs(ae, DYN ? Math.min(fs_i[j], A2.fst(ae)) : fs_i[j]) * Math.cos(pit) * dx; }   // suction: no lag (see header)
        else if (!folded && Math.abs(ae) <= (p.suctionStall != null ? p.suctionStall : 18) * Math.PI / 180)
          fs += q * c * 1e-3 * GM.CLA * Math.sin(ae) ** 2 * Math.cos(ae) * Math.cos(pit) * dx;
        pa += Nn * Math.cos(pit) * w * dx;
        mr += Nn * dx * r;
        // rod root stress: root moment (N mm) / EI * E_CF * d/2
        const Mrod = u.Ma * q * cn + u.Mi * dpIn, sig = Math.abs(Mrod) / si.EIa[j] * E_CF * si.d[j] / 2;
        if (!(si.finger && si.finger[j]) && sig > rodMax) { rodMax = sig; rodMaxX = XSr[j]; }
        qcnPk[j] = Math.max(qcnPk[j], Math.abs(q * cn)); dpPk[j] = Math.max(dpPk[j], Math.abs(dpIn));
        if (lm) { const ql = Nn + lm[j] * aDown; m0 += ql * (r - r0) * dx; if (r > rD) mD += ql * (r - rD) * dx; }
      }
      if (!LAST) continue;
      TH.push(th_i); AE.push(ae_i); NN.push(nn_i); WP.push(w_i); A0.push(a0); PHI.push(phi); Lz[i] = lift; Fx[i] = fx; Fs[i] = fs; Pa[i] = pa; Mroot[i] = mr;
      if (A2) FSEP.push(fs_i);
      Pi[i] = Iflap * phidd * phid;
      MspRoot = Math.max(MspRoot, Math.abs(m0)); MspD = Math.max(MspD, Math.abs(mD));
    }
    }
    const mean = a => a.reduce((s, v) => s + v, 0) / a.length;
    const Lmean = 2 * mean(Lz);
    const res = { t, xs: XSr, TH, AE, NN, WP, A0, PHI, Lz, Fx, Pa, Pi, Mroot, Lmean, LW: p.weight ? Lmean / p.weight : NaN,
      thrust: 2 * mean(Fx), suction: 2 * mean(Fs), Fs, Paero: 2 * mean(Pa), PinNoRecovery: 2 * mean(Pi.map(v => Math.max(0, v))), Iflap,
      rodMax, rodMaxX, MspRoot, MspD, qcnPk, dpPk };
    if (A2) Object.assign(res, { aero: A2.o, FSEP, periodicErr: DYN ? perErr : 0 });
    if (p.washout || p.washoutArr) res.washout = wo;
    // membrane sag between rodded veins (revC_twist.py formula), local peak aero + peak inertia
    const Et = p.Et || 20000; let sag = 0, sagX = 0, sagSpan = 0, sagP = 0;
    for (let j = 0; j < n; j++) {
      if (si.gap && si.gap[j] == null) continue;
      const Lmm = (si.gap ? si.gap[j] : si.pitch[j]) * cs, pp = qcnPk[j] + dpPk[j];
      const dl = Math.cbrt(3 * pp * Lmm * 1e-3 / (64 * Et)), s = dl * Lmm;
      if (s > sag) { sag = s; sagX = XSr[j]; sagSpan = Lmm; sagP = pp; }
    }
    Object.assign(res, { sag, sagX, sagSpan, sagP });
    return res;
  }

  // spar + sleeve + membrane line mass per station (kg/m), as analysis/spar_env.py (+ 6/4 doubler)
  function lineMass(GM, mA, opt = {}) {
    const tube = (od, id) => RHO_CF * Math.PI / 4 * (od * od - id * id);   // g/mm == kg/m
    const sl = opt.sleeveLM != null ? opt.sleeveLM : 0;
    // rev D (03 T1): 6/4 X <= doublerX1, 4/2.5 from coreX0 (default 0 = full length, rev C) to sparX1 (default inf)
    const c0 = opt.coreX0 != null ? opt.coreX0 : 0, x1 = opt.sparX1 != null ? opt.sparX1 : Infinity;
    return XS.map(x => (x >= c0 && x <= x1 ? tube(4, 2.5) : 0) + (x <= (opt.doublerX1 || 310) ? tube(6, 4) : 0) + sl + (GM.chord(x) - GM.geo.membraneY0) * 1e-3 * mA);
  }
  const Zsec = (od, id) => Math.PI * (od ** 4 - id ** 4) / (32 * od);       // mm^3

  const api = { aeroV2, AERO_V2_DEFAULTS, XS, linspace, trapz, interp, brentq, beam, makeGeom, tpuEI, rodEI, pause2, panelOf, section, stationInputs, fingerRatio, layout, run, lineMass, Zsec,
    consts: { RHO_AIR, g, RHO_CF, E_CF } };
  if (typeof module !== 'undefined' && module.exports) module.exports = api; else G.SOPDU = api;
})(typeof window !== 'undefined' ? window : globalThis);
