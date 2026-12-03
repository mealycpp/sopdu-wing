/* SOPDU wing simulator: "Bird vs SOPDU" support. Gull morphology, Pennycuick wingbeat-frequency
 * benchmark, gull planform, ISA density, point-mass longitudinal flight dynamics.
 * Uses the same strip model (model.js run) for both vehicles. Browser: window.BIRD; node: module.exports. */
(function (G) {
  'use strict';
  // Pennycuick, Akesson & Hedenstrom 2013, J R Soc Interface 10:20130419, table 1
  // (mass kg, span m, wing area m^2 incl. the body strip, mean measured airspeed m/s reduced to sea level)
  const SPECIES = {
    bhg: { name: 'Black-headed gull', latin: 'Chroicocephalus (Larus) ridibundus', m: 0.282, b: 0.962, S: 0.0982, V: 11.4, grey: 0xb9c1ca },
    cg:  { name: 'Common gull', latin: 'Larus canus', m: 0.404, b: 1.10, S: 0.138, V: 12.9, grey: 0xa3acb6 },
    hg:  { name: 'Herring gull', latin: 'Larus argentatus', m: 0.705, b: 1.35, S: 0.200, V: 13.4, grey: 0x9aa4ae },
  };
  const g0 = 9.80665;
  // Pennycuick 2001, J Exp Biol 204:3283, reference wingbeat frequency (dimensional benchmark, no constant)
  const fRef = (m, b, S, rho, g = g0) => Math.pow(m, 3 / 8) * Math.sqrt(g) * Math.pow(b, -23 / 24) * Math.pow(S, -1 / 3) * Math.pow(rho, -3 / 8);
  // ISA troposphere density (kg/m^3) at geopotential altitude h (m)
  const isaRho = h => 1.225 * Math.pow(1 - 2.25577e-5 * h, 4.2559);

  // gull planform (assumption): body strip of half-width 0.04 b at the root chord, then
  // c(eta) = c_r (1 - eta^2.5)^0.6 over the wing (pointed, gull-like hand), scaled so the total = S
  const BODY_HALF = 0.04, SHAPE = eta => Math.pow(Math.max(0, 1 - Math.pow(eta, 2.5)), 0.6);
  function geometry(sp) {
    const bh = BODY_HALF * sp.b, Lw = sp.b / 2 - bh;
    let I = 0; const N = 400; for (let i = 0; i < N; i++) I += SHAPE((i + 0.5) / N) / N;
    const cr = sp.S / (2 * bh + 2 * Lw * I);
    const planX = [], planC = [];
    for (let i = 0; i <= 40; i++) { const e = i / 40; planX.push(e * Lw * 1e3); planC.push(Math.max(0.03 * cr, cr * SHAPE(e)) * 1e3); }
    const xs = Array.from({ length: 27 }, (_, j) => (j + 0.5) * Lw * 1e3 / 27);   // strip centres (mm from the shoulder)
    return { bh, Lw, cr, planX, planC, xs, AR: sp.b * sp.b / sp.S, shape: SHAPE };
  }
  // dummy station inputs for the strip model (active twist bypasses the vein beams)
  function dummySI(n) {
    const one = new Float64Array(n).fill(1);
    return { EIa: one, EIb: one, d: one, pitch: new Float64Array(n).fill(22), cov: one, gap: new Array(n).fill(null), finger: new Array(n).fill(false) };
  }
  // wing line mass (kg/m): both wings together = wingFrac x body mass (assumption), spread in proportion to chord
  function birdLineMass(GM, geo, m, wingFrac) {
    const c = geo.xs.map(x => GM.chord(x)), dx = (geo.xs[1] - geo.xs[0]) * 1e-3, sum = c.reduce((a, v) => a + v, 0) * dx;
    return c.map(v => (wingFrac * m / 2) * v / sum);
  }

  /* Point-mass longitudinal dynamics with cycle-averaged forces (per flap):
   *   dV/dt = (T - D - W sin g)/m,  dg/dt = (L - W cos g)/(m V),  dh/dt = V sin g,  dx/dt = V cos g - U_head
   * Horizontal gusts change the airspeed directly: dV += dU_head cos g. */
  function step(st, F, m, dt) {
    const W = m * g0;
    const dV = (F.T - F.D - W * Math.sin(st.gam)) / m, dG = (F.L - W * Math.cos(st.gam)) / (m * Math.max(st.V, 1));
    st.V = Math.max(1, st.V + dV * dt); st.gam = Math.max(-1.2, Math.min(1.2, st.gam + dG * dt));
    st.h += st.V * Math.sin(st.gam) * dt; st.x += (st.V * Math.cos(st.gam) - st.Uh) * dt;
    st.E += Math.max(0, F.P) * dt; st.t += dt;
  }
  const api = { SPECIES, fRef, isaRho, geometry, dummySI, birdLineMass, step, g0, BODY_HALF };
  if (typeof module !== 'undefined' && module.exports) module.exports = api; else G.BIRD = api;
})(typeof window !== 'undefined' ? window : globalThis);
