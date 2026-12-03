// Cycle-averaged wing lift and pitching moment about the spar line (root LE, Y=0) from the validated
// quasi-steady model (sim/model.js, rev C.3 build_data). Read-only use of the shared sim.
// Chordwise CP of each strip: Y0 + (c - Y0)/4 (centroid of the model's sqrt((1-xi)/xi) load shape),
// projected with the local pitch. Pitching moment nose-up positive, Y aft positive: M = -Fz * y.
// usage: node wing_moments.js '[[V,amp,f,alpha],...]'  -> JSON to stdout
const path = require('path');
const SIM = '/home/rscl/sopdu-wing/sim';
const { setup } = require(path.join(SIM, 'sweep.js'));
const { M, GM, si, mA, lm } = setup();
const W = 0.350 * 9.81;
function evalPt(V, amp, f, alpha) {
  const R = M.run(GM, { f, V, alpha0: alpha * Math.PI / 180, phiAmp: amp * Math.PI / 180, weight: W, mA, si, lineMass: lm });
  const nt = R.t.length, n = M.XS.length, dx = (M.XS[1] - M.XS[0]) * 1e-3, Y0 = GM.geo.membraneY0;
  const Mt = new Float64Array(nt), Lt = new Float64Array(nt);
  for (let i = 0; i < nt; i++) {
    let m = 0, l = 0; const phi = R.PHI[i], a0 = R.A0[i];
    for (let j = 0; j < n; j++) {
      const c = GM.chord(M.XS[j]), pit = a0 - R.TH[i][j];
      const ycp = (Y0 + (c - Y0) / 4) * Math.cos(pit) * 1e-3;       // m aft of spar
      const fz = R.NN[i][j] * Math.cos(pit) * Math.cos(phi) * dx;
      l += fz; m += -fz * ycp;
    }
    Lt[i] = 2 * l; Mt[i] = 2 * m;
  }
  const mean = a => a.reduce((s, v) => s + v, 0) / a.length;
  const Lm = mean(Lt), Mm = mean(Mt);
  const mx = Math.max(...Mt), mn = Math.min(...Mt);
  // first harmonic of the moment about the mean-lift CP (what the body feels at the flapping frequency)
  const om = 2 * Math.PI * f; let a1 = 0, b1 = 0;
  const ycpm = -Mm / Lm;
  for (let i = 0; i < nt; i++) { const r = Mt[i] + Lt[i] * ycpm; a1 += r * Math.cos(om * R.t[i]); b1 += r * Math.sin(om * R.t[i]); }
  const M1 = 2 * Math.hypot(a1, b1) / nt;
  let a2 = 0, b2 = 0; for (let i = 0; i < nt; i++) { const r = Mt[i] + Lt[i] * ycpm; a2 += r * Math.cos(2 * om * R.t[i]); b2 += r * Math.sin(2 * om * R.t[i]); }
  const M2 = 2 * Math.hypot(a2, b2) / nt;
  let L1a = 0, L1b = 0; for (let i = 0; i < nt; i++) { L1a += Lt[i] * Math.cos(om * R.t[i]); L1b += Lt[i] * Math.sin(om * R.t[i]); }
  return { V, amp, f, alpha, L: Lm, M: Mm, ycp: ycpm, LW: Lm / W, T: R.thrust, Tles: R.thrust + R.suction,
    Mmax: mx, Mmin: mn, M1, M2, L1: 2 * Math.hypot(L1a, L1b) / nt, Lmax: Math.max(...Lt), Lmin: Math.min(...Lt), S: GM.S };
}
const pts = JSON.parse(process.argv[2]);
console.log(JSON.stringify(pts.map(p => evalPt(...p))));
