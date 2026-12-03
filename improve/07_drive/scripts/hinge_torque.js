// Per-wing hinge-moment time histories at the three operating points, from the validated sim/model.js
// (same setup as sim/sweep.js). Writes ../hinge_torque.json. Read-only use of shared files.
const fs = require('fs'), path = require('path');
const SIM = '/home/rscl/sopdu-wing/sim';
const M = require(path.join(SIM, 'model.js'));
const D = JSON.parse(fs.readFileSync(path.join(SIM, 'build_data.json'), 'utf8'));
const GM = M.makeGeom(D.geo), n = M.XS.length;
const L = M.layout(D.roots, D.dOfRoot, D.tipModel, D.tipD);
const si = M.stationInputs({ d: L.d, pitch: L.pitch, gap: L.gap, finger: L.finger, cov: new Array(n).fill(1), Etpu: 26,
  fingers: D.fingers, fingerFrac: D.fingerFrac, clear: D.channelClear, wall: D.channelWall, fingerD: D.tipD });
const mA = (D.tpu_g + GM.m_fab + D.rod_g) * 1e-3 / (GM.A_mem * 1e-6);
const lm = M.lineMass(GM, mA, { sleeveLM: D.geo.sleeveLM, doublerX1: D.geo.doublerX1 });
const W = 0.350 * 9.81, dx = (M.XS[1] - M.XS[0]) * 1e-3;
const PTS = {
  cruise:  { V: 12, amp: 20, f: 3.5, alpha: 6 },
  feather: { V: 11, amp: 35, f: 4.0, alpha: 6, fa: 20, fp: 60 },
  old:     { V: 6,  amp: 30, f: 4.5, alpha: 14 } };
const out = { mA, Iflap: null, XS: M.XS, points: {} };
for (const [k, p] of Object.entries(PTS)) {
  const nt = 360;
  const R = M.run(GM, { f: p.f, V: p.V, alpha0: p.alpha * Math.PI / 180, phiAmp: p.amp * Math.PI / 180, weight: W, mA, si, lineMass: lm,
    featherAmp: (p.fa || 0) * Math.PI / 180, featherPhase: (p.fp || 0) * Math.PI / 180, nt });
  const om = 2 * Math.PI * p.f, A = p.amp * Math.PI / 180;
  const t = Array.from(R.t), phi = [], phid = [], phidd = [], Maero = [], Minert = [], Pa = Array.from(R.Pa);
  for (let i = 0; i < nt; i++) {
    const tt = t[i];
    phi.push(A * Math.cos(om * tt)); phid.push(-A * om * Math.sin(om * tt)); phidd.push(-A * om * om * Math.cos(om * tt));
    // drive torque (N m, positive = wing-up direction) that balances the aero normal force:
    // vertical component Nn cos(pitch) at radius r ; P = M * phid reproduces model Pa exactly
    let m = 0; for (let j = 0; j < n; j++) m += R.NN[i][j] * Math.cos(R.A0[i] - R.TH[i][j]) * (M.XS[j] * 1e-3) * dx;
    Maero.push(-m); Minert.push(R.Iflap * phidd[i]);
  }
  out.Iflap = R.Iflap;
  out.points[k] = { ...p, t, phi, phid, phidd, Maero, Minert, Pa_model: Pa, LW: R.LW, Paero2: R.Paero, Pin2_norecov: R.PinNoRecovery };
}
fs.writeFileSync(path.join(__dirname, '..', 'hinge_torque.json'), JSON.stringify(out));
for (const [k, o] of Object.entries(out.points)) console.log(k, 'L/W', o.LW.toFixed(3), 'Paero(2 wings)', o.Paero2.toFixed(2), 'Pin+ (2)', o.Pin2_norecov.toFixed(2));
console.log('Iflap per wing kg m2', out.Iflap);
