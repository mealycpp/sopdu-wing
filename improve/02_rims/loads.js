// Membrane load extraction for the non-rod TPU sizing (02_rims). READ-ONLY use of sim/model.js + build_data.json.
// node loads.js -> loads.json : per station peak |q*cn| (aero, chord-mean), peak inertial dp, sign range, gap,
// at the recommended cruise (12 m/s, +-20, 3.5 Hz, 6 deg) and the old point (6 m/s, +-30, 4.5 Hz, 14 deg).
const fs = require('fs'), path = require('path');
const SIM = '/home/rscl/sopdu-wing/sim';
const M = require(path.join(SIM, 'model.js'));
const D = JSON.parse(fs.readFileSync(path.join(SIM, 'build_data.json'), 'utf8'));
if (process.env.TPU_G) D.tpu_g = +process.env.TPU_G;   // variant TPU mass (areal-mass sensitivity only)
const OUTF = process.env.TPU_G ? 'loads_tpu' + process.env.TPU_G + '.json' : 'loads.json';
const GM = M.makeGeom(D.geo), n = M.XS.length;
const L = M.layout(D.roots, D.dOfRoot, D.tipModel, D.tipD);
const si = M.stationInputs({ d: L.d, pitch: L.pitch, gap: L.gap, finger: L.finger, cov: new Array(n).fill(1), Etpu: 26,
  fingers: D.fingers, fingerFrac: D.fingerFrac, clear: D.channelClear, wall: D.channelWall, fingerD: D.tipD });
const mA = (D.tpu_g + GM.m_fab + D.rod_g) * 1e-3 / (GM.A_mem * 1e-6);
const lm = M.lineMass(GM, mA, { sleeveLM: D.geo.sleeveLM, doublerX1: D.geo.doublerX1 });
const out = { mA, Et_model: 20000, xs: Array.from(M.XS), gap: L.gap, finger: L.finger, chord: Array.from(M.XS).map(GM.chord), ops: {} };
for (const [name, V, amp, f, alpha] of [['cruise_12', 12, 20, 3.5, 6], ['old_6', 6, 30, 4.5, 14]]) {
  const R = M.run(GM, { f, V, alpha0: alpha * Math.PI / 180, phiAmp: amp * Math.PI / 180, weight: 0.35 * 9.81, mA, si, lineMass: lm });
  // signed aero pressure (chord-mean) per station over the cycle: Nn / chord  [Pa]
  const pmin = new Array(n).fill(1e9), pmax = new Array(n).fill(-1e9);
  R.NN.forEach(row => row.forEach((Nn, j) => { const p = Nn / (out.chord[j] * 1e-3); pmin[j] = Math.min(pmin[j], p); pmax[j] = Math.max(pmax[j], p); }));
  const om = 2 * Math.PI * f;
  out.ops[name] = { V, amp, f, alpha, LW: R.LW, rodMax: R.rodMax, qcnPk: Array.from(R.qcnPk), dpPk: Array.from(R.dpPk),
    p_aero_min: pmin, p_aero_max: pmax, phidd_max: amp * Math.PI / 180 * om * om, phid_max: amp * Math.PI / 180 * om,
    sag_mm: R.sag, sagX: R.sagX };
  console.log(name, 'L/W', R.LW.toFixed(3), 'peak q*cn+dp max Pa', Math.max(...R.qcnPk.map((v, j) => v + R.dpPk[j])).toFixed(0), 'sag', R.sag.toFixed(2), '@', R.sagX);
}
fs.writeFileSync(path.join(__dirname, OUTF), JSON.stringify(out, null, 1));
