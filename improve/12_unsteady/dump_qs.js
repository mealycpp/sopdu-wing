// Dump per-station structural unit deflections + model.js quasi-steady outputs for the
// operating points of interest, using sim/sweep.js setup() (same layout/mA/lineMass as SWEEP.md).
// node improve/12_unsteady/dump_qs.js > improve/12_unsteady/qs_dump.json
const path = require('path');
const SIM = path.join(__dirname, '..', '..', 'sim');
const { evalPoint, setup } = require(path.join(SIM, 'sweep.js'));
const { M, GM, D, si, mA, lm } = setup();
const NB = 60, XS = M.XS, cs = GM.cs, Y0 = GM.geo.membraneY0;
// unit tip deflections exactly as in model.js run()
const unit = [];
for (let j = 0; j < XS.length; j++) {
  const c = GM.chord(XS[j]), L = (c - Y0) / cs, b = si.pitch[j] * cs;
  let EI = si.EIa[j];
  if (si.cov[j] < 0.999999) { EI = new Float64Array(NB); for (let k = 0; k < NB; k++) EI[k] = (k / (NB - 1)) <= si.cov[j] + 1e-12 ? si.EIa[j] : si.EIb[j]; }
  const wa = new Float64Array(NB), wi = new Float64Array(NB);
  for (let k = 0; k < NB; k++) { wa[k] = GM.shape[k] * 1e-6 * b; wi[k] = 1e-6 * b; }
  unit.push({ x: XS[j], c, da: M.beam(EI, L, wa).tip, di: M.beam(EI, L, wi).tip });
}
const OPS = { cruise12: [12, 20, 3.5, 6], old6: [6, 30, 4.5, 14] };
const out = { CLA: GM.CLA, mA, Iflap: null, unit, ops: {} };
for (const [k, op] of Object.entries(OPS)) {
  const [V, amp, f, alpha] = op;
  const R = M.run(GM, { f, V, alpha0: alpha * Math.PI / 180, phiAmp: amp * Math.PI / 180, weight: 0.35 * 9.81, mA, si, lineMass: lm });
  const P = evalPoint(M, GM, D, si, mA, lm, V, amp, f, alpha);
  out.Iflap = R.Iflap;
  out.ops[k] = { V, amp, f, alpha, sweep: P, Lmean: R.Lmean, thrust: R.thrust, suction: R.suction, Paero: R.Paero, Pin: R.PinNoRecovery,
    TH: R.TH.map(a => Array.from(a)), AE: R.AE.map(a => Array.from(a)), Lz: Array.from(R.Lz) };
}
console.log(JSON.stringify(out));
