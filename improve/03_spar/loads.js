// Dump spar load inputs from sim/model.js (rev C.3 layout, sim/build_data.json) for the spar re-size.
// The aero solution (twist, normal force per station) does not depend on spar line mass, so one
// model run per load case gives N'(x,t) and the flap acceleration a(x,t); the spar study then
// rebuilds M(x,t) = sum_outboard (N' + m_line a)(r - r_x) dx for any tube layout.
// node loads.js -> loads.json
const path = require('path'), fs = require('fs');
const SIM = '/home/rscl/sopdu-wing/sim';
const { setup } = require(path.join(SIM, 'sweep.js'));
const { M, GM, D, si, mA, lm } = setup();
const CASES = [
  { id: 'old', label: 'OLD 6 m/s, +-30 deg, 4.5 Hz, 14 deg (stalled, reference)', V: 6, amp: 30, f: 4.5, alpha: 14 },
  { id: 'old5', label: 'OLD 6 m/s, +-30 deg, 5.0 Hz, 14 deg (reference)', V: 6, amp: 30, f: 5.0, alpha: 14 },
  { id: 'cruise', label: 'Recommended cruise 12 m/s, +-20 deg, 3.5 Hz, 6 deg', V: 12, amp: 20, f: 3.5, alpha: 6 },
  { id: 'feather', label: 'Feathering-servo cruise 11 m/s, +-35 deg, 4 Hz, 6 deg, theta0 20 deg, psi 60 deg', V: 11, amp: 35, f: 4, alpha: 6, fa: 20, fp: 60 },
];
const out = { mA, sleeveLM: D.geo.sleeveLM, XS: Array.from(M.XS), chord: Array.from(M.XS).map(GM.chord), membraneY0: D.geo.membraneY0,
  weightN: 0.350 * 9.81, cases: [] };
for (const c of CASES) {
  const nt = 72, om = 2 * Math.PI * c.f;
  const R = M.run(GM, { f: c.f, V: c.V, alpha0: c.alpha * Math.PI / 180, phiAmp: c.amp * Math.PI / 180, weight: 0.350 * 9.81, mA, si, lineMass: lm, nt,
    featherAmp: (c.fa || 0) * Math.PI / 180, featherPhase: (c.fp || 0) * Math.PI / 180 });
  const t = Array.from(R.t);
  const aDown = t.map(tt => Array.from(M.XS).map(x => -(x * 1e-3) * (-(c.amp * Math.PI / 180) * om * om * Math.cos(om * tt))));
  out.cases.push({ ...c, t, NN: R.NN.map(a => Array.from(a)), aDown, AE: R.AE.map(a => Array.from(a)),
    LW: R.LW, MspRoot_model: R.MspRoot, MspD_model: R.MspD, lm_model: Array.from(lm),
    sRoot_model: R.MspRoot * 1e3 / M.Zsec(6, 2.5), sD_model: R.MspD * 1e3 / M.Zsec(4, 2.5) });
  console.log(c.id, 'L/W', R.LW.toFixed(3), 'M40', R.MspRoot.toFixed(3), 'N m  M310', R.MspD.toFixed(3), 'sig', (R.MspRoot * 1e3 / M.Zsec(6, 2.5)).toFixed(1), (R.MspD * 1e3 / M.Zsec(4, 2.5)).toFixed(1));
}
fs.writeFileSync(path.join(__dirname, 'loads.json'), JSON.stringify(out));
