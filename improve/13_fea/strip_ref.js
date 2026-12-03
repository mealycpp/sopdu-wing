// Strip-model reference (sim/model.js, rev C.3 build_data) at mid-downstroke for the two operating points.
const path = require('path'), fs = require('fs');
const SIM = '/home/rscl/sopdu-wing/sim';
const { setup } = require(path.join(SIM, 'sweep.js'));
const { M, GM, D, si, mA, lm } = setup();
const pts = { cruise: [12, 20, 3.5, 6], old: [6, 30, 4.5, 14] };
const out = { mA, fingerRatio: si.fingerRatio, points: {} };
for (const [k, [V, amp, f, a]] of Object.entries(pts)) {
  const R = M.run(GM, { f, V, alpha0: a * Math.PI / 180, phiAmp: amp * Math.PI / 180, weight: 0.35 * 9.81, mA, si, lineMass: lm });
  const i = R.TH.length / 4;
  const st = [];
  for (let j = 0; j < M.XS.length; j++) {
    const x = M.XS[j], c = GM.chord(x), th = R.TH[i][j];
    st.push({ x, c, L: (c - GM.geo.membraneY0) / GM.cs, pitch: si.pitch[j], EI: si.EIa[j], finger: si.finger[j],
      theta_deg: th * 180 / Math.PI, d_te: c * Math.tan(th), qcn: R.NN[i][j] / (c * 1e-3), ae_deg: R.AE[i][j] * 180 / Math.PI,
      phidd: 0 });
  }
  out.points[k] = { V, amp, f, alpha: a, LW: R.LW, phase_index: i, nt: R.TH.length, PHI: R.PHI[i], stations: st };
  console.log(k, 'L/W', R.LW.toFixed(3), 'theta 60/320/580', [0, 13, 26].map(j => st[j].theta_deg.toFixed(2)).join('/'));
}
// unit check: beam() tip deflection for one station reproduces d_te
fs.writeFileSync(path.join(__dirname, 'strip_ref.json'), JSON.stringify(out, null, 1));
