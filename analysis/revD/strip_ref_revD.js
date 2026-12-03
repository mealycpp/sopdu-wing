// Rev D strip-model reference at mid-downstroke (sim/model.js v1 + bond-window root springs, build_data rev D),
// input to the gull-tip P4 FE check (p4_fea.py). Points: cruise 12/20/3.5/6 and old 6/30/4.5/14, washout 0 and 10.
const E = require('/home/rscl/sopdu-wing/sim/revd_eval.js'), fs = require('fs');
const out = { points: {} };
for (const [k, V, amp, f, a, wo] of [['cruise', 12, 20, 3.5, 6, 0], ['old', 6, 30, 4.5, 14, 0], ['cruise_wo10', 12, 20, 3.5, 10.5, 10]]) {
  const c = E.setup({ aero: 'v1', washout: wo, washoutShape: 'linear' }), M = c.M, GM = c.GM;
  const R = M.run(GM, Object.assign({ f, V, alpha0: a * Math.PI / 180, phiAmp: amp * Math.PI / 180, weight: 0.35 * 9.81, mA: c.mA, si: c.si, lineMass: c.lm }, c.opts));
  const i = R.TH.length / 4, st = [];
  for (let j = 0; j < M.XS.length; j++) {
    const x = M.XS[j], ch = GM.chord(x);
    st.push({ x, c: ch, le: GM.le(x), pitch: c.si.pitch[j], theta_deg: R.TH[i][j] * 180 / Math.PI, qcn: R.NN[i][j] / (ch * 1e-3),
      ae_deg: R.AE[i][j] * 180 / Math.PI });
  }
  out.points[k] = { V, amp, f, alpha: a, washout: wo, LW: R.LW, stations: st };
  console.log(k, 'L/W', R.LW.toFixed(3), 'theta 460..580', st.filter(s => s.x >= 460).map(s => s.theta_deg.toFixed(1)).join(' '));
}
fs.writeFileSync('/home/rscl/sopdu-wing/analysis/revD/strip_ref_revD.json', JSON.stringify(out, null, 1));
