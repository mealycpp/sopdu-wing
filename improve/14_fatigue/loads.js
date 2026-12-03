// Load histories for fatigue: runs the validated sim model (read-only import) at given operating points
// and extracts per-cycle min/max of: root moment about X40 and about the pivot (aero+inertia),
// rod root moment / stress per station, spar stress X40 / X310, peak membrane pressure.
const path = require('path'), fs = require('fs');
const SIM = '/home/rscl/sopdu-wing/sim';
const { setup } = require(path.join(SIM, 'sweep.js'));
const { M, GM, D, si, mA, lm } = setup();
const MASS = 0.350, NB = 60;
function ops(V, amp, f, alpha) {
  const R = M.run(GM, { f, V, alpha0: alpha * Math.PI / 180, phiAmp: amp * Math.PI / 180, weight: MASS * 9.81, mA, si, lineMass: lm, nt: 144 });
  const XS = M.XS, n = XS.length, dx = (XS[1] - XS[0]) * 1e-3, om = 2 * Math.PI * f;
  // unit beams as in model.run
  const unit = [];
  for (let j = 0; j < n; j++) {
    const x = XS[j], c = GM.chord(x), L = (c - GM.geo.membraneY0) / GM.cs, b = si.pitch[j] * GM.cs;
    const wa = new Float64Array(NB), wi = new Float64Array(NB);
    for (let k = 0; k < NB; k++) { wa[k] = GM.shape[k] * 1e-6 * b; wi[k] = 1e-6 * b; }
    unit.push({ c, L, Ma: M.beam(si.EIa[j], L, wa).M0, Mi: M.beam(si.EIa[j], L, wi).M0 });
  }
  const nt = R.t.length, m40 = [], mPiv = [], shear = [], sp40 = [], sp310 = [], rodM = [];
  for (let i = 0; i < nt; i++) {
    const tt = R.t[i], phidd = -amp * Math.PI / 180 * om * om * Math.cos(om * tt);
    let a = 0, b = 0, s = 0, d = 0; const rm = new Float64Array(n);
    for (let j = 0; j < n; j++) {
      const r = XS[j] * 1e-3, aDown = -r * phidd, ql = R.NN[i][j] + lm[j] * aDown;   // N/m (up +)
      a += ql * (r - 0.040) * dx; b += ql * r * dx; s += ql * dx; if (r > 0.310) d += ql * (r - 0.310) * dx;
      const qcn = R.NN[i][j] / (unit[j].c * 1e-3), dp = mA * aDown;
      rm[j] = unit[j].Ma * qcn + unit[j].Mi * dp;   // N mm (rod root)
    }
    m40.push(a); mPiv.push(b); shear.push(s); sp310.push(d); rodM.push(rm);
  }
  const mm = arr => [Math.min(...arr), Math.max(...arr)];
  const Zsec = (od, id) => Math.PI * (od ** 4 - id ** 4) / (32 * od);
  const rod = Array.from(XS).map((x, j) => { const v = rodM.map(r => r[j]); const s = v.map(m => m / M.rodEI(si.d[j]) * 120e3 * si.d[j] / 2); return { x, finger: !!si.finger[j], pitch: si.pitch[j], Mmin: Math.min(...v), Mmax: Math.max(...v), smin: Math.min(...s), smax: Math.max(...s) }; });
  return { op: { V, amp, f, alpha }, LW: R.LW, Lmean: R.Lmean,
    m40_Nm: mm(m40), mPivot_Nm: mm(mPiv), shear_N: mm(shear), spar40_MPa: mm(m40).map(v => v * 1e3 / Zsec(6, 2.5)), spar310_MPa: mm(sp310).map(v => v * 1e3 / Zsec(4, 2.5)),
    rodMaxModel: R.rodMax, rodMaxX: R.rodMaxX, rod,
    pPeak_Pa: Array.from(XS).map((x, j) => R.qcnPk[j] + R.dpPk[j]), Iflap: R.Iflap, mA };
}
const pts = { cruise: [12, 20, 3.5, 6], climb: [12, 32.5, 3.5, 6], old: [6, 30, 4.5, 14], old5Hz: [6, 30, 5, 14] };
const out = {}; for (const [k, p] of Object.entries(pts)) out[k] = ops(...p);
fs.writeFileSync(path.join(__dirname, 'loads.json'), JSON.stringify(out, null, 1));
for (const [k, o] of Object.entries(out)) {
  const rr = o.rod.filter(r => !r.finger).sort((a, b) => Math.max(Math.abs(b.smin), b.smax) - Math.max(Math.abs(a.smin), a.smax))[0];
  console.log(k, JSON.stringify(o.op), 'L/W', o.LW.toFixed(3), 'M40', o.m40_Nm.map(v => v.toFixed(3)), 'Mpiv', o.mPivot_Nm.map(v => v.toFixed(3)), 'V', o.shear_N.map(v => v.toFixed(2)),
    'sp40', o.spar40_MPa.map(v => v.toFixed(0)), 'sp310', o.spar310_MPa.map(v => v.toFixed(0)), 'rod', o.rodMaxModel.toFixed(0), '@', o.rodMaxX, 'worst rod', rr.x, rr.smin.toFixed(0), rr.smax.toFixed(0), 'pPk', Math.max(...o.pPeak_Pa).toFixed(0));
}
