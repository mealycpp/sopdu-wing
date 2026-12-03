// Candidate point check: outer washout, robustness to build error, and alpha_eff traces for the plot.
const { setup, evalPoint } = require('./sweep_wo.js'), fs = require('fs');
const S = setup(__dirname + '/model.js'), out = { cand: [], robust: [], trace: {}, wo0_retrim: [], cruise12: [] };
const pick = r => Object.fromEntries(['V','amp','f','alpha','wo','LW','T','Tles','drag','P','stall','aMax','aIn','aPos','aNeg','rod','sD'].map(k => [k, +(+r[k]).toFixed(3)]));
const C = [8.5, 12.5, 3.5, 12.5], SH = 'hand', X0 = 177.5, W = 10;   // recommended: ramp collar 1 -> base-vein boss, flat over the hand
for (const [wo, sh] of [[W, SH], [0, 'linear']]) {
  const r = evalPoint(S, ...C, wo, sh, X0, 0, 90, true);
  out.cand.push(pick(r));
  // alpha_eff over the cycle at X 580 (j 26) and X 460 (j 21), twist at j 26
  out.trace[wo ? 'wo10' : 'wo0'] = { t: Array.from(r.R.t).map(v => v * C[2]), a580: r.R.AE.map(a => a[26] * 180 / Math.PI), a460: r.R.AE.map(a => a[21] * 180 / Math.PI),
    span_wo: r.R.xs ? Array.from(r.R.xs) : null };
}
for (const dwo of [-2, -1, 0, 1, 2]) for (const da of [-0.5, 0, 0.5]) out.robust.push(pick(evalPoint(S, C[0], C[1], C[2], C[3] + da, W + dwo, SH, X0)));
for (let a = 4; a <= 14; a += 0.5) out.wo0_retrim.push(pick(evalPoint(S, C[0], C[1], C[2], a, 0)));
// effect on the current recommended 12 m/s cruise (12, 20, 3.5): best incidence with/without outer 10
for (const wo of [0, W]) for (let a = 4; a <= 16; a += 0.5) { const r = pick(evalPoint(S, 12, 20, 3.5, a, wo, SH, X0)); if (r.stall === 0 && r.LW >= 1.10) out.cruise12.push(r); }
fs.writeFileSync(__dirname + '/candidate.json', JSON.stringify(out, null, 0));
console.log(JSON.stringify(out.cand)); console.table(out.robust);
console.table(out.wo0_retrim.filter(r => r.LW >= 1.0));
console.table(out.cruise12);
