// node feather_refine.js -> feather_refine.json : v2 local search for a stall-free feathered point (rev C.2 as built)
const C = require('./common.js'), fs = require('fs'), E = C.setup(C.M2), out = [];
for (const V of [11, 12, 13]) for (const amp of [25, 27.5, 30, 32.5, 35]) for (const f of [4, 4.5, 5, 5.5]) for (const alpha of [5, 6, 7])
  for (const fa of [15, 20, 25, 30, 35]) for (const fp of [40, 50, 60, 70, 80]) out.push(C.evalPoint(E, V, amp, f, alpha, fa, fp, { model: 'v2' }));
const ok = p => p.stall === 0 && p.sep === 0 && p.LW >= 1.05 && p.rod <= 700 && p.sRoot <= 300 && p.sD <= 300;
const a = out.filter(p => ok(p) && p.T >= p.drag).sort((x, y) => x.P - y.P);
const b = out.filter(p => ok(p) && p.LW >= 1.10 && p.Tles >= 1.2 * p.drag).sort((x, y) => x.P - y.P);
const c = out.filter(ok).sort((x, y) => (y.T - y.drag) - (x.T - x.drag));
const pick = p => p && Object.fromEntries(Object.entries(p).filter(([k]) => k !== 'tw').map(([k, v]) => [k, typeof v === 'number' ? +v.toFixed(3) : v]));
const res = { n: out.length, stallfree_Tnormal: a.length, best_Tnormal: pick(a[0]), rule_count: b.length, best_rule: pick(b[0]), best_TminusD_stallfree: pick(c[0]) };
if (b[0]) { const p = b[0]; res.best_rule_dyn = pick(C.evalPoint(E, p.V, p.amp, p.f, p.alpha, p.fa, p.fp, { model: 'v2', dyn: true })); res.best_rule_v1 = pick(C.evalPoint(C.setup(C.M1), p.V, p.amp, p.f, p.alpha, p.fa, p.fp)); }
fs.writeFileSync(__dirname + '/feather_refine.json', JSON.stringify(res, null, 1)); console.log(JSON.stringify(res, null, 1));
