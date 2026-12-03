// node validate_v2.js -> validation_v2.json
// 1 flag off: model_v2.js == sim/model.js on every output (presets, key points, 400 random points incl. feathering)
// 2 v2 limit: a1 -> inf, cross-flow on, eta_s = 1  ==  v1 with the suction cut-off removed
// 3 dynamic lag Tf -> 0  ==  static v2 ; dynamic periodicity after the marched cycles
// 4 v1 reproduces the stored sim/sweep_raw.json points
// 5 static polars CN(a), CS(a), f(a) for v1 / v2 (+ reference anchors)
const fs = require('fs'), path = require('path');
const C = require('./common.js'), { M1, M2, D } = C;
const out = { tol: 1e-12 };

function maxDiff(a, b, keyPath = '', acc = { max: 0, where: '', n: 0 }) {
  if (typeof a === 'number' && typeof b === 'number') {
    acc.n++;
    if (Number.isNaN(a) && Number.isNaN(b)) return acc;
    const d = Math.abs(a - b); if (!(d <= acc.max)) { acc.max = d; acc.where = keyPath; } return acc;
  }
  if (a && b && typeof a === 'object') for (const k of Object.keys(a)) { if (k === 'aero' || k === 'FSEP' || k === 'periodicErr') continue; maxDiff(a[k], b[k], keyPath + '.' + k, acc); }
  return acc;
}
function runBoth(E1, E2, V, amp, f, alpha, fa, fp, extra2) {
  const mk = E => ({ f, V, alpha0: alpha * Math.PI / 180, phiAmp: amp * Math.PI / 180, weight: C.MASS * 9.81, mA: E.mA, si: E.si, lineMass: E.lm, featherAmp: fa * Math.PI / 180, featherPhase: fp * Math.PI / 180 });
  return [M1.run(E1.GM, mk(E1)), M2.run(E2.GM, Object.assign(mk(E2), extra2 || {}))];
}
// ---- 1
const cases = [];
for (const k of ['revC', 'cruise', 'cruiseF', 'all1', 'anal']) {
  const S = C.presetState(M1, k); cases.push({ preset: k, V: S.V, amp: S.amp, f: S.f, alpha: S.alpha, fa: S.fa, fp: S.fp });
}
let seed = 12345; const rnd = () => (seed = (seed * 1103515245 + 12345) % 2147483648) / 2147483648;
for (let i = 0; i < 400; i++) cases.push({ preset: i % 7 === 0 ? 'all1' : 'revC', V: 5 + 7 * rnd(), amp: 15 + 20 * rnd(), f: 3 + 3 * rnd(), alpha: 4 + 12 * rnd(), fa: i % 3 === 0 ? 40 * rnd() : 0, fp: 180 * rnd() });
let worst = { max: 0, where: '', n: 0 }, worstTag = { max: 0 };
for (const c of cases) {
  const E1 = C.presetInputs(M1, c.preset), E2 = C.presetInputs(M2, c.preset);
  for (const extra of [undefined, { aero: { model: 'v1' } }]) {
    const [r1, r2] = runBoth(E1, E2, c.V, c.amp, c.f, c.alpha, c.fa, c.fp, extra);
    const d = maxDiff(r1, r2); worst.n += d.n; if (d.max > worst.max || worst.where === '') { worst.max = d.max; worst.where = d.where; worstTag = c; }
  }
}
out.flagOff = { cases: cases.length * 2, valuesCompared: worst.n, maxAbsDiff: worst.max, where: worst.where, pass: worst.max <= 1e-12 };

// ---- 2 limit
{
  let mx = 0, n = 0;
  for (const c of cases.slice(0, 60)) {
    const E1 = C.presetInputs(M1, c.preset), E2 = C.presetInputs(M2, c.preset);
    const [r1] = runBoth(E1, E2, c.V, c.amp, c.f, c.alpha, c.fa, c.fp);
    const mk = { f: c.f, V: c.V, alpha0: c.alpha * Math.PI / 180, phiAmp: c.amp * Math.PI / 180, weight: C.MASS * 9.81, mA: E1.mA, si: E1.si, lineMass: E1.lm, featherAmp: c.fa * Math.PI / 180, featherPhase: c.fp * Math.PI / 180 };
    const a = M1.run(E1.GM, Object.assign({}, mk, { suctionStall: 1e9 }));
    const b = M2.run(E2.GM, Object.assign({}, mk, { aero: { model: 'v2', a1: 1e6, crossflow: true, etaS: 1 } }));
    for (const k of ['Lmean', 'thrust', 'suction', 'Paero', 'rodMax']) { mx = Math.max(mx, Math.abs(a[k] - b[k]) / Math.max(1e-9, Math.abs(a[k]))); n++; }
    void r1;
  }
  out.v2Limit = { cases: 60, quantities: n, maxRelDiff: mx, pass: mx <= 1e-12 };
}
// ---- 3 dynamic
{
  const E = C.setup(M2); let mx = 0, per = 0;
  for (const c of cases.slice(0, 30)) {
    const s = C.evalPoint(E, c.V, c.amp, c.f, c.alpha, c.fa, c.fp, { model: 'v2' });
    const d0 = C.evalPoint(E, c.V, c.amp, c.f, c.alpha, c.fa, c.fp, { model: 'v2', dyn: true, Tf: 1e-9 });
    for (const k of ['LW', 'T', 'Tles', 'P', 'rod', 'sep']) mx = Math.max(mx, Math.abs(s[k] - d0[k]));
    const d3 = C.evalPoint(E, c.V, c.amp, c.f, c.alpha, c.fa, c.fp, { model: 'v2', dyn: true });
    per = Math.max(per, d3.perErr);
  }
  out.dynTf0 = { cases: 30, maxAbsDiff: mx, pass: mx <= 1e-12 };
  out.dynPeriodicity = { cycles: M2.AERO_V2_DEFAULTS.cycles, maxChangeInF_lastCycle: per, pass: per < 1e-4 };
}
// ---- 4 reproduce stored sweep
{
  const raw = JSON.parse(fs.readFileSync(path.join(__dirname, '..', '..', 'sim', 'sweep_raw.json'), 'utf8')).points;
  const E = C.setup(M1); let mx = 0;
  for (let i = 0; i < raw.length; i += 1237) {
    const p = raw[i], q = C.evalPoint(E, p.V, p.amp, p.f, p.alpha);
    for (const k of ['LW', 'T', 'Tles', 'P', 'rod', 'stall', 'aMax']) mx = Math.max(mx, Math.abs(p[k] - q[k]));
  }
  out.reproduceSweepRaw = { points: Math.ceil(raw.length / 1237), maxAbsDiff: mx, pass: mx <= 1e-9 };
}
// ---- 5 polars
{
  const GM = M2.makeGeom(D.geo), rows = [];
  const variants = { v2: {}, v2_a1_12: { a1: 12 }, v2_a1_18: { a1: 18 }, v2_cd90_198: { cd90: 1.98 }, v2_S2_3: { S2: 3 } };
  for (let a = 0; a <= 90; a += 1) {
    const r = a * Math.PI / 180, row = { a, v1_CN: GM.CN(r), v1_CS: a <= 18 ? GM.CLA * Math.sin(r) ** 2 * Math.cos(r) : 0 };
    for (const [k, o] of Object.entries(variants)) { const A = M2.aeroV2(GM, Object.assign({ model: 'v2' }, o)), f = A.fst(r); row[k + '_f'] = f; row[k + '_CN'] = A.cn(r, f); row[k + '_CS'] = A.cs(r, f); }
    rows.push(row);
  }
  out.polar = { CLA: GM.CLA, AR: D.geo.AR || 6.7, defaults: M2.AERO_V2_DEFAULTS, rows,
    anchors: { 'flat plate 2-D CD90 (Hoerner 1965)': 1.98, 'Viterna & Janetzke CDmax = 1.11 + 0.018 AR at AR 6.7': 1.11 + 0.018 * 6.7, 'Ortiz, Rival & Wood 2015, AR 6 plate, normal, measured CD': 1.155 } };
  const pk = rows.reduce((m, r) => r.v2_CN > m.v2_CN ? r : m);
  out.polarSummary = { v2_CNmax: pk.v2_CN, at_deg: pk.a, v1_at: Object.fromEntries([15, 20, 30, 45, 60, 90].map(a => [a, +rows[a].v1_CN.toFixed(3)])), v2_at: Object.fromEntries([15, 20, 30, 45, 60, 90].map(a => [a, +rows[a].v2_CN.toFixed(3)])) };
}
fs.writeFileSync(path.join(__dirname, 'validation_v2.json'), JSON.stringify(out, null, 1));
const { polar, ...short } = out; console.log(JSON.stringify(short, null, 1));
