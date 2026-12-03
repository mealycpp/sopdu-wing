// Reduced operating-point sweep with v1 / v2 / v2+dynamic-lag on the rev C.2 as-built layout.
// node sweep_v2.js          -> sweep_v2_raw.json  (main grid, three models)
// node sweep_v2.js --feather -> sweep_v2_feather_raw.json (feathering grid, v1 and v2 static)
const { Worker, isMainThread, parentPort, workerData } = require('worker_threads');
const fs = require('fs'), path = require('path'), os = require('os');
const range = (a, b, s) => { const o = []; for (let v = a; v <= b + 1e-9; v += s) o.push(+v.toFixed(4)); return o; };
const MODELS = { v1: undefined, v2: { model: 'v2' }, v2dyn: { model: 'v2', dyn: true } };
const GRID = { V: range(5, 12, 1), amp: range(15, 35, 5), f: range(3, 6, 0.5), alpha: range(2, 16, 1) };
const GRIDF = { V: range(6, 12, 2), amp: range(20, 35, 5), f: range(3, 5, 0.5), alpha: range(4, 12, 2), fa: range(5, 30, 5), fp: range(0, 150, 30) };
if (isMainThread) {
  const FE = process.argv[2] === '--feather', G = FE ? GRIDF : GRID, models = FE ? ['v1', 'v2'] : ['v1', 'v2', 'v2dyn'];
  const pts = [];
  for (const V of G.V) for (const amp of G.amp) for (const f of G.f) for (const alpha of G.alpha)
    for (const fa of (G.fa || [0])) for (const fp of (G.fp || [90])) for (const m of models) pts.push([m, V, amp, f, alpha, fa, fp]);
  const nw = Math.max(1, os.cpus().length), chunk = Math.ceil(pts.length / nw), res = []; let done = 0; const t0 = Date.now();
  for (let w = 0; w < nw; w++) {
    const wk = new Worker(__filename, { workerData: pts.slice(w * chunk, (w + 1) * chunk) });
    wk.on('message', r => { res.push(...r); if (++done === nw) {
      fs.writeFileSync(path.join(__dirname, FE ? 'sweep_v2_feather_raw.json' : 'sweep_v2_raw.json'), JSON.stringify({ grid: G, models: Object.fromEntries(models.map(m => [m, MODELS[m] || 'v1 (sim/model.js path)'])), n: res.length, points: res }));
      console.log(`${res.length} evaluations, ${nw} workers, ${((Date.now() - t0) / 1000).toFixed(1)} s`);
    } });
    wk.on('error', e => { console.error(e); process.exit(1); });
  }
} else {
  const C = require('./common.js'), E = C.setup(C.M2);
  parentPort.postMessage(workerData.map(([m, ...p]) => Object.assign({ model: m }, C.evalPoint(E, ...p, MODELS[m]))));
}
