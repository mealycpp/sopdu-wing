// Rev D vehicle operating-point sweep (model v2 + washout): node vsweep.js -> vsweep_raw.json
const { Worker, isMainThread, parentPort, workerData } = require('worker_threads');
const fs = require('fs'), path = require('path'), os = require('os');
const range = (a, b, s) => { const o = []; for (let v = a; v <= b + 1e-9; v += s) o.push(+v.toFixed(4)); return o; };
const G = { V: range(6, 14, 1), amp: [20, 25, 30], f: range(3, 5, 0.5), alpha: range(0, 16, 1), wo: [0, 10],
  feather: [[0, 90], ...[15, 20, 25].flatMap(a => [30, 60, 90].map(p => [a, p]))] };
if (isMainThread) {
  const pts = [];
  for (const V of G.V) for (const amp of G.amp) for (const f of G.f) for (const alpha of G.alpha) for (const wo of G.wo) for (const [fa, fp] of G.feather) pts.push([V, amp, f, alpha, wo, fa, fp]);
  const nw = Math.max(1, os.cpus().length), chunk = Math.ceil(pts.length / nw), res = []; let done = 0; const t0 = Date.now();
  for (let w = 0; w < nw; w++) {
    const wk = new Worker(__filename, { workerData: pts.slice(w * chunk, (w + 1) * chunk) });
    wk.on('message', r => { res.push(...r); if (++done === nw) {
      fs.writeFileSync(path.join(__dirname, process.env.VOUT || 'vsweep_raw.json'), JSON.stringify({ grid: G, model: 'sim/model.js rev D (v2 static + washout linear X177.5->590 + rod-root spring window), sim/build_data.json ' + JSON.parse(fs.readFileSync(path.join(__dirname, '..', '..', 'sim', 'build_data.json'))).built, n: res.length, points: res }));
      console.log(`${res.length} evaluations, ${((Date.now() - t0) / 1000).toFixed(1)} s`); } });
  }
} else {
  const C = require('./vcommon.js'), E = C.setup();
  parentPort.postMessage(workerData.map(p => C.evalPoint(E, ...p)));
}
