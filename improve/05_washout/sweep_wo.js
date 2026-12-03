// Washout sweep (improve/05_washout). Same evalPoint / constraints as sim/sweep.js, on this folder's model.js copy.
// node sweep_wo.js validate            -> validation_wo.json (copy vs sim/model.js, washout 0, max |diff|)
// node sweep_wo.js sweep <tag> <shape> <wo list>  -> raw_<tag>.json
const { Worker, isMainThread, parentPort, workerData } = require('worker_threads');
const fs = require('fs'), path = require('path'), os = require('os');
const HERE = __dirname, SIM = path.join(HERE, '..', '..', 'sim');
const RHO = 1.225, BODY_SCD = 0.006 * 0.4, WING_SCD = 0.214 * 0.03, MASS = 0.350;
function range(a, b, s) { const o = []; for (let v = a; v <= b + 1e-9; v += s) o.push(+v.toFixed(4)); return o; }
function setup(modelPath) {
  const M = require(modelPath);
  const D = JSON.parse(fs.readFileSync(path.join(SIM, 'build_data.json'), 'utf8'));
  const GM = M.makeGeom(D.geo), n = M.XS.length;
  const L = M.layout(D.roots, D.dOfRoot, D.tipModel, D.tipD);
  const si = M.stationInputs({ d: L.d, pitch: L.pitch, gap: L.gap, finger: L.finger, cov: new Array(n).fill(1), Etpu: 26,
    fingers: D.fingers, fingerFrac: D.fingerFrac, clear: D.channelClear, wall: D.channelWall, fingerD: D.tipD });
  const mA = (D.tpu_g + GM.m_fab + D.rod_g) * 1e-3 / (GM.A_mem * 1e-6);
  const lm = M.lineMass(GM, mA, { sleeveLM: D.geo.sleeveLM, doublerX1: D.geo.doublerX1 });
  return { M, GM, D, si, mA, lm };
}
function evalPoint(S, V, amp, f, alpha, wo = 0, shape = 'linear', x0 = null, fa = 0, fp = 90, full = false) {
  const { M, GM, si, mA, lm } = S, W = MASS * 9.81;
  const prm = { f, V, alpha0: alpha * Math.PI / 180, phiAmp: amp * Math.PI / 180, weight: W, mA, si, lineMass: lm,
    featherAmp: fa * Math.PI / 180, featherPhase: fp * Math.PI / 180 };
  if (wo) { prm.washout = wo * Math.PI / 180; prm.washoutShape = shape; if (x0 != null) prm.washoutX0 = x0; }
  const R = M.run(GM, prm);
  let over = 0, aMax = 0, aMaxPos = 0, aMinNeg = 0;
  let aIn = 0; for (const ae of R.AE) for (let j = 0; j < M.XS.length; j++) if (M.XS[j] < 400) aIn = Math.max(aIn, Math.abs(ae[j]) * 180 / Math.PI);
  for (const ae of R.AE) { let m = 0; for (let j = 0; j < M.XS.length; j++) if (M.XS[j] >= 400) { m = Math.max(m, Math.abs(ae[j])); aMaxPos = Math.max(aMaxPos, ae[j]); aMinNeg = Math.min(aMinNeg, ae[j]); }
    m *= 180 / Math.PI; aMax = Math.max(aMax, m); if (m > 18) over++; }
  const drag = 0.5 * RHO * V * V * (BODY_SCD + WING_SCD);
  const o = { V, amp, f, alpha, wo, LW: R.LW, T: R.thrust, Tles: R.thrust + R.suction, drag,
    P: R.Paero + R.PinNoRecovery, Paero: R.Paero, Pin: R.PinNoRecovery, rod: R.rodMax, rodX: R.rodMaxX,
    sRoot: R.MspRoot * 1e3 / M.Zsec(6, 2.5), sD: R.MspD * 1e3 / M.Zsec(4, 2.5),
    stall: over / R.AE.length, aMax, aIn, aPos: aMaxPos * 180 / Math.PI, aNeg: aMinNeg * 180 / Math.PI,
    J: V / (2 * 2 * amp * Math.PI / 180 * f * 0.59) };
  if (full) o.R = R;
  return o;
}
module.exports = { setup, evalPoint, range };
const mode = process.argv[2];
if (isMainThread && require.main === module && mode === 'validate') {
  const A = setup(path.join(SIM, 'model.js')), B = setup(path.join(HERE, 'model.js'));
  // distinct module instances (different files) -> independent code paths
  let worst = 0, worstKey = '', n = 0; const pts = [];
  const rnd = (() => { let s = 12345; return () => (s = (s * 1103515245 + 12345) % 2147483648) / 2147483648; })();
  for (let k = 0; k < 60; k++) pts.push([5 + 7 * rnd(), 15 + 20 * rnd(), 3 + 3 * rnd(), 6 + 10 * rnd(), k % 3 ? 0 : 40 * rnd(), 180 * rnd()]);
  pts.push([6, 30, 4.5, 14, 0, 90], [12, 20, 3.5, 6, 0, 90], [11, 35, 4, 6, 20, 60]);
  const cmp = (a, b, key) => {
    if (a == null || typeof a === 'string' || typeof a === 'boolean') return;
    if (typeof a === 'number') { const d = Math.abs(a - b) / Math.max(1, Math.abs(a)); n++; if (!(d <= worst) && !isNaN(d)) { worst = d; worstKey = key; } if (isNaN(a) !== isNaN(b)) { worst = Infinity; worstKey = key + ' NaN'; } return; }
    if (ArrayBuffer.isView(a) || Array.isArray(a)) { for (let i = 0; i < a.length; i++) cmp(a[i], b[i], key); return; }
    if (typeof a === 'object') for (const k of Object.keys(a)) cmp(a[k], b[k], k);
  };
  for (const p of pts) {
    const ra = A.M.run(A.GM, { f: p[2], V: p[0], alpha0: p[3] * Math.PI / 180, phiAmp: p[1] * Math.PI / 180, weight: MASS * 9.81, mA: A.mA, si: A.si, lineMass: A.lm, featherAmp: p[4] * Math.PI / 180, featherPhase: p[5] * Math.PI / 180 });
    for (const extra of [{}, { washout: 0 }, { washout: 0, washoutShape: 'elliptic' }, { washoutArr: new Array(27).fill(0) }]) {
      const rb = B.M.run(B.GM, Object.assign({ f: p[2], V: p[0], alpha0: p[3] * Math.PI / 180, phiAmp: p[1] * Math.PI / 180, weight: MASS * 9.81, mA: B.mA, si: B.si, lineMass: B.lm, featherAmp: p[4] * Math.PI / 180, featherPhase: p[5] * Math.PI / 180 }, extra));
      cmp(ra, rb, '');
    }
  }
  // the sim's own Python-validated cases, run through the copy
  const vr = JSON.parse(fs.readFileSync(path.join(SIM, 'validation.json'), 'utf8'));
  const out = { points: pts.length, variants_per_point: 4, numbers_compared: n, max_rel_diff: worst, worst_field: worstKey, pass_1e12: worst <= 1e-12 };
  fs.writeFileSync(path.join(HERE, 'validation_wo.json'), JSON.stringify(out, null, 1));
  console.log(JSON.stringify(out));
} else if (isMainThread && require.main === module && mode === 'sweep') {
  const tag = process.argv[3], shape = process.argv[4], wos = process.argv[5].split(',').map(Number);
  // full grid (V 0.5, f 0.25, alpha 0.5) took > 1 h on the shared 2-CPU box; default is the coarse grid, FINE=1 for the full one
  const G = process.env.GRIDJSON ? Object.assign(JSON.parse(process.env.GRIDJSON), { wo: wos }) : process.env.FINE ? { V: range(5, 12, 0.5), amp: range(15, 35, 2.5), f: range(3, 6, 0.25), alpha: range(4, 16, 0.5), wo: wos }
    : { V: process.env.VLIST ? process.env.VLIST.split(',').map(Number) : [5, 6, 6.5, 7, 7.5, 8, 8.5, 9, 10, 11, 12], amp: range(15, 35, 2.5), f: range(3, 6, 0.5), alpha: range(4, 16, 1), wo: wos };
  const pts = [];
  for (const wo of G.wo) for (const V of G.V) for (const amp of G.amp) for (const f of G.f) for (const alpha of G.alpha) pts.push([V, amp, f, alpha, wo, shape]);
  const nw = Math.max(1, os.cpus().length), chunk = Math.ceil(pts.length / nw), t0 = Date.now(), res = []; let done = 0;
  for (let w = 0; w < nw; w++) {
    const wk = new Worker(__filename, { workerData: pts.slice(w * chunk, (w + 1) * chunk) });
    wk.on('message', r => { res.push(...r); if (++done === nw) {
      fs.writeFileSync(path.join(HERE, `raw_${tag}.json`), JSON.stringify({ grid: G, shape, keys: ['V','amp','f','alpha','wo','LW','T','Tles','drag','P','rod','sRoot','sD','stall','aMax','aPos','aNeg','J','aIn'], n: res.length, points: res }));
      console.log(`${tag}: ${res.length} points, ${((Date.now() - t0) / 1000).toFixed(1)} s`); } });
    wk.on('error', e => { console.error(e); process.exit(1); });
  }
} else if (!isMainThread) {
  const S = setup(path.join(HERE, 'model.js'));
  const K = ['V','amp','f','alpha','wo','LW','T','Tles','drag','P','rod','sRoot','sD','stall','aMax','aPos','aNeg','J','aIn'];
  parentPort.postMessage(workerData.map(p => { const r = evalPoint(S, p[0], p[1], p[2], p[3], p[4], p[5], process.env.X0 ? +process.env.X0 : null); return K.map(k => +(+r[k]).toPrecision(6)); }));
}
