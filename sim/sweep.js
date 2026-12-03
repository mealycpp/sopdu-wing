// Operating-point sweep on the rev C.1 "current" layout (sim/build_data.json, geometry unchanged).
// node sim/sweep.js [workers]  -> sim/sweep_raw.json (every point) ; summarised by sweep.py
const { Worker, isMainThread, parentPort, workerData } = require('worker_threads');
const fs = require('fs'), path = require('path'), os = require('os');
const HERE = __dirname;
const GRID = {
  V: range(5, 12, 0.5), amp: range(15, 35, 2.5), f: range(3, 6, 0.25), alpha: range(6, 16, 0.5) };
function range(a, b, s) { const o = []; for (let v = a; v <= b + 1e-9; v += s) o.push(+v.toFixed(4)); return o; }
// drag model (stated in SWEEP.md): body+tail frontal 0.006 m^2 x CD 0.4 + wing profile CD0 0.03 on 0.214 m^2
const RHO = 1.225, BODY_SCD = 0.006 * 0.4, WING_SCD = 0.214 * 0.03, MASS = 0.350;

function evalPoint(M, GM, D, si, mA, lm, V, amp, f, alpha, fa = 0, fp = 90) {
  const W = MASS * 9.81;
  const R = M.run(GM, { f, V, alpha0: alpha * Math.PI / 180, phiAmp: amp * Math.PI / 180, weight: W, mA, si, lineMass: lm, featherAmp: fa * Math.PI / 180, featherPhase: fp * Math.PI / 180 });
  let over = 0, aMax = 0;
  for (const ae of R.AE) { let m = 0; for (let j = 0; j < M.XS.length; j++) if (M.XS[j] >= 400) m = Math.max(m, Math.abs(ae[j])); m *= 180 / Math.PI; aMax = Math.max(aMax, m); if (m > 18) over++; }
  const drag = 0.5 * RHO * V * V * (BODY_SCD + WING_SCD);
  return { V, amp, f, alpha, fa, fp, LW: R.LW, T: R.thrust, Tles: R.thrust + R.suction, drag,
    P: R.Paero + R.PinNoRecovery, Paero: R.Paero, Pin: R.PinNoRecovery, rod: R.rodMax, rodX: R.rodMaxX,
    sRoot: R.MspRoot * 1e3 / M.Zsec(6, 2.5), sD: R.MspD * 1e3 / M.Zsec(4, 2.5),
    stall: over / R.AE.length, aMax, J: V / (2 * 2 * amp * Math.PI / 180 * f * 0.59),
    tw: [0, 13, 26].map(j => R.TH[R.TH.length / 4][j] * 180 / Math.PI) };
}
function setup() {
  const M = require(path.join(HERE, 'model.js'));
  const D = JSON.parse(fs.readFileSync(path.join(HERE, 'build_data.json'), 'utf8'));
  const GM = M.makeGeom(D.geo), n = M.XS.length;
  const L = M.layout(D.roots, D.dOfRoot, D.tipModel, D.tipD);
  const si = M.stationInputs({ d: L.d, pitch: L.pitch, gap: L.gap, finger: L.finger, cov: new Array(n).fill(1), Etpu: 26,
    fingers: D.fingers, fingerFrac: D.fingerFrac, clear: D.channelClear, wall: D.channelWall, fingerD: D.tipD });
  const mA = (D.tpu_g + GM.m_fab + D.rod_g) * 1e-3 / (GM.A_mem * 1e-6);          // page "from parts", no delta
  const lm = M.lineMass(GM, mA, { sleeveLM: D.geo.sleeveLM, doublerX1: D.geo.doublerX1 });
  return { M, GM, D, si, mA, lm };
}
function geomSens() {   // geometry levers at three operating points (report only; geometry is not changed)
  const M = require(path.join(HERE, 'model.js')), D = JSON.parse(fs.readFileSync(path.join(HERE, 'build_data.json'), 'utf8'));
  const GM = M.makeGeom(D.geo), n = M.XS.length, out = [];
  for (const op of [[6, 30, 4.5, 14], [8, 15, 3, 8], [11.5, 17.5, 3.75, 6]])
    for (const [frac, E, mp] of [[D.fingerFrac, 26, 0], [0.5, 26, 0], [0.3, 26, 0], [0.3, 9.2, 0], [D.fingerFrac, 26, 66], [0.3, 9.2, 66]]) {
      const L = M.layout(D.roots, D.dOfRoot, D.tipModel, D.tipD);
      if (mp) M.XS.forEach((x, j) => { if (x >= 250 && x < 480) { L.pitch[j] = mp; L.gap[j] = mp; } });
      const si = M.stationInputs({ d: L.d, pitch: L.pitch, gap: L.gap, finger: L.finger, cov: new Array(n).fill(1), Etpu: E, fingers: D.fingers, fingerFrac: frac, clear: D.channelClear, wall: D.channelWall, fingerD: D.tipD });
      const mA = (D.tpu_g + GM.m_fab + D.rod_g) * 1e-3 / (GM.A_mem * 1e-6);
      const p = evalPoint(M, GM, D, si, mA, M.lineMass(GM, mA, { sleeveLM: D.geo.sleeveLM, doublerX1: D.geo.doublerX1 }), ...op);
      out.push({ op, fingerFrac: frac, Etpu: E, midPitch: mp || 'as built', ...p });
    }
  return out;
}
if (isMainThread && require.main === module && process.argv[2] === '--geom') {
  fs.writeFileSync(path.join(HERE, 'sweep_geom.json'), JSON.stringify(geomSens()));
  console.log('geometry sensitivity -> sweep_geom.json');
} else if (isMainThread && require.main === module) {
  const FEATHER = process.argv[2] === '--feather';
  const G2 = FEATHER ? { V: range(5, 12, 1), amp: range(15, 35, 5), f: range(3, 6, 0.5), alpha: range(6, 16, 2), fa: range(0, 40, 5), fp: range(0, 165, 15) } : GRID;
  const pts = [];
  for (const V of G2.V) for (const amp of G2.amp) for (const f of G2.f) for (const alpha of G2.alpha)
    for (const fa of (G2.fa || [0])) for (const fp of (fa ? (G2.fp || [90]) : [90])) pts.push([V, amp, f, alpha, fa, fp]);
  const nw = Math.max(1, os.cpus().length);
  const t0 = Date.now(); const res = []; let done = 0;
  const chunk = Math.ceil(pts.length / nw);
  for (let w = 0; w < nw; w++) {
    const wk = new Worker(__filename, { workerData: pts.slice(w * chunk, (w + 1) * chunk) });
    wk.on('message', r => { res.push(...r); if (++done === nw) {
      const { mA } = setup();
      fs.writeFileSync(path.join(HERE, FEATHER ? 'sweep_feather_raw.json' : 'sweep_raw.json'), JSON.stringify({ grid: G2, mA, drag: { rho: RHO, body_SCD: BODY_SCD, wing_SCD: WING_SCD, mass_kg: MASS }, n: res.length, points: res }));
      console.log(`${res.length} points, ${nw} workers, ${((Date.now() - t0) / 1000).toFixed(1)} s, mA ${mA.toFixed(4)}`);
    } });
    wk.on('error', e => { console.error(e); process.exit(1); });
  }
} else if (!isMainThread) {
  const { M, GM, D, si, mA, lm } = setup();
  parentPort.postMessage(workerData.map(p => evalPoint(M, GM, D, si, mA, lm, ...p)));
}
module.exports = { evalPoint, setup };
