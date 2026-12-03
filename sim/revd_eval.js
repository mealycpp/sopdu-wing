// Rev D wing evaluation helper for sweeps (vehicle integration). node-only.
//   const E = require('/home/rscl/sopdu-wing/sim/revd_eval.js');
//   const ctx = E.setup({ aero: 'v2', roots: 'window', washout: 0, washoutShape: 'linear', massKg: 0.350 });
//   const r = E.evalPoint(ctx, { V: 12, amp: 20, f: 3.5, alpha: 6, fa: 0, fp: 90 });
// Uses sim/build_data.json (python3 sim/build.py) + sim/model.js. Defaults: v2 aerodynamics, bond-window
// root springs, telescoped spar line mass (6/4 X 8-310, 4/2.5 X 270-552), no washout, AUW 350 g.
// Drag model as SWEEP.md: body+tail 0.006 m^2 x 0.4 + wing CD0 0.03 on 0.214 m^2 (override ctx.bodySCD / wingSCD).
const fs = require('fs'), path = require('path');
const HERE = __dirname;
function setup(o = {}) {
  const M = require(path.join(HERE, 'model.js'));
  const D = JSON.parse(fs.readFileSync(path.join(HERE, 'build_data.json'), 'utf8'));
  const GM = M.makeGeom(D.geo), n = M.XS.length;
  const L = M.layout(D.roots, D.dOfRoot, D.tipModel, D.tipD);
  const si = M.stationInputs({ d: L.d, pitch: L.pitch, gap: L.gap, finger: L.finger, cov: new Array(n).fill(1), Etpu: o.Etpu || 26,
    fingers: D.fingers, fingerFrac: D.fingerFrac, clear: D.channelClear, wall: D.channelWall, fingerD: D.tipD });
  const mA = (D.tpu_g + GM.m_fab + D.rod_g) * 1e-3 / (GM.A_mem * 1e-6);
  const lm = M.lineMass(GM, mA, { sleeveLM: D.geo.sleeveLM, doublerX1: D.geo.doublerX1, coreX0: D.geo.coreX0, sparX1: D.geo.sparX1 });
  const roots = o.roots || 'window', K = D.rootK;
  const opts = {};
  if ((o.aero || 'v2') === 'v2') opts.aero = Object.assign({ model: 'v2' }, o.aeroOpt || {});
  if (K && roots !== 'clamped') opts.kRoot = x => (x < K.split ? K[roots][0] : K[roots][1]);
  if (o.washout) { opts.washout = o.washout * Math.PI / 180; opts.washoutShape = o.washoutShape || 'linear'; }
  return { M, GM, D, si, mA, lm, opts, massKg: o.massKg || 0.350, bodySCD: o.bodySCD != null ? o.bodySCD : 0.006 * 0.4,
    wingSCD: o.wingSCD != null ? o.wingSCD : 0.214 * 0.03, kT: o.kT || 1 };
}
function evalPoint(c, p) {
  const { M } = c, W = c.massKg * 9.81, rad = Math.PI / 180;
  const R = M.run(c.GM, Object.assign({ f: p.f, V: p.V, alpha0: p.alpha * rad, phiAmp: p.amp * rad, weight: W, mA: c.mA, si: c.si, lineMass: c.lm,
    featherAmp: (p.fa || 0) * rad, featherPhase: (p.fp != null ? p.fp : 90) * rad, nt: p.nt || 72 }, c.opts));
  let over = 0, aMax = 0;
  for (const ae of R.AE) { let m = 0; for (let j = 0; j < M.XS.length; j++) if (M.XS[j] >= 400) m = Math.max(m, Math.abs(ae[j])); m /= rad; aMax = Math.max(aMax, m); if (m > 18) over++; }
  const drag = 0.5 * 1.225 * p.V * p.V * (c.bodySCD + c.wingSCD);
  const sep = R.FSEP ? R.FSEP.reduce((a, fs) => a + fs.filter((v, j) => M.XS[j] >= 400 && v < 0.7).length, 0) / (R.FSEP.length * M.XS.filter(x => x >= 400).length) : null;
  return { V: p.V, amp: p.amp, f: p.f, alpha: p.alpha, LW: R.LW, lift: R.Lmean, T: R.thrust * c.kT, Tles: (R.thrust + R.suction) * c.kT, drag,
    P: R.Paero + R.PinNoRecovery, Paero: R.Paero, Pin: R.PinNoRecovery, rod: R.rodMax, rodX: R.rodMaxX,
    sRoot: R.MspRoot * 1e3 / M.Zsec(6, 4), sD: R.MspD * 1e3 / M.Zsec(4, 2.5), MspRoot_Nm: R.MspRoot,
    stall18: over / R.AE.length, aMax, sepFracOuter: sep,
    twistMidDown: [0, 13, 26].map(j => R.TH[R.TH.length / 4][j] / rad) };
}
module.exports = { setup, evalPoint };
if (require.main === module) {
  const ops = [[12, 20, 3.5, 6], [8, 30, 4, 8], [7, 30, 4, 9.5], [10.5, 15, 4, 4.5], [6, 30, 4.5, 14]];
  for (const aero of ['v1', 'v2']) for (const [wo, sh] of [[0, 'linear'], [10, 'linear'], [10, 'hand']]) {
    const c = setup({ aero, washout: wo, washoutShape: sh });
    for (const op of ops) {
      const al = op[3] + (wo ? 4.5 : 0);
      const r = evalPoint(c, { V: op[0], amp: op[1], f: op[2], alpha: al });
      console.log(`${aero} wo ${wo}${wo ? sh : ''}`.padEnd(14), `${op[0]}/${op[1]}/${op[2]}/${al}`.padEnd(15),
        `L/W ${r.LW.toFixed(3)} T ${r.T.toFixed(2)} Tles ${r.Tles.toFixed(2)} D ${r.drag.toFixed(2)} amax ${r.aMax.toFixed(1)} st18 ${(100 * r.stall18).toFixed(0)}% P ${r.P.toFixed(1)} rod ${r.rod.toFixed(0)} spar ${r.sRoot.toFixed(0)}/${r.sD.toFixed(0)} tw ${r.twistMidDown.map(v => v.toFixed(1)).join('/')}`);
    }
  }
}
