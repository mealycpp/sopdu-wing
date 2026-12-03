// Shared harness for improve/11_aero_model: same setup and point evaluation as sim/sweep.js
// (rev C.2 as-built layout from sim/build_data.json, drag model, constraints), parameterised by
// the model module and the aero option. Read-only on sim/.
const fs = require('fs'), path = require('path');
const SIM = path.join(__dirname, '..', '..', 'sim');
const RHO = 1.225, BODY_SCD = 0.006 * 0.4, WING_SCD = 0.214 * 0.03, MASS = 0.350;
const D = JSON.parse(fs.readFileSync(path.join(SIM, 'build_data.json'), 'utf8'));
const M1 = require(path.join(SIM, 'model.js'));
const M2 = require(path.join(__dirname, 'model_v2.js'));

// --- presets, as sim/index.html preset() + autoMA()
function stIn(M, st) {
  return M.stationInputs({ d: st.d, pitch: st.pitch, gap: st.gap, finger: st.finger, cov: st.cov, Etpu: st.Etpu, tpuInEI: st.tpuInEI,
    fingers: D.fingers, fingerFrac: st.fingerFrac, clear: D.channelClear, wall: D.channelWall, fingerD: st.fingerD });
}
function estVeinMass(M, GM, si, st) {
  const XS = M.XS; let m = 0;
  for (let j = 0; j < XS.length; j++) {
    if (st.finger[j]) continue;
    const c = GM.chord(XS[j]), Lr = (c - D.geo.membraneY0 - 3) / GM.cs, Lv = (c - D.geo.membraneY0) / GM.cs, d = st.d[j];
    const rod = M.consts.RHO_CF * Math.PI / 4 * d * d * Lr * st.cov[j];
    const cl = D.channelClear ?? 0.10, tpuA = (d + cl + 2 * (D.channelWall ?? 0.45)) * si.top[j] - (d + cl) * (si.p2[j] - 0.4);
    m += (rod + tpuA * Lv * D.geo.tpuDensity) * 20 / st.pitch[j];
  }
  if (D.fingers && st.finger.some(Boolean)) { const Ls = D.fingers.len.reduce((a, b) => a + b, 0); m += M.consts.RHO_CF * Math.PI / 4 * st.fingerD ** 2 * Ls * st.fingerFrac; }
  return m;
}
function presetState(M, k) {
  const NS = M.XS.length, rc0 = D.sweep.recommended, rcF = D.sweep.feather.recommended;
  const base = { fa: 0, fp: 90, f: 4.5, amp: 30, V: 6, alpha: 14, mass: 350, Etpu: 26, tpuInEI: true, mAauto: true, mAman: 0.30, cov: new Array(NS).fill(1) };
  const L = M.layout(D.roots, D.dOfRoot, D.tipModel, D.tipD);
  const built = { d: L.d, pitch: L.pitch, gap: L.gap, finger: L.finger, tipModel: D.tipModel, fingerD: D.tipD, fingerFrac: D.tipModel === 'fingers' ? D.fingerFrac : 1 };
  const sched = x => x < 250 ? 1.0 : x < 400 ? 0.9 : x < 480 ? 0.8 : x < 540 ? 0.7 : 0.6;
  if (k === 'cruise') return Object.assign({}, base, built, { f: rc0.f, amp: rc0.amp, V: rc0.V, alpha: rc0.alpha });
  if (k === 'cruiseF') return Object.assign({}, base, built, { f: rcF.f, amp: rcF.amp, V: rcF.V, alpha: rcF.alpha, fa: rcF.fa, fp: rcF.fp });
  if (k === 'revC') return Object.assign({}, base, built);
  if (k === 'all1') return Object.assign({}, base, { d: new Array(NS).fill(1.0), pitch: new Array(NS).fill(22), gap: new Array(NS).fill(22), finger: new Array(NS).fill(false), tipModel: 'strips', fingerD: 1.0, fingerFrac: 1 });
  if (k === 'anal') return Object.assign({}, base, { alpha: 12.5, d: M.XS.map(sched), pitch: new Array(NS).fill(22), gap: new Array(NS).fill(22), finger: new Array(NS).fill(false), tipModel: 'strips', fingerD: 0.6, fingerFrac: 1, tpuInEI: false, mAauto: false, mAman: 0.2021 });
  throw new Error(k);
}
function presetInputs(M, k) {
  const GM = M.makeGeom(D.geo), S = presetState(M, k), si = stIn(M, S);
  let mA;
  if (!S.mAauto) mA = S.mAman;
  else {
    const L = M.layout(D.roots, D.dOfRoot, D.tipModel, D.tipD), NS = M.XS.length;
    const b = { d: L.d, pitch: L.pitch, gap: L.gap, finger: L.finger, cov: new Array(NS).fill(1), Etpu: 26, fingerD: D.tipD, fingerFrac: D.tipModel === 'fingers' ? D.fingerFrac : 1 };
    const baseEst = estVeinMass(M, GM, stIn(M, b), b);
    mA = (D.tpu_g + GM.m_fab + D.rod_g + estVeinMass(M, GM, si, S) - baseEst) * 1e-3 / (GM.A_mem * 1e-6);
  }
  const lm = M.lineMass(GM, mA, { sleeveLM: D.geo.sleeveLM, doublerX1: D.geo.doublerX1 });
  return { M, GM, si, mA, lm, S };
}
// sweep.js setup() (rev C.2 as built, mA from parts) -- identical to presetInputs('revC') mass
function setup(M) {
  const GM = M.makeGeom(D.geo), n = M.XS.length;
  const L = M.layout(D.roots, D.dOfRoot, D.tipModel, D.tipD);
  const si = M.stationInputs({ d: L.d, pitch: L.pitch, gap: L.gap, finger: L.finger, cov: new Array(n).fill(1), Etpu: 26,
    fingers: D.fingers, fingerFrac: D.fingerFrac, clear: D.channelClear, wall: D.channelWall, fingerD: D.tipD });
  const mA = (D.tpu_g + GM.m_fab + D.rod_g) * 1e-3 / (GM.A_mem * 1e-6);
  const lm = M.lineMass(GM, mA, { sleeveLM: D.geo.sleeveLM, doublerX1: D.geo.doublerX1 });
  return { M, GM, si, mA, lm };
}
// sweep.js evalPoint + v2 metrics: sep = fraction of cycle with min outer (X >= 400) f < 0.5,
// fOut = cycle-mean of the outer-station mean f (1 attached, 0.04 fully separated)
function evalPoint(E, V, amp, f, alpha, fa = 0, fp = 90, aero = undefined, mass = MASS) {
  const { M, GM, si, mA, lm } = E, W = mass * 9.81;
  const R = M.run(GM, { f, V, alpha0: alpha * Math.PI / 180, phiAmp: amp * Math.PI / 180, weight: W, mA, si, lineMass: lm,
    featherAmp: fa * Math.PI / 180, featherPhase: fp * Math.PI / 180, aero });
  let over = 0, aMax = 0;
  for (const ae of R.AE) { let m = 0; for (let j = 0; j < M.XS.length; j++) if (M.XS[j] >= 400) m = Math.max(m, Math.abs(ae[j])); m *= 180 / Math.PI; aMax = Math.max(aMax, m); if (m > 18) over++; }
  let sep = NaN, fOut = NaN;
  if (R.FSEP) {
    let s = 0, fm = 0, k = 0;
    for (const fr of R.FSEP) { let mn = 1, sm = 0, c = 0; for (let j = 0; j < M.XS.length; j++) if (M.XS[j] >= 400) { mn = Math.min(mn, fr[j]); sm += fr[j]; c++; } if (mn < 0.5) s++; fm += sm / c; k++; }
    sep = s / k; fOut = fm / k;
  }
  const drag = 0.5 * RHO * V * V * (BODY_SCD + WING_SCD);
  return { V, amp, f, alpha, fa, fp, LW: R.LW, T: R.thrust, Tles: R.thrust + R.suction, S: R.suction, drag,
    P: R.Paero + R.PinNoRecovery, Paero: R.Paero, Pin: R.PinNoRecovery, rod: R.rodMax, rodX: R.rodMaxX,
    sRoot: R.MspRoot * 1e3 / M.Zsec(6, 2.5), sD: R.MspD * 1e3 / M.Zsec(4, 2.5),
    stall: over / R.AE.length, aMax, sep, fOut, perErr: R.periodicErr,
    J: V / (2 * 2 * amp * Math.PI / 180 * f * 0.59),
    tw: [0, 13, 26].map(j => R.TH[R.TH.length / 4][j] * 180 / Math.PI) };
}
const feasible = (p, les) => p.LW >= 1.05 && p.rod <= 700 && p.sRoot <= 300 && p.sD <= 300 && (les ? p.Tles : p.T) >= p.drag;
module.exports = { D, M1, M2, setup, presetInputs, presetState, evalPoint, feasible, MASS };
