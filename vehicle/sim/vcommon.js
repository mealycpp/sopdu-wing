// vehicle/sim harness: same setup/drag/constraints as improve/11_aero_model/common.js (rev C.2 as-built layout
// from sim/build_data.json), model = model_v2wo.js (v2 + washout), plus per-wing hinge moment (aero + inertia) for
// root-fitting / drive loads. Mass is applied in post-processing (Lmean returned).
const fs = require('fs'), path = require('path');
const SIM = path.join(__dirname, '..', '..', 'sim');
const RHO = 1.225;
const D = JSON.parse(fs.readFileSync(path.join(SIM, 'build_data.json'), 'utf8'));
// rev D: sim/model.js (v2 + washout + gull tip + rod-root spring) when build_data is rev D, else the local v2+washout copy
const M = require(process.env.VMODEL || (D.rev === 'D' ? path.join(SIM, 'model.js') : path.join(__dirname, 'model_v2wo.js')));
const KROOT = (D.rootK && process.env.VROOTS !== 'clamped') ? (K => (x => (x < D.rootK.split ? K[0] : K[1])))(D.rootK[process.env.VROOTS || 'window']) : null;
function setup() {
  const GM = M.makeGeom(D.geo), n = M.XS.length;
  const L = M.layout(D.roots, D.dOfRoot, D.tipModel, D.tipD);
  const si = M.stationInputs({ d: L.d, pitch: L.pitch, gap: L.gap, finger: L.finger, cov: new Array(n).fill(1), Etpu: 26,
    fingers: D.fingers, fingerFrac: D.fingerFrac, clear: D.channelClear, wall: D.channelWall, fingerD: D.tipD });
  const mA = (D.tpu_g + GM.m_fab + D.rod_g) * 1e-3 / (GM.A_mem * 1e-6);
  const lm = M.lineMass(GM, mA, { sleeveLM: D.geo.sleeveLM, doublerX1: D.geo.doublerX1, coreX0: D.geo.coreX0, sparX1: D.geo.sparX1 });
  return { M, GM, si, mA, lm };
}
function evalPoint(E, V, amp, f, alpha, wo = 0, fa = 0, fp = 90, opt = {}) {
  const { M, GM, si, mA, lm } = E, n = M.XS.length, dx = (M.XS[1] - M.XS[0]) * 1e-3;
  const R = M.run(GM, { f, V, alpha0: alpha * Math.PI / 180, phiAmp: amp * Math.PI / 180, weight: 1, mA, si, lineMass: lm,
    featherAmp: fa * Math.PI / 180, featherPhase: fp * Math.PI / 180, aero: opt.aero || { model: 'v2' }, washout: wo * Math.PI / 180,
    washoutShape: 'linear', washoutX0: 177.5, washoutX1: 590, nt: opt.nt || 72, kRoot: KROOT || undefined });
  let over = 0, aMax = 0;
  for (const ae of R.AE) { let m = 0; for (let j = 0; j < n; j++) if (M.XS[j] >= 400) m = Math.max(m, Math.abs(ae[j])); m *= 180 / Math.PI; aMax = Math.max(aMax, m); if (m > 18) over++; }
  let sep = 0, fOut = 0;
  for (const fr of R.FSEP) { let mn = 1, sm = 0, c = 0; for (let j = 0; j < n; j++) if (M.XS[j] >= 400) { mn = Math.min(mn, fr[j]); sm += fr[j]; c++; } if (mn < 0.5) sep++; fOut += sm / c; }
  sep /= R.FSEP.length; fOut /= R.FSEP.length;
  // rev D gull tip: the X>=400 'min f' metric is dominated by the tiny tip strips (X>540, chord < 110 mm); also report
  // sepMid = fraction of the cycle with any station X 400..520 below f 0.5, and sepA = chord-weighted separated
  // fraction of the outer wing (X>=400), cycle mean.
  let sepMid = 0, sepA = 0, cw = 0; for (let j = 0; j < n; j++) if (M.XS[j] >= 400) cw += E.GM.chord(M.XS[j]);
  for (const fr of R.FSEP) { let mn = 1, a = 0; for (let j = 0; j < n; j++) { const x = M.XS[j]; if (x >= 400 && x <= 520) mn = Math.min(mn, fr[j]); if (x >= 400 && fr[j] < 0.5) a += E.GM.chord(x); } if (mn < 0.5) sepMid++; sepA += a / cw; }
  sepMid /= R.FSEP.length; sepA /= R.FSEP.length;
  const WO = R.wo || M.XS.map(x => (wo * Math.PI / 180) * Math.min(1, Math.max(0, (x - 177.5) / (590 - 177.5))));
  // per-wing hinge moment the drive must supply (N m, + = wing-up direction), aero + inertia (07 hinge_torque.js)
  const om = 2 * Math.PI * f, A = amp * Math.PI / 180, nt = R.t.length; let Mpk = 0, Mpos = 0, Mneg = 0;
  const Mh = [];
  for (let i = 0; i < nt; i++) {
    let m = 0; for (let j = 0; j < n; j++) m += R.NN[i][j] * Math.cos(R.A0[i] - WO[j] - R.TH[i][j]) * (M.XS[j] * 1e-3) * dx;
    const tot = -m + R.Iflap * (-A * om * om * Math.cos(om * R.t[i]));
    Mh.push(tot); Mpk = Math.max(Mpk, Math.abs(tot)); Mpos = Math.max(Mpos, tot); Mneg = Math.min(Mneg, tot);
  }
  const out = { V, amp, f, alpha, wo, fa, fp, L: R.Lmean, T: R.thrust, Tles: R.thrust + R.suction,
    P: R.Paero + R.PinNoRecovery, Paero: R.Paero, Pin: R.PinNoRecovery, rod: R.rodMax,
    sRoot: R.MspRoot * 1e3 / M.Zsec(6, 2.5), sD: R.MspD * 1e3 / M.Zsec(4, 2.5),
    stall: over / R.AE.length, aMax, sep, sepMid, sepA, fOut, Mpk, Mpos, Mneg, Iflap: R.Iflap };
  if (opt.full) Object.assign(out, { t: Array.from(R.t), Mh, Pa: Array.from(R.Pa) });
  return out;
}
module.exports = { D, M, setup, evalPoint, RHO, KROOT };
