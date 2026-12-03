// SOPDU test stand -- model predictions for the test matrix (reads the shared model, writes only here).
// node improve/10_stand/code/predict.js [matrix.csv] [out.json]
// For every test point: cycle-mean lift, thrust (normal-force only) and LE-suction thrust (both wings),
// aero power, inertial power (no recovery), plus phase histories (72 phases) for phase-averaged comparison,
// and the wing inertial reaction at the pivots (for load-cell sizing; the model's Lz is aero only).
// "locked" points (amp 0) give the static-wing reference used for delta-thrust = X(flap) - X(locked).
const fs = require('fs'), path = require('path');
const SIM = path.resolve(__dirname, '../../../sim');
const { setup } = require(path.join(SIM, 'sweep.js'));
const { M, GM, si, mA, lm } = setup();
const HERE = path.resolve(__dirname, '..');
const matrixPath = process.argv[2] || path.join(HERE, 'test_matrix.csv');
const outPath = process.argv[3] || path.join(HERE, 'predictions.json');

function readMatrix(p) {
  const L = fs.readFileSync(p, 'utf8').trim().split(/\r?\n/).filter(l => !l.startsWith('#'));
  const H = L[0].split(',').map(s => s.trim());
  return L.slice(1).map(l => { const v = l.split(','); const o = {}; H.forEach((h, i) => o[h] = isNaN(+v[i]) || v[i].trim() === '' ? v[i].trim() : +v[i]); return o; });
}
const W = 0.350 * 9.81, RHO = 1.225, SCD_BODY = 0.006 * 0.4, SCD_WING = 0.214 * 0.03;
const dx = (M.XS[1] - M.XS[0]) * 1e-3;
// first and second mass moments of one wing about the pivot (line mass already includes spar, sleeve, membrane)
let S1 = 0, I1 = 0; M.XS.forEach((x, j) => { S1 += lm[j] * x * 1e-3 * dx; I1 += lm[j] * (x * 1e-3) ** 2 * dx; });

function predict(pt) {
  if (pt.config && pt.config !== 'wing') return inertOnly(pt);
  const amp = pt.amp_deg, f = pt.f_hz > 0 ? pt.f_hz : 3.5, V = pt.V_ms;
  const R = M.run(GM, { f, V, alpha0: pt.incidence_deg * Math.PI / 180, phiAmp: amp * Math.PI / 180, weight: W, mA, si, lineMass: lm,
    suctionStall: pt.suction_stall_deg || 18 });
  const nt = R.t.length, om = 2 * Math.PI * f, A = amp * Math.PI / 180;
  // inertial reaction of both wings on the fuselage (vertical), from the strip line mass: F = -sum m r phi'' cos(phi) + m r phi'^2 sin(phi)
  const Fin = [], Fs = [];
  let aMax = 0, stall = 0;
  for (let i = 0; i < nt; i++) {
    const t = R.t[i], phi = A * Math.cos(om * t), pd = -A * om * Math.sin(om * t), pdd = -A * om * om * Math.cos(om * t);
    Fin.push(2 * S1 * (pdd * Math.cos(phi) - pd * pd * Math.sin(phi)));   // +up on fuselage when the wing accelerates down
    let m = 0; for (let j = 0; j < M.XS.length; j++) if (M.XS[j] >= 400) m = Math.max(m, Math.abs(R.AE[i][j]));
    m *= 180 / Math.PI; aMax = Math.max(aMax, m); if (m > 18) stall++;
    Fs.push(2 * R.Fs[i]);
  }
  const r3 = v => +v.toFixed(4);
  return {
    id: pt.id, config: 'wing', V_ms: V, f_hz: pt.f_hz, amp_deg: amp, incidence_deg: pt.incidence_deg,
    L_N: r3(R.Lmean), T_normal_N: r3(R.thrust), T_les_N: r3(R.thrust + R.suction), suction_N: r3(R.suction),
    drag_model_N: r3(0.5 * RHO * V * V * (SCD_BODY + SCD_WING)), drag_wing_only_N: r3(0.5 * RHO * V * V * SCD_WING),
    P_aero_W: r3(R.Paero), P_inertial_norecov_W: r3(R.PinNoRecovery), stall_frac: r3(stall / nt), aeff_max_outer_deg: +aMax.toFixed(1),
    J: V > 0 && amp > 0 ? r3(V / (2 * 2 * A * f * 0.59)) : null,
    peak: { Lz_max: r3(2 * Math.max(...R.Lz)), Lz_min: r3(2 * Math.min(...R.Lz)), Fx_max: r3(2 * Math.max(...R.Fx)), Fx_min: r3(2 * Math.min(...R.Fx)),
      Fin_max: r3(Math.max(...Fin)), Fin_min: r3(Math.min(...Fin)),
      crank_torque_Nm_max: r3(Math.max(...R.Pa.map((p, i) => 2 * (p + R.Pi[i]))) / om) },
    phase: { t_over_T: Array.from(R.t, v => r3(v * f)), Lz_N: Array.from(R.Lz, v => r3(2 * v)), Fx_normal_N: Array.from(R.Fx, v => r3(2 * v)),
      Fx_suction_N: Fs.map(r3), Finertial_z_N: Fin.map(r3), phi_deg: R.PHI.map(v => +(v * 180 / Math.PI).toFixed(2)),
      crank_torque_Nm: Array.from(R.Pa, (p, i) => r3(2 * (p + R.Pi[i]) / om)), P_aero_W: Array.from(R.Pa, v => r3(2 * v)) },
  };
}
// tare / bare drive / dummy runs: no aero; dummy carries the same inertia as the wings (S1, I_flap matched)
function inertOnly(pt) {
  const f = pt.f_hz, A = pt.amp_deg * Math.PI / 180, om = 2 * Math.PI * f, nt = 72, dum = pt.config === 'dummy';
  let pin = 0, fmax = 0;
  for (let i = 0; i < nt; i++) { const t = i / nt / (f || 1), pd = -A * om * Math.sin(om * t), pdd = -A * om * om * Math.cos(om * t), phi = A * Math.cos(om * t);
    pin += Math.max(0, 2 * I1 * pdd * pd); fmax = Math.max(fmax, Math.abs(2 * S1 * (pdd * Math.cos(phi) - pd * pd * Math.sin(phi)))); }
  return { id: pt.id, config: pt.config, V_ms: pt.V_ms, f_hz: f, amp_deg: pt.amp_deg, incidence_deg: pt.incidence_deg, L_N: 0, T_normal_N: 0, T_les_N: 0, suction_N: 0,
    P_aero_W: 0, P_inertial_norecov_W: dum && f ? +(pin / nt).toFixed(4) : 0, peak: { Fin_max: dum ? +fmax.toFixed(3) : 0 } };
}
const pts = readMatrix(matrixPath);
const out = { model: 'sim/model.js via sim/sweep.js setup() (rev ' + require(path.join(SIM, 'build_data.json')).rev + ')', mA_kg_m2: mA,
  wing_first_moment_kgm: S1, wing_Iflap_kgm2: I1, phase_convention: 'phi = amp cos(2 pi f t): t/T = 0 top of stroke, 0.5 bottom',
  drag_assumption: 'body+tail 0.006 m2 x 0.4, wing 0.214 m2 x CD0 0.03 (SWEEP.md)', points: pts.map(predict) };
fs.writeFileSync(outPath, JSON.stringify(out, null, 1));
console.log('id,V,f,amp,inc,L,T_normal,T_les,P_aero,stall,aeffmax,Lzmax,Lzmin,Fin_pk,torque_pk');
for (const p of out.points.filter(q => q.phase)) console.log([p.id, p.V_ms, p.f_hz, p.amp_deg, p.incidence_deg, p.L_N, p.T_normal_N, p.T_les_N, p.P_aero_W, p.stall_frac, p.aeff_max_outer_deg,
  p.peak.Lz_max, p.peak.Lz_min, Math.max(Math.abs(p.peak.Fin_max), Math.abs(p.peak.Fin_min)).toFixed(3), p.peak.crank_torque_Nm_max].join(','));
console.log(`wing first moment S1 ${S1.toFixed(5)} kg m, Iflap ${I1.toFixed(6)} kg m2 (per wing)`);
