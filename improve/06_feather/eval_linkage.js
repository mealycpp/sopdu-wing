// Aero check of the linkage's real feather waveform: project model with theta_f(t) from linkage_table.json (crank -> time
// via the flap fundamental phase), compared to the ideal sinusoid. Same evaluation as sim/sweep.js evalPoint.
const path = require('path'), fs = require('fs');
const M = require('./model_ff.js');
const { setup } = require('/home/rscl/sopdu-wing/sim/sweep.js');
const { GM, D, si, mA, lm } = setup();
const tab = JSON.parse(fs.readFileSync(path.join(__dirname, 'linkage_table.json')));
const [V, amp, f, alpha] = [11, 35, 4, 6], d2r = Math.PI / 180, om = 2 * Math.PI * f, W = 0.35 * 9.81, RHO = 1.225;
function ev(extra) {
  const R = M.run(GM, Object.assign({ f, V, alpha0: alpha * d2r, phiAmp: amp * d2r, weight: W, mA, si, lineMass: lm }, extra));
  let over = 0, aMax = 0;
  for (const ae of R.AE) { let m = 0; for (let j = 0; j < M.XS.length; j++) if (M.XS[j] >= 400) m = Math.max(m, Math.abs(ae[j])); m /= d2r; aMax = Math.max(aMax, m); if (m > 18) over++; }
  const drag = 0.5 * RHO * V * V * (0.006 * 0.4 + 0.214 * 0.03);
  return { LW: +R.LW.toFixed(3), T: +R.thrust.toFixed(3), Tles: +(R.thrust + R.suction).toFixed(3), drag: +drag.toFixed(3), P: +(R.Paero + R.PinNoRecovery).toFixed(2), stall: over / R.AE.length, aMax: +aMax.toFixed(2) };
}
const G = tab.gamma_deg, TH = tab.theta_deg;
const fn = tt => { let gd = ((om * tt - tab.P_rad) / d2r) % 360; if (gd < 0) gd += 360; return M.interp(gd, G.concat([360]), TH.concat([TH[0]])) * d2r; };
const out = { ideal: ev({ featherAmp: 20 * d2r, featherPhase: 60 * d2r }), linkage: ev({ featherFn: fn }),
  servo_lag10: ev({ featherAmp: 20 * d2r, featherPhase: 50 * d2r }), servo_amp16: ev({ featherAmp: 16 * d2r, featherPhase: 60 * d2r }) };
console.log(JSON.stringify(out, null, 1)); fs.writeFileSync(path.join(__dirname, 'eval_linkage.json'), JSON.stringify(out, null, 1));
