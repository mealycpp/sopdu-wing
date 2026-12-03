// SOPDU full-vehicle power: runs sim/model.js (read-only import) at given AUW.
// usage: node power_model.js <AUW_g ...>   -> power_model.json
// Reuses sim/sweep.js setup() (same geometry, layout, areal mass, line mass, drag model) but
// evaluates with the actual AUW instead of the fixed 350 g, and adds a feathering-servo load
// estimate (aero pitching moment about the spar axis + wing pitch inertia) that sweep.js does not model.
const path = require('path'), fs = require('fs');
const SIM = path.join(__dirname, '..', '..', 'sim');
const { setup } = require(path.join(SIM, 'sweep.js'));
const { M, GM, D, si, mA, lm } = setup();
const RHO = 1.225, BODY_SCD = 0.006 * 0.4, WING_SCD = 0.214 * 0.03, g = 9.81;
const d2r = Math.PI / 180;

// chordwise pitch inertia of one half-wing about the spar axis (Y = 0, LE):
// membrane strip (areal mA from Y0 to c): integral of y^2 dm ; spar/doubler on the axis contribute ~0
function pitchInertia() {
  let I = 0; const dx = (M.XS[1] - M.XS[0]) * 1e-3;
  for (const x of M.XS) { const c = GM.chord(x) * 1e-3, y0 = GM.geo.membraneY0 * 1e-3;
    I += mA * (c ** 3 - y0 ** 3) / 3 * dx; }
  return I; // kg m^2 (strip stations only, X 60..580)
}
const IPITCH = pitchInertia();

function evalAt(auw_g, V, amp, f, alpha, fa = 0, fp = 90) {
  const W = auw_g * 1e-3 * g, om = 2 * Math.PI * f;
  const R = M.run(GM, { f, V, alpha0: alpha * d2r, phiAmp: amp * d2r, weight: W, mA, si, lineMass: lm,
    featherAmp: fa * d2r, featherPhase: fp * d2r });
  let over = 0, aMax = 0;
  for (const ae of R.AE) { let m = 0; for (let j = 0; j < M.XS.length; j++) if (M.XS[j] >= 400) m = Math.max(m, Math.abs(ae[j])); m /= d2r; aMax = Math.max(aMax, m); if (m > 18) over++; }
  const drag = 0.5 * RHO * V * V * (BODY_SCD + WING_SCD);
  // feathering servo load per wing: Mp = sum N'(x) * xcp(x) dx (normal force at quarter chord, aft of spar
  // -> nose-down moment) + I * theta_dd ; servo shaft power = Mp * theta_dot
  let Pf = 0, PfPos = 0, Mpk = 0;
  if (fa) {
    const dx = (M.XS[1] - M.XS[0]) * 1e-3, nt = R.t.length;
    for (let i = 0; i < nt; i++) {
      const tt = R.t[i]; let Ma = 0;
      for (let j = 0; j < M.XS.length; j++) Ma += R.NN[i][j] * 0.25 * GM.chord(M.XS[j]) * 1e-3 * dx;
      const thd = -fa * d2r * om * Math.sin(om * tt + fp * d2r), thdd = -fa * d2r * om * om * Math.cos(om * tt + fp * d2r);
      // servo must hold against the aero moment (which tends to raise theta_f, nose... sign kept magnitude-wise) and accelerate the wing
      const Ms = -Ma + IPITCH * thdd;          // torque the servo applies (positive = theta_f increasing)
      const p = Ms * thd; Pf += p / nt; PfPos += Math.max(0, p) / nt; Mpk = Math.max(Mpk, Math.abs(Ms));
    }
  }
  // hinge moment per wing (aero + flapping inertia), for crank torque: Mroot (aero) + Iflap*phidd
  let Mh = 0; for (let i = 0; i < R.t.length; i++) { const phidd = -amp * d2r * om * om * Math.cos(om * R.t[i]); Mh = Math.max(Mh, Math.abs(R.Mroot[i] + R.Iflap * phidd)); }
  return { auw_g, V, amp, f, alpha, fa, fp, LW: R.LW, Lmean_N: R.Lmean, T: R.thrust, Tles: R.thrust + R.suction, drag,
    Paero: R.Paero, Pin: R.PinNoRecovery, P: R.Paero + R.PinNoRecovery, stall: over / R.AE.length, aMax,
    rod: R.rodMax, sRoot: R.MspRoot * 1e3 / M.Zsec(6, 2.5), sD: R.MspD * 1e3 / M.Zsec(4, 2.5),
    hingeMomentPk_Nm: Mh, Iflap: R.Iflap, featherServoPavg_W_perwing: Pf, featherServoPpos_W_perwing: PfPos, featherServoTpk_Nm: Mpk };
}
function ok(r, les) { return r.stall === 0 && r.LW >= 1.10 && (les ? r.Tles >= 1.2 * r.drag : r.T >= r.drag) && r.rod <= 700 && r.sRoot <= 300 && r.sD <= 300; }
function rng(a, b, s) { const o = []; for (let v = a; v <= b + 1e-9; v += s) o.push(+v.toFixed(3)); return o; }

const auws = process.argv.slice(2).map(Number); if (!auws.length) auws.push(350);
const out = { IPITCH_kgm2: IPITCH, mA, points: [], reopt: {} };
for (const a of auws) {
  out.points.push({ tag: 'cruise 12/20/3.5/6', ...evalAt(a, 12, 20, 3.5, 6) });
  out.points.push({ tag: 'feather 11/35/4/6 th20 psi60', ...evalAt(a, 11, 35, 4, 6, 20, 60) });
  // re-optimise at this AUW, same rule as SWEEP.md recommended cruise (stall-free, L/W>=1.10, T+LES>=1.2D, stress), min shaft power
  let best = null, bestN = null;
  for (const V of rng(9, 14, 0.5)) for (const amp of rng(15, 30, 2.5)) for (const f of rng(3, 5, 0.25)) for (const al of rng(4, 12, 0.5)) {
    const r = evalAt(a, V, amp, f, al);
    if (ok(r, true) && (!best || r.P < best.P)) best = r;
  }
  // feathered, model's own thrust (no LES), near the SWEEP optimum
  for (const V of [10, 11, 12, 13]) for (const amp of [30, 35]) for (const f of [3.5, 4, 4.5]) for (const al of [6, 7, 8]) for (const fa of [15, 20, 25]) for (const fp of [45, 60])  {
    const r = evalAt(a, V, amp, f, al, fa, fp);
    if (ok(r, false) && (!bestN || r.P < bestN.P)) bestN = r;
  }
  out.reopt[a] = { lesRule: best, featherNormal: bestN };
  console.error('AUW', a, 'done', best && [best.V, best.amp, best.f, best.alpha, best.LW.toFixed(3), best.P.toFixed(1)], bestN && [bestN.V, bestN.amp, bestN.f, bestN.alpha, bestN.fa, bestN.fp, bestN.LW.toFixed(3), bestN.P.toFixed(1)]);
}
fs.writeFileSync(path.join(__dirname, 'power_model.json'), JSON.stringify(out, null, 1));
for (const p of out.points) console.log(p.tag, p.auw_g, 'LW', p.LW.toFixed(3), 'L', p.Lmean_N.toFixed(3), 'Pa', p.Paero.toFixed(2), 'Pi', p.Pin.toFixed(2), 'T', p.T.toFixed(3), 'Tles', p.Tles.toFixed(3), 'D', p.drag.toFixed(3), 'stall', p.stall.toFixed(2), 'Mh', p.hingeMomentPk_Nm.toFixed(2), 'Pf', p.featherServoPavg_W_perwing.toFixed(2), p.featherServoPpos_W_perwing.toFixed(2), 'Tf', p.featherServoTpk_Nm.toFixed(3));
