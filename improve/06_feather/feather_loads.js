// Feathering actuator loads at the sim best feathered point, from the project model (sim/model.js, read-only).
// node feather_loads.js [V amp f alpha th0 psi]  -> feather_loads.json
// Torque about the spar axis (X), nose-up positive, required from the actuator:
//   T = (I_wing + I_addedmass) th'' + M_qs (quasi-steady normal force x chordwise CP, model's own load shape)
//       + M_inertia (membrane flap-acceleration load x its arm) + M_rate (pitch-rate circulatory, 3/4-chord) + M_nc (Theodorsen
//       non-circulatory plunge + pitch-rate terms, pivot at LE, a = -1)
const path = require('path'), fs = require('fs');
const SIM = '/home/rscl/sopdu-wing/sim';
const { evalPoint, setup } = require(path.join(SIM, 'sweep.js'));
const { M, GM, D, si, mA, lm } = setup();
const a = process.argv.slice(2).map(Number);
const [V, amp, f, alpha, th0, psi] = a.length === 6 ? a : [11, 35, 4, 6, 20, 60];
const cpShift = +(process.env.CP_SEP || 0);   // extra CP aft shift (fraction of chord) for separated flow, sensitivity
const d2r = Math.PI / 180, RHO = 1.225, om = 2 * Math.PI * f, nt = 144;
const W = 0.35 * 9.81;
const R = M.run(GM, { f, V, alpha0: alpha * d2r, phiAmp: amp * d2r, weight: W, mA, si, lineMass: lm,
  featherAmp: th0 * d2r, featherPhase: psi * d2r, nt });
const pt = evalPoint(M, GM, D, si, mA, lm, V, amp, f, alpha, th0, psi);
const Y0 = GM.geo.membraneY0 * 1e-3, XS = M.XS, n = XS.length, dx = (XS[1] - XS[0]) * 1e-3;
// chordwise centroid of the model's load shape (sqrt((1-xi)/xi), 60 nodes on xi 0.005..1, trapezoid)
const xi = M.linspace(0.005, 1, 60, true), sh = xi.map(v => Math.sqrt((1 - v + 1e-3) / v));
const xic = M.trapz(sh.map((s, i) => s * xi[i]), xi) / M.trapz(sh, xi);
// wing pitch inertia about the spar axis: membrane areal mass mA (incl. veins, rods, fabric) over Y0..c,
// + root rib (PETG-CF, ~1.4 g spread over 210 mm chord at X 40) ; spar/doubler about own axis ~0
let Iw = 0; for (let j = 0; j < n; j++) { const c = GM.chord(XS[j]) * 1e-3; Iw += mA * (c ** 3 - Y0 ** 3) / 3 * dx; }
const ribI = 1.4e-3 * (0.21 ** 2) / 3;           // uniform rod about its end
// rotating parts of the feather cartridge itself (added after CAD; ~4 g at r ~ 6 mm)
const cartI = +(process.env.CART_I || 4e-3 * 0.006 ** 2);
const Ipitch = Iw + ribI + cartI;
let Iam = 0; for (let j = 0; j < n; j++) { const b = GM.chord(XS[j]) * 5e-4; Iam += 9 / 8 * Math.PI * RHO * b ** 4 * dx; }
const out = { V, amp, f, alpha, th0, psi, xic, mA, Iw, Ipitch, Iam, t: [], th: [], thd: [], T: [], parts: { qs: [], inert: [], rate: [], nc: [], acc: [] }, P: [] };
for (let i = 0; i < nt; i++) {
  const tt = R.t[i];
  const thf = th0 * d2r * Math.cos(om * tt + psi * d2r), thd = -th0 * d2r * om * Math.sin(om * tt + psi * d2r), thdd = -th0 * d2r * om * om * Math.cos(om * tt + psi * d2r);
  const phidd = -amp * d2r * om * om * Math.cos(om * tt);
  let Mqs = 0, Min = 0, Mrate = 0, Mnc = 0;
  for (let j = 0; j < n; j++) {
    const c = GM.chord(XS[j]) * 1e-3, Lc = c - Y0, r = XS[j] * 1e-3, b = c / 2;
    const ae = R.AE[i][j], sep = Math.abs(ae) > 18 * d2r ? cpShift : 0;
    Mqs += R.NN[i][j] * (Y0 + (xic + sep) * Lc) * dx;                       // nose-down
    const aDown = -r * phidd; Min += mA * aDown * Lc * (Y0 + Lc / 2) * dx;   // nose-down (same sign convention as model)
    const w = -r * (-amp * d2r * om * Math.sin(om * tt)), q = 0.5 * RHO * (V * V + w * w);
    if (Math.abs(ae) <= 18 * d2r) Mrate += q * GM.CLA * (0.75 * c * thd / V) * c * 0.25 * c * dx;   // nose-down for nose-up rate
    // Theodorsen non-circ, nose-up: pi rho b^2 [ -b hdd - 1.5 V b thd ]  (thdd term in Iam)
    Mnc += Math.PI * RHO * b * b * (-b * aDown - 1.5 * V * b * thd) * dx;
  }
  const acc = (Ipitch + Iam) * thdd;
  const T = acc + Mqs + Min + Mrate - Mnc;
  out.t.push(tt); out.th.push(thf / d2r); out.thd.push(thd); out.T.push(T);
  out.parts.qs.push(Mqs); out.parts.inert.push(Min); out.parts.rate.push(Mrate); out.parts.nc.push(-Mnc); out.parts.acc.push(acc);
  out.P.push(T * thd);
}
const mx = v => Math.max(...v.map(Math.abs)), mean = v => v.reduce((s, x) => s + x, 0) / v.length;
out.summary = {
  point: pt, Tpeak_Nm: mx(out.T), Tmean_Nm: mean(out.T), Trms_Nm: Math.sqrt(mean(out.T.map(x => x * x))),
  parts_peak_Nm: Object.fromEntries(Object.entries(out.parts).map(([k, v]) => [k, mx(v)])),
  parts_mean_Nm: Object.fromEntries(Object.entries(out.parts).map(([k, v]) => [k, mean(v)])),
  omega_peak_rad_s: th0 * d2r * om, omega_peak_deg_s: th0 * om, sec_per_60_at_peak: 60 / (th0 * om),
  Pmech_peak_W: mx(out.P), Pmech_mean_W: mean(out.P), Pmech_mean_positive_W: mean(out.P.map(p => Math.max(p, 0))),
};
fs.writeFileSync(path.join(__dirname, process.env.OUT || 'feather_loads.json'), JSON.stringify(out));
console.log(JSON.stringify(out.summary, (k, v) => typeof v === 'number' ? +v.toPrecision(4) : v, 1));
