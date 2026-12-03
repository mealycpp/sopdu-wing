// Root-fitting loads from the validated sim model (sim/model.js, read-only import).
// Re-implements model.run()'s inner loop (same equations) to also output, per phase:
//   Mh  : flapping hinge moment about the pivot X=0 (aero normal force + line-mass inertia), N*mm
//   V   : root shear (same loads), N
//   Fc  : centripetal (outboard) force of the line mass, N
//   Tq  : spar torque (pitch, about the spar axis) = sum of vein-root moments, N*mm
// plus an optional sharp-edged vertical gust Ug (m/s) added to the flapping-induced velocity.
// node loads.js > loads.json
const path = require('path'), fs = require('fs');
const SIM = '/home/rscl/sopdu-wing/sim';
const M = require(path.join(SIM, 'model.js'));
const D = JSON.parse(fs.readFileSync(path.join(SIM, 'build_data.json'), 'utf8'));
const GM = M.makeGeom(D.geo), n = M.XS.length, NB = 60;
const L = M.layout(D.roots, D.dOfRoot, D.tipModel, D.tipD);
const si = M.stationInputs({ d: L.d, pitch: L.pitch, gap: L.gap, finger: L.finger, cov: new Array(n).fill(1), Etpu: 26,
  fingers: D.fingers, fingerFrac: D.fingerFrac, clear: D.channelClear, wall: D.channelWall, fingerD: D.tipD });
const mA = (D.tpu_g + GM.m_fab + D.rod_g) * 1e-3 / (GM.A_mem * 1e-6);
const lm = M.lineMass(GM, mA, { sleeveLM: D.geo.sleeveLM, doublerX1: D.geo.doublerX1 });
const RHO = 1.225, W = 0.35 * 9.81;

function loads(V, ampDeg, f, alphaDeg, Ug = 0, fa = 0, fp = 90, nt = 144) {
  const om = 2 * Math.PI * f, A = ampDeg * Math.PI / 180, { chord, cs, shape, CN } = GM, Y0 = GM.geo.membraneY0;
  const dx = (M.XS[1] - M.XS[0]) * 1e-3;
  const unit = [];
  for (let j = 0; j < n; j++) {
    const x = M.XS[j], c = chord(x), Lv = (c - Y0) / cs, b = si.pitch[j] * cs;
    const wa = new Float64Array(NB), wi = new Float64Array(NB);
    for (let k = 0; k < NB; k++) { wa[k] = shape[k] * 1e-6 * b; wi[k] = 1e-6 * b; }
    const a = M.beam(si.EIa[j], Lv, wa), i = M.beam(si.EIa[j], Lv, wi);
    unit.push({ c, da: a.tip, di: i.tip, Ma: a.M0, Mi: i.M0 });
  }
  const out = { Mh: [], V: [], Fc: [], Tq: [], lift: [] };
  for (let it = 0; it < nt; it++) {
    const tt = it / nt / f;
    const phid = -A * om * Math.sin(om * tt), phidd = -A * om * om * Math.cos(om * tt), phi = A * Math.cos(om * tt);
    const a0 = alphaDeg * Math.PI / 180 + (fa ? fa * Math.PI / 180 * Math.cos(om * tt + fp * Math.PI / 180) : 0);
    let Mh = 0, Vs = 0, Fc = 0, Tq = 0, lift = 0;
    for (let j = 0; j < n; j++) {
      const r = M.XS[j] * 1e-3, u = unit[j], c = u.c;
      const w = -r * phid + Ug, q = 0.5 * RHO * (V * V + w * w), ag = a0 + Math.atan2(w, V);
      const aDown = -r * phidd, dpIn = mA * aDown;
      const fth = th => th - Math.atan2(u.da * q * CN(ag - th) + u.di * dpIn, c);
      const th = M.brentq(fth, -Math.PI / 2 + 1e-3, Math.PI / 2 - 1e-3);
      const cn = CN(ag - th), Nn = q * cn * c * 1e-3;
      const ql = Nn + lm[j] * aDown;                     // N/m (aero + inertia of spar/membrane line mass)
      Mh += ql * r * dx * 1e3; Vs += ql * dx; Fc += lm[j] * r * phid * phid * dx;
      lift += Nn * Math.cos(a0 - th) * Math.cos(phi) * dx;
      const pitchVein = (si.finger && si.finger[j]) ? 22 : si.pitch[j];
      Tq += (u.Ma * q * cn + u.Mi * dpIn) * (dx * 1e3) / pitchVein;   // N*mm
    }
    // inboard strip X 0..50 not in the model stations: spar/doubler/socket region -- add the
    // membrane-free spar line mass inertia (small) for completeness
    out.Mh.push(Mh); out.V.push(Vs); out.Fc.push(Fc); out.Tq.push(Tq); out.lift.push(lift);
  }
  const pk = a => Math.max(...a.map(Math.abs));
  const mean = a => a.reduce((s, v) => s + v, 0) / a.length;
  return { V, amp: ampDeg, f, alpha: alphaDeg, Ug, fa, fp,
    Mh_max: Math.max(...out.Mh), Mh_min: Math.min(...out.Mh), Mh_pk: pk(out.Mh),
    V_pk: pk(out.V), Fc_pk: pk(out.Fc), Tq_pk: pk(out.Tq), Tq_max: Math.max(...out.Tq), Tq_min: Math.min(...out.Tq),
    LW: 2 * mean(out.lift) / W,
    at_max: (i => ({ Mh: out.Mh[i], V: out.V[i], Fc: out.Fc[i], Tq: out.Tq[i] }))(out.Mh.indexOf(Math.max(...out.Mh))),
    at_min: (i => ({ Mh: out.Mh[i], V: out.V[i], Fc: out.Fc[i], Tq: out.Tq[i] }))(out.Mh.indexOf(Math.min(...out.Mh))), series: { Mh: out.Mh.filter((_, i) => i % 6 === 0).map(v => +v.toFixed(0)) } };
}

const cases = [
  ['cruise 12/±20/3.5/6', [12, 20, 3.5, 6]],
  ['cruise + gust +3 m/s', [12, 20, 3.5, 6, 3]],
  ['cruise + gust -3 m/s', [12, 20, 3.5, 6, -3]],
  ['cruise + gust +5 m/s', [12, 20, 3.5, 6, 5]],
  ['cruise + gust -5 m/s', [12, 20, 3.5, 6, -5]],
  ['cruise + gust +1.5 m/s (Ude 5, Kg 0.30)', [12, 20, 3.5, 6, 1.5]],
  ['cruise + gust -1.5 m/s (Ude 5, Kg 0.30)', [12, 20, 3.5, 6, -1.5]],
  ['climb 11/±35/4/6 (feather sweep rec. w/o feather)', [11, 35, 4, 6]],
  ['top-normal 12/±35/3.25/6', [12, 35, 3.25, 6]],
  ['old baseline 6/±30/4.5/14', [6, 30, 4.5, 14]],
  ['old 5 Hz 6/±30/5/14', [6, 30, 5, 14]],
  ['launch 8/±20/3.5/10', [8, 20, 3.5, 10]],
  ['launch 7/±20/4/12', [7, 20, 4, 12]],
  ['feather rec 11/±35/4/6 fa20 fp60', [11, 35, 4, 6, 0, 20, 60]],
  ['cruise + feather 20 deg fp60', [12, 20, 3.5, 6, 0, 20, 60]],
];
const res = {};
for (const [name, a] of cases) res[name] = loads(...a);
// max over the whole sweep envelope ±20 stroke, f <= 4, V 8..12, alpha 6..10 (what the controller allows at ±20)
let env = null;
for (let V = 8; V <= 12; V += 1) for (let f = 3; f <= 4.0001; f += 0.25) for (let al = 6; al <= 10; al += 2) {
  const r = loads(V, 20, f, al, 0, 0, 90, 72);
  if (!env || r.Mh_pk > env.Mh_pk) env = r;
}
res['envelope max at ±20 (V 8-12, f 3-4, inc 6-10)'] = env;
const meta = { mA, Iflap_note: 'lineMass from model.lineMass incl. sleeve + doubler', model: 'sim/model.js run() loop, nt 144' };
console.log(JSON.stringify({ meta, res }, null, 1));
