// Hinge-moment time histories at the rev D operating points -> ../drive/hinge_torque.json (format of improve/07_drive)
const fs = require('fs'), path = require('path');
const C = require('./vcommon.js'), E = C.setup();
const PTS = JSON.parse(fs.readFileSync(path.join(__dirname, 'points_def.json'), 'utf8'));
const out = { model: 'v2 + washout (vehicle/sim/model_v2wo.js)', points: {} };
for (const [k, p] of Object.entries(PTS)) {
  const r = C.evalPoint(E, p.V, p.amp, p.f, p.alpha, p.wo || 0, p.fa || 0, p.fp || 90, { full: true, nt: 360 });
  const om = 2 * Math.PI * p.f, A = p.amp * Math.PI / 180;
  const Minert = r.t.map(t => r.Iflap * (-A * om * om * Math.cos(om * t)));
  out.points[k] = { ...p, t: r.t, Maero: r.Mh.map((m, i) => m - Minert[i]), Minert, Paero2: r.Paero, Pin2_norecov: r.Pin,
    L: r.L, T: r.T, Tles: r.Tles, sep: r.sep, Mpk: r.Mpk, rod: r.rod, sRoot: r.sRoot, P: r.P };
  console.log(k, JSON.stringify({ L: r.L.toFixed(3), Tles: r.Tles.toFixed(3), sep: r.sep.toFixed(3), Mpk: r.Mpk.toFixed(3), P: r.P.toFixed(2) }));
}
fs.writeFileSync(path.join(__dirname, '..', 'drive', 'hinge_torque.json'), JSON.stringify(out));
