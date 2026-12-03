// node hispeed.js -> hispeed.json : does the v2 envelope open above the 12 m/s grid edge? (v2 static, rev C.2 as built)
const C = require('./common.js'), fs = require('fs'), E = C.setup(C.M2), out = [];
for (const V of [12, 13, 14, 15]) for (const amp of [10, 12.5, 15, 17.5, 20, 25, 30]) for (const f of [3, 3.5, 4, 4.5, 5]) for (const alpha of [3, 4, 5, 6, 7, 8])
  out.push(C.evalPoint(E, V, amp, f, alpha, 0, 90, { model: 'v2' }));
fs.writeFileSync(__dirname + '/hispeed.json', JSON.stringify(out));
const sf = p => p.stall === 0 && p.sep === 0, st = p => p.LW >= 1.05 && p.rod <= 700 && p.sRoot <= 300 && p.sD <= 300;
for (const V of [12, 13, 14, 15]) {
  const q = out.filter(p => p.V === V);
  const a = q.filter(p => sf(p) && st(p)), b = a.filter(p => p.Tles >= p.drag), c = a.filter(p => p.T >= p.drag);
  const best = b.sort((x, y) => x.P - y.P)[0] || q.filter(p => st(p) && p.Tles >= p.drag).sort((x, y) => x.stall - y.stall || x.P - y.P)[0];
  console.log(V, 'stallfree+LW+struct', a.length, '+T_LES>=D', b.length, '+T_normal>=D', c.length, 'best', best && JSON.stringify({ amp: best.amp, f: best.f, a: best.alpha, LW: +best.LW.toFixed(3), T: +best.T.toFixed(3), Tles: +best.Tles.toFixed(3), D: +best.drag.toFixed(3), stall: best.stall, sep: +best.sep.toFixed(2), P: +best.P.toFixed(1), rod: +best.rod.toFixed(0) }));
}
