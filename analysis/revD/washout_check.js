// D4 check: rev D gull wing, model v2, washout 0 / 10 deg (linear from collar 1 to the tip, and 05's 'hand' shape),
// AUW 350 g. For each (V, amp, f) the incidence 2..16 deg giving L/W >= 1.05 with the least outer stall (>18 deg).
// node analysis/revD/washout_check.js -> analysis/revD/washout_check.json
const E = require('/home/rscl/sopdu-wing/sim/revd_eval.js'), fs = require('fs');
const out = [];
for (const [wo, sh] of [[0, 'linear'], [10, 'linear'], [10, 'hand']]) {
  const c = E.setup({ aero: 'v2', washout: wo, washoutShape: sh });
  for (const V of [8, 10, 12]) for (const amp of [20, 25, 30]) for (const f of [3.5, 4.0, 4.5]) {
    let best = null;
    for (let a = 2; a <= 16.001; a += 1) {
      const r = E.evalPoint(c, { V, amp, f, alpha: a, nt: 48 });
      if (r.LW >= 1.05 && (!best || r.stall18 < best.stall18 - 1e-9 || (Math.abs(r.stall18 - best.stall18) < 1e-9 && r.P < best.P))) best = r;
    }
    if (best) out.push({ wo, shape: sh, V, amp, f, alpha: best.alpha, LW: +best.LW.toFixed(3), T: +best.T.toFixed(3), Tles: +best.Tles.toFixed(3), drag: +best.drag.toFixed(3),
      stall18: +best.stall18.toFixed(3), aMax: +best.aMax.toFixed(1), P: +best.P.toFixed(1), rod: Math.round(best.rod), tw: best.twistMidDown.map(v => +v.toFixed(1)) });
  }
}
fs.writeFileSync('/home/rscl/sopdu-wing/analysis/revD/washout_check.json', JSON.stringify(out, null, 1));
for (const wo of ['0linear', '10linear', '10hand']) {
  const s = out.filter(r => r.wo + r.shape === wo);
  const sf = s.filter(r => r.stall18 === 0), ok = s.filter(r => r.Tles >= r.drag);
  const best = s.slice().sort((a, b) => a.stall18 - b.stall18 || (b.Tles - b.drag) - (a.Tles - a.drag))[0];
  console.log(`washout ${wo}: ${s.length} (V,amp,f) points reach L/W>=1.05; stall-free ${sf.length}; Tles>=drag ${ok.length}; stall-free & Tles>=drag ${s.filter(r => r.stall18 === 0 && r.Tles >= r.drag).length}`);
  console.log('   least stall:', JSON.stringify(best));
  for (const r of s.filter(r => r.stall18 === 0 && r.Tles >= r.drag).slice(0, 4)) console.log('   ', JSON.stringify(r));
}
