// node key_cases.js -> key_cases.json : presets x aero variants (v1, v2 static, v2 + dynamic lag, v2 sensitivities)
const fs = require('fs'), path = require('path');
const C = require('./common.js');
const VARIANTS = {
  v1: undefined,
  v2: { model: 'v2' },
  v2_dyn: { model: 'v2', dyn: true },
  'v2 a1=12': { model: 'v2', a1: 12 },
  'v2 a1=18': { model: 'v2', a1: 18 },
  'v2 S2=3 (sharp stall)': { model: 'v2', S2: 3 },
  'v2 S2=9 (soft stall)': { model: 'v2', S2: 9 },
  'v2 CD90=1.98 (2-D plate)': { model: 'v2', cd90: 1.98 },
  'v2 eta_s=1.0': { model: 'v2', etaS: 1.0 },
  'v2 eta_s=0.85': { model: 'v2', etaS: 0.85 },
  'v2 + cross-flow in attached': { model: 'v2', crossflow: true },
  'v2_dyn Tf=6': { model: 'v2', dyn: true, Tf: 6 },
};
const PRESETS = { revC: 'old point / rev C as built (6 m/s, ±30, 4.5 Hz, 14°)', cruise: 'recommended cruise (12, ±20, 3.5, 6°)', cruiseF: 'feathering point (11, ±35, 4, 6°, θ0 20 ψ 60)', all1: 'preset all 1.0 mm (6, ±30, 4.5, 14°)', anal: 'preset rev B analysis optimum (6, ±30, 4.5, 12.5°)' };
const out = [];
for (const [k, label] of Object.entries(PRESETS)) {
  const E = C.presetInputs(C.M2, k), S = E.S;
  for (const [vn, aero] of Object.entries(VARIANTS)) {
    const r = C.evalPoint(E, S.V, S.amp, S.f, S.alpha, S.fa, S.fp, aero, S.mass / 1000);
    out.push(Object.assign({ preset: k, label, variant: vn, mA: E.mA }, r));
  }
}
fs.writeFileSync(path.join(__dirname, 'key_cases.json'), JSON.stringify(out, null, 1));
const f = (x, d = 3) => x == null || Number.isNaN(x) ? '–' : x.toFixed(d);
let md = '| case | model | L/W | T normal N | T +LES N | suction N | drag N | stall18 % | sep % | outer f̄ | max α_eff ° | P W | rod MPa | twist 60/320/580 ° |\n|---|---|---|---|---|---|---|---|---|---|---|---|---|---|\n';
for (const r of out) md += `| ${r.preset} | ${r.variant} | ${f(r.LW)} | ${f(r.T)} | ${f(r.Tles)} | ${f(r.S)} | ${f(r.drag)} | ${f(100 * r.stall, 0)} | ${Number.isNaN(r.sep) ? '–' : f(100 * r.sep, 0)} | ${f(r.fOut, 2)} | ${f(r.aMax, 1)} | ${f(r.P, 1)} | ${f(r.rod, 0)} | ${r.tw.map(v => v.toFixed(1)).join(' / ')} |\n`;
fs.writeFileSync(path.join(__dirname, 'key_cases.md'), md);
console.log(md);
