// node sim/validate_run.js in.json  -> runs the JS model on the cases in in.json, prints JSON
const M = require('./model.js');
const inp = JSON.parse(require('fs').readFileSync(process.argv[2], 'utf8'));
const GM = M.makeGeom(inp.geo);
const out = { geom: { A_mem: GM.A_mem, m_fab: GM.m_fab, S: GM.S }, cases: {}, ei_check: {} };
for (const [name, c] of Object.entries(inp.cases)) {
  const n = M.XS.length;
  const si = { EIa: Float64Array.from(c.EI), EIb: Float64Array.from(c.EI), d: Float64Array.from(c.d),
    pitch: new Float64Array(n).fill(22), cov: new Float64Array(n).fill(1) };
  const R = M.run(GM, { f: c.f, V: c.V, alpha0: c.alpha_deg * Math.PI / 180, phiAmp: Math.PI / 6, weight: 0.35 * 9.81, mA: c.mA, si });
  const th = Array.from(R.TH[R.t.length / 4]).map(v => v * 180 / Math.PI);
  out.cases[name] = { twist_root: th[0], twist_mid: th[13], twist_tip: th[26], twist_max: Math.max(...th), L_W: R.LW };
}
// EI derived by the page's stationInputs() from per-station rod diameters (rev C snapshot)
for (const [name, c] of Object.entries(inp.ei_cases || {})) {
  const n = M.XS.length;
  const si = M.stationInputs({ d: c.d, pitch: new Array(n).fill(22), cov: new Array(n).fill(1), Etpu: c.Etpu, tpuInEI: c.tpu });
  out.ei_check[name] = Array.from(si.EIa);
}
// rev C.1 cases: the page's own derivation from the current rods json (layout + finger ratio)
out.c1 = {};
for (const [name, c] of Object.entries(inp.c1_cases || {})) {
  const D = inp.data, n = M.XS.length;
  let st;
  if (c.kind === 'current') {
    const L = M.layout(D.roots, D.dOfRoot, D.tipModel, D.tipD);
    st = { d: L.d, pitch: L.pitch, gap: L.gap, finger: L.finger, cov: new Array(n).fill(1), Etpu: c.E, fingers: D.fingers, fingerFrac: D.fingerFrac, clear: D.channelClear, wall: D.channelWall, fingerD: D.tipD };
  } else {
    st = { d: c.d, pitch: new Array(n).fill(22), cov: new Array(n).fill(1), Etpu: c.E };
  }
  const si = M.stationInputs(st);
  if (c.kind !== 'current') for (let j = 0; j < n; j++) si.EIa[j] = si.EIb[j] = M.rodEI(c.d[j]) + c.E * M.section(1.0, D.channelClear, D.channelWall).Ibox;  // revC_twist.py: EI_rod + E*I_BOX
  const mA = (D.tpu_g + GM.m_fab + D.rod_g) * 1e-3 / (GM.A_mem * 1e-6);
  const R = M.run(GM, { f: c.f, V: 6, alpha0: c.alpha_deg * Math.PI / 180, phiAmp: Math.PI / 6, weight: 0.35 * 9.81, mA, si, nt: 48, lo: -1.56, hi: 1.56 });
  const th = Array.from(R.TH[R.t.length / 4]).map(v => v * 180 / Math.PI);
  out.c1[name] = { twist_root: th[0], twist_mid: th[13], twist_tip: th[26], L_W: R.LW, mA, fr: si.fingerRatio ? si.fingerRatio.mean : null };
}
// rev D: the page's derivation from the current parts (gull layout, kRoot from build data)
out.d = {};
for (const [name, c] of Object.entries(inp.d_cases || {})) {
  const D = inp.data, n = M.XS.length, GD = M.makeGeom(D.geo);
  const L = M.layout(D.roots, D.dOfRoot, D.tipModel, D.tipD);
  const si = M.stationInputs({ d: L.d, pitch: L.pitch, gap: L.gap, finger: L.finger, cov: new Array(n).fill(1), Etpu: 26, clear: D.channelClear, wall: D.channelWall });
  const K = D.rootK, kRoot = c.roots === 'clamped' ? 0 : (x => (x < K.split ? K[c.roots][0] : K[c.roots][1]));
  const mA = (D.tpu_g + GD.m_fab + D.rod_g) * 1e-3 / (GD.A_mem * 1e-6);
  const R = M.run(GD, { f: c.f, V: c.V, alpha0: c.alpha * Math.PI / 180, phiAmp: c.amp * Math.PI / 180, weight: 0.35 * 9.81, mA, si, nt: 48, lo: -1.56, hi: 1.56, kRoot });
  const th = Array.from(R.TH[R.t.length / 4]).map(v => v * 180 / Math.PI);
  out.d[name] = { twist_root: th[0], twist_mid: th[13], twist_tip: th[26], L_W: R.LW, mA };
}
console.log(JSON.stringify(out));
