const fs=require('fs'),path=require('path'); const SIM='/home/rscl/sopdu-wing/sim/';
const M=require('./model_rootspring.js'); const D=JSON.parse(fs.readFileSync(SIM+'build_data.json'));
const GM=M.makeGeom(D.geo), n=M.XS.length, L=M.layout(D.roots,D.dOfRoot,D.tipModel,D.tipD);
const si=M.stationInputs({d:L.d,pitch:L.pitch,gap:L.gap,finger:L.finger,cov:new Array(n).fill(1),Etpu:26,fingers:D.fingers,fingerFrac:D.fingerFrac,clear:D.channelClear,wall:D.channelWall,fingerD:D.tipD});
const mA=(D.tpu_g+GM.m_fab+D.rod_g)*1e-3/(GM.A_mem*1e-6), lm=M.lineMass(GM,mA,{sleeveLM:D.geo.sleeveLM,doublerX1:D.geo.doublerX1});
const W=0.35*9.81, Dg=V=>0.5*1.225*V*V*0.00882;
function ev(V,amp,f,a,k){const R=M.run(GM,{f,V,alpha0:a*Math.PI/180,phiAmp:amp*Math.PI/180,weight:W,mA,si,lineMass:lm,kRoot:k});
 let am=0; for(const ae of R.AE) for(let j=0;j<n;j++) if(M.XS[j]>=400) am=Math.max(am,Math.abs(ae[j])*180/Math.PI);
 const tw=R.TH[R.TH.length/4]; return {LW:R.LW,T:R.thrust,Tl:R.thrust+R.suction,D:Dg(V),tw:[0,13,26].map(j=>tw[j]*180/Math.PI),am};}
// P1/P2 (X<312.5) roots: kA ; P3/P4: kB
const cases=[['clamped (as modelled)',0,0],['P3/P4 900, P1/P2 3000',3000,900],['P3/P4 900, P1/P2 300',300,900],['P3/P4 900, P1/P2 100',100,900],['P3/P4 900, P1/P2 33',33,900]];
for (const op of [[12,20,3.5,6],[8,30,4,8],[7,30,4,9.5]]) { console.log('OP',op.join('/'));
 for (const [nm,kA,kB] of cases){ const k=kA? (x=>x<312.5?kA:kB):0; const r=ev(...op,k);
  console.log('  ',nm.padEnd(26),`L/W ${r.LW.toFixed(3)} Tn ${r.T.toFixed(2)} Tles ${r.Tl.toFixed(2)} D ${r.D.toFixed(2)} twist mid-down root/mid/tip ${r.tw.map(v=>v.toFixed(1)).join('/')} amax_out ${r.am.toFixed(1)}`);} }
