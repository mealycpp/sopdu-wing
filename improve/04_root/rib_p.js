// peak membrane pressure (aero q*cn + inertia) at the innermost station X=60 (rib tributary strip)
const path=require('path'),fs=require('fs'),SIM='/home/rscl/sopdu-wing/sim',M=require(path.join(SIM,'model.js'));
const D=JSON.parse(fs.readFileSync(path.join(SIM,'build_data.json'),'utf8')),GM=M.makeGeom(D.geo),n=M.XS.length;
const L=M.layout(D.roots,D.dOfRoot,D.tipModel,D.tipD);
const si=M.stationInputs({d:L.d,pitch:L.pitch,gap:L.gap,finger:L.finger,cov:new Array(n).fill(1),Etpu:26,fingers:D.fingers,fingerFrac:D.fingerFrac,clear:D.channelClear,wall:D.channelWall,fingerD:D.tipD});
const mA=(D.tpu_g+GM.m_fab+D.rod_g)*1e-3/(GM.A_mem*1e-6);
for(const [V,a,f,al] of [[12,20,3.5,6],[6,30,5,14]]){const R=M.run(GM,{f,V,alpha0:al*Math.PI/180,phiAmp:a*Math.PI/180,weight:3.43,mA,si});
console.log(V,a,f,al,'X60 aero',R.qcnPk[0].toFixed(1),'Pa inertia',R.dpPk[0].toFixed(1),'Pa');}
// gust: q with w=3 m/s at root ~ 0.5*1.225*(144+ (w_flap+3)^2), alpha_eff ~ 6+atan((wf+3)/12)
