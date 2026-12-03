const path='/home/rscl/sopdu-wing/sim/';
const {evalPoint, setup}=require(path+'sweep.js');
const {M,GM,D,si,mA,lm}=setup();
const pr=(tag,p)=>console.log(tag.padEnd(22),`V${p.V} ±${p.amp} f${p.f} a${p.alpha} | L/W ${p.LW.toFixed(2)} Tn ${p.T.toFixed(2)} Tles ${p.Tles.toFixed(2)} D ${p.drag.toFixed(2)} stall ${(p.stall*100).toFixed(0)}% P ${p.P.toFixed(0)}W rod ${p.rod.toFixed(0)} spar ${p.sRoot.toFixed(0)}/${p.sD.toFixed(0)} J ${p.J.toFixed(2)}`);
for (const [amp,f] of [[25,4],[30,3.5],[30,4],[30,4.5]]) for (const V of [6,7,8]) { let best=null; for(let a=0;a<=20;a+=0.5){const p=evalPoint(M,GM,D,si,mA,lm,V,amp,f,a); if(p.LW>=1 && p.rod<=700){ if(!best|| (p.T-p.drag)>(best.T-best.drag)) best=p; }} if(best) pr('mid stroke',best); else console.log(amp,f,V,'none'); }
