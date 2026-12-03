const path='/home/rscl/sopdu-wing/sim/';
const {evalPoint, setup}=require(path+'sweep.js');
const {M,GM,D,si,mA,lm}=setup();
const pr=(tag,p)=>console.log(tag.padEnd(34),`V${p.V} ±${p.amp} f${p.f} a${p.alpha} | L/W ${p.LW.toFixed(3)} Tn ${p.T.toFixed(3)} Tles ${p.Tles.toFixed(3)} D ${p.drag.toFixed(3)} stall ${(p.stall*100).toFixed(0)}% amax ${p.aMax.toFixed(1)} P ${p.P.toFixed(1)}W rod ${p.rod.toFixed(0)} spar ${p.sRoot.toFixed(0)}/${p.sD.toFixed(0)} J ${p.J.toFixed(2)}  eta_req ${((p.drag-p.T)/(p.Tles-p.T)).toFixed(2)}`);
console.log('S',GM.S,'mA',mA);
pr('cruise rec',evalPoint(M,GM,D,si,mA,lm,12,20,3.5,6));
// trimmed: find alpha giving L/W=1 at 12 m/s
for (const V of [12,11,10]) { let lo=-6,hi=6; for(let i=0;i<40;i++){const m=(lo+hi)/2; const p=evalPoint(M,GM,D,si,mA,lm,V,20,3.5,m); if(p.LW>1) hi=m; else lo=m;} pr(`trimmed L=W V${V}`,evalPoint(M,GM,D,si,mA,lm,V,20,3.5,hi)); }
// launch with cruise mechanism (±20, 3.5 Hz) at hand-launch speeds, best over alpha
for (const V of [5,6,7,8,9,10]) { let best=null; for(let a=0;a<=20;a+=0.5){const p=evalPoint(M,GM,D,si,mA,lm,V,20,3.5,a); if(p.LW>=1){ if(!best|| (p.Tles-p.drag)>(best.Tles-best.drag)) best=p; }} if(best) pr(`launch ±20/3.5 best T, L>=W`,best); else console.log('V',V,'no L>=W'); }
for (const V of [6,7,8]) { let best=null; for(const amp of [30,35]) for (const f of [4,4.5,5]) for(let a=0;a<=20;a+=0.5){const p=evalPoint(M,GM,D,si,mA,lm,V,amp,f,a); if(p.LW>=1){ if(!best|| (p.Tles-p.drag)>(best.Tles-best.drag)) best=p; }} pr(`launch big stroke best`,best); }
