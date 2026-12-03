# extra checks: roll-wrapped 6/4 root tube, root plug option, overlap 30 mm; and stress-vs-X plot
import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import spar_study as S
cases=[c for c in S.L['cases'] if c['id'] in ('cruise','feather')]
P=S.E_PUL
ex=[S.Spar('T1 root tube roll-wrapped E65',[(8,310,6,4,65e3,'6/4 roll-wrapped'),(270,585,4,2.5,P,'4/2.5')]),
    S.Spar('T1 + 4/2.5 root plug X8-36',[(8,310,6,4,P,'6/4'),(270,585,4,2.5,P,'4/2.5'),(8,36,4,2.5,P,'4/2.5 plug (offcut)')]),
    S.Spar('T1 overlap 30',[(8,310,6,4,P,'6/4'),(280,585,4,2.5,P,'4/2.5')])]
out=[]
for sp in ex:
    R=S.evaluate(sp,cases); out.append(R)
    print(R['name'],'g %.2f f1 %.2f'%(R['mass_g'],R['f1']),{k:(round(v['cycle']['sig_max']),round(v['gust']['sig_max']),round(v['cycle']['tau_max']),round(v['cycle']['tip_mm']),round(v['gust']['tip_mm'])) for k,v in R['cases'].items()})
json.dump(out,open('extra.json','w'),indent=1)
res={r['name']:r for r in json.load(open('spar_study.json'))['results']}
fig,ax=plt.subplots(1,2,figsize=(12,4.2),sharey=True)
for a,cid,ttl in ((ax[0],'cruise','Cruise 12 m/s, ±20°, 3.5 Hz'),(ax[1],'feather','Feathering 11 m/s, ±35°, 4 Hz, θ0 20°')):
    for nm,col in (('A0 baseline','k'),('T1 6/4 + 4/2.5 telescoped','tab:blue'),('T2 6/4 + 4/3 telescoped','tab:orange'),('D1 doubler to X250','tab:green')):
        r=res[nm]['cases'][cid]
        a.plot(S.XC,r['cycle']['sig_x'],color=col,label=nm+' (cycle)')
        a.plot(S.XC,r['gust']['sig_x'],color=col,ls='--',lw=1)
    a.axhline(300,color='r',lw=1); a.text(560,305,'300 MPa',color='r',ha='right',fontsize=8)
    a.set_title(ttl+'  (solid: cycle, dashed: n=2.5)',fontsize=9); a.set_xlabel('span X [mm]'); a.grid(alpha=.3)
ax[0].set_ylabel('peak bending stress, harmonic DAF [MPa]'); ax[0].legend(fontsize=7)
plt.tight_layout(); plt.savefig('spar_stress.png',dpi=130)
