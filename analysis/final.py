import sys; sys.path.insert(0,'/home/rscl/sopdu-wing/analysis')
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()):
    import sanity as S
import numpy as np, wingspec as W
import matplotlib.pyplot as plt
S.ALPHA0=np.radians(12.5)
xs_,EIr=S.EI_req_general(4.5,S.theta_target)
_,EIr5=S.EI_req_general(5.0,S.theta_target)
E_CF=120e3
rodEI=lambda d: E_CF*np.pi*d**4/64
def rods(ds):
    def f(x):
        for (p,(a,b)),d in zip(W.PANELS.items(),ds):
            if x<=b-W.OVERLAP/2 or p=='P4': return rodEI(d)
    return f
def sch(x):
    for xb,d in [(250,1.0),(400,0.9),(480,0.8),(540,0.7),(1e9,0.6)]:
        if x<xb: return rodEI(d)
cur=lambda x: S.EI_tpu(x,W.vein_height,W.vein_width)
cur60=lambda x: S.EI_tpu(x,W.vein_height,W.vein_width,E=60)
cur9=lambda x: S.EI_tpu(x,W.vein_height,W.vein_width,E=9.2)
cases={}
for name,f in [('current TPU E=26',cur),('current TPU E=60',cur60),('current TPU E=9.2 (Bambu)',cur9),
               ('CF rods 1.0/0.9/0.8/0.7/0.6',sch)]:
    for fh in (4.5,5.0):
        R=S.run(fh,f); th=np.degrees(R['TH'][len(R['t'])//4]); cases[(name,fh)]=(R['xs'],th,R['Lmean']/S.WEIGHT)
        print(f'{name:28s} {fh} Hz  L/W={R["Lmean"]/S.WEIGHT:5.2f}  twist@X=60,190,320,450,580:',np.round(th[::2],1), 'max %.1f'%th.max())
print('rod EI',{d:round(rodEI(d)) for d in (0.6,0.7,0.8,0.9,1.0,1.2)})
print('EIreq 4.5:',[(int(a),int(b)) for a,b in zip(xs_[::2],EIr[::2])])
# TPU-only required height at w=3
for x,e in [(60,EIr[0]),(320,np.interp(320,xs_,EIr)),(580,EIr[-1])]:
    for E in (26,60):
        print('TPU-only w=3mm x',x,'E',E,'h=%.1f'%((12*e/(E*3))**(1/3)), 'ratio need/current %.0f'%(e/ (E/26*cur(x))))
# loads at 75% span
for fh in (4.5,5.0):
    r=0.75*0.59; w=r*S.PHI_AMP*2*np.pi*fh; q=0.5*S.RHO_AIR*(S.V**2+w**2)
    ag=S.ALPHA0+np.arctan2(w,S.V); th=S.theta_target(r*1e3); cn=S.CN(ag-th)
    a=r*S.PHI_AMP*(2*np.pi*fh)**2
    print(fh,'75%%: w=%.2f m/s Ueff=%.2f q=%.1f Pa alpha_g=%.1f alpha_eff=%.1f CN=%.2f dp=%.0f Pa a_max=%.0f m/s2 p_inertia=%.1f Pa'%(w,np.hypot(w,S.V),q,np.degrees(ag),np.degrees(ag-th),cn,q*cn,a,S.mA_kgm2*a))
print('mA',S.mA_kgm2,'S',S.S,'WL',S.M_AUW/S.S,'CLreq',S.CL_req)
# recommended mass
cs=S.cs
def vv(h,w): return sum(w*h*(W.chord(x)-W.MEMBRANE_Y0)/cs for x in S.xv)*W.TPU_DENSITY
m_tpu_new=vv(0.8,2.0)
def rodmass(ds):
    m=0
    for x in S.xv:
        for (p,(a,b)),d in zip(W.PANELS.items(),ds):
            if x<=b-W.OVERLAP/2 or p=='P4':
                m+=S.RHO_CF*np.pi/4*d**2*(W.chord(x)-W.MEMBRANE_Y0-3)/cs; break
    return m
print('new TPU veins 2.0x0.8 g',round(m_tpu_new,2),'rods g',round(rodmass([1.0,1.0,0.8,0.7]),2),
      'doubler 6/4 X8-310 g',round(S.tube(6,4,302),2),'sleeve 30%',round(S.mass['spar sleeves (continuous D)']*0.3,2))
# plot
fig,ax=plt.subplots(1,2,figsize=(13,4.8))
sty={'current TPU E=26':('r','-'),'current TPU E=9.2 (Bambu)':('r',':'),'CF rods 1.0/0.9/0.8/0.7/0.6':('b','-')}
for (name,fh),(xs,th,lw) in cases.items():
    if name in sty and fh==4.5:
        c,ls=sty[name]; ax[0].plot(xs,th,color=c,ls=ls,lw=2,label=f'{name}, 4.5 Hz (L/W={lw:.2f})')
    if name=='CF rods 1.0/0.9/0.8/0.7/0.6' and fh==5.0:
        ax[0].plot(xs,th,'b--',lw=1.5,label=f'{name}, 5 Hz (L/W={lw:.2f})')
xx=np.linspace(40,590,60); ax[0].plot(xx,np.degrees([S.theta_target(x) for x in xx]),'k',lw=1,alpha=.6,label='target 3->20 deg')
ax[0].axhspan(15,25,color='g',alpha=.08)
for p,(a,b) in W.PANELS.items(): ax[0].axvline(a,color='gray',lw=.5); ax[0].text((a+b)/2,66,p,ha='center',fontsize=8)
ax[0].set_ylim(0,70); ax[0].set_xlabel('span station X [mm]'); ax[0].set_ylabel('nose-down twist at mid-downstroke [deg]')
ax[0].set_title('Passive twist, quasi-steady (V=6 m/s, root pitch 12.5 deg, +/-30 deg)',fontsize=10); ax[0].legend(fontsize=7.5); ax[0].grid(alpha=.3)
ax[1].semilogy(xs_,EIr,'k-',lw=2,label='required EI per vein, 4.5 Hz'); ax[1].semilogy(xs_,EIr5,'k--',label='required, 5 Hz')
ax[1].semilogy(xx,[cur(x) for x in xx],'r-',lw=2,label='current TPU vein, E=26 MPa')
ax[1].semilogy(xx,[cur60(x) for x in xx],'r--',label='current TPU vein, E=60 MPa')
ax[1].semilogy(xx,[sch(x) for x in xx],'b-',lw=2,label='CF rods 1.0/0.9/0.8/0.7/0.6 mm (E=120 GPa)')
ax[1].set_xlabel('span station X [mm]'); ax[1].set_ylabel('vein bending stiffness EI [N mm$^2$]')
ax[1].set_title('Chordwise vein stiffness at 22 mm pitch',fontsize=10); ax[1].legend(fontsize=7.5); ax[1].grid(alpha=.3,which='both')
plt.tight_layout(); plt.savefig('/home/rscl/sopdu-wing/out/twist_vs_span.png',dpi=140)
