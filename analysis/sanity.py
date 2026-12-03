import sys, json; sys.path.insert(0,'/home/rscl/sopdu-wing')
import numpy as np, wingspec as W
from scipy.optimize import brentq
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

RHO_CF=1.55e-3; RHO_AIR=1.225; g=9.81
M_AUW=0.350; WEIGHT=M_AUW*g
V=6.0; ALPHA0=np.radians(6.0)   # cruise speed, root/body pitch
PHI_AMP=np.radians(30.0)
E_TPU=26.0  # MPa nominal (sensitivity below)
X=np.linspace(40,590,111); dX=X[1]-X[0]
C=np.array([W.chord(x) for x in X]); LM=C-W.MEMBRANE_Y0          # membrane chord
out={}
# ---------------- 1. MASS ----------------
def tube(od,idd,L): return RHO_CF*np.pi/4*(od**2-idd**2)*L
m_spar=tube(W.SPAR_OD,W.SPAR_ID,W.SPAR_X1-W.SPAR_X0)
A_mem=np.trapezoid(LM,X)                     # mm^2 (ignores 4 slots ~ 5x4x120)
A_mem-= 4*4*120
m_fab=A_mem*1e-6*W.FABRIC_GSM
cs=np.cos(np.radians(W.VEIN_SWEEP_DEG))
xv=np.arange(40+W.VEIN_PITCH/2,590,W.VEIN_PITCH)
def vein_vol(hf=W.vein_height,wf=W.vein_width):
    return sum(wf(x)*hf(x)*(W.chord(x)-W.MEMBRANE_Y0)/cs for x in xv)
m_vein=vein_vol()*W.TPU_DENSITY
ycv=np.arange(W.CROSS_VEIN_EVERY,215,W.CROSS_VEIN_EVERY)
m_cross=sum(np.sum((C>y))*dX for y in ycv)*0.8*0.4*W.TPU_DENSITY
rim_len=np.sum(np.hypot(dX,np.diff(C,prepend=C[0])))+sum(2*(W.chord(a)+W.chord(b))/2 for a,b in W.PANELS.values())
m_rim=rim_len*W.RIM_WIDTH*W.RIM_HEIGHT*W.TPU_DENSITY
ro=W.SLEEVE_BORE/2+W.SLEEVE_WALL; ri=W.SLEEVE_BORE/2
A_sl=np.pi*(ro**2-ri**2)+ (2*ro*ro - np.pi*ro**2/2)  # ring + D-flat fill under lower half
L_sl=W.SPAR_X1-40
m_sleeve=A_sl*L_sl*W.TPU_DENSITY
sf=W.SOLAR_FRAME; m_solar=2*((sf['x1']-sf['x0'])+(sf['y1']-sf['y0']))*sf['rim']*sf['height']*W.TPU_DENSITY
m_glue=1.0
m_root=4.0*1.3e-3*1000/1.3  # placeholder overwritten below
# root fitting: PA6-CF block ~ 40x30x10 mm envelope at ~35% solid
m_root=40*30*10*0.35*1.25e-3
mass={'spar 4/2.5 CF (577 mm)':m_spar,'fabric 31 g/m2':m_fab,'primary veins (TPU)':m_vein,
 'cross-veins':m_cross,'rims/panel edges':m_rim,'spar sleeves (continuous D)':m_sleeve,
 'solar frame':m_solar,'adhesive/tape/overlaps':m_glue}
m_wing=sum(mass.values()); out['mass']=mass; out['m_wing']=m_wing; out['m_root']=m_root
out['A_mem_mm2']=A_mem; out['n_veins']=len(xv)
# areal mass of membrane panel (fabric+veins+cross+rim) for inertial loading
mA = (m_fab+m_vein+m_cross+m_rim)/A_mem*1e3   # g/m^2 -> kg/m^2 *1e-3 ... keep g/m^2 *1e6/1e3
mA_kgm2=(m_fab+m_vein+m_cross+m_rim)*1e-3/(A_mem*1e-6)
out['mA_kgm2']=mA_kgm2
# ---------------- 2. AERO ----------------
S_half=np.trapezoid(C,X)*1e-6 + 0.040*0.210     # + root 0..40 mm
S=2*S_half; out['S']=S; out['WL']=M_AUW/S
CL_req=WEIGHT/(0.5*RHO_AIR*V**2*S); out['CL_req']=CL_req
CLA=2*np.pi*6.7/(6.7+2)   # finite-AR lift slope, AR~6.7
def CN(a): return CLA*np.sin(a)*np.cos(a)**2 + 2.0*np.sin(a)*np.abs(np.sin(a))
# chordwise loading shape on membrane (flat-plate sqrt((1-x)/x), clipped) -> normalized
def beam_tip_defl(EI, L, w):  # w: load N/mm at n stations along L (cantilever), return tip deflection
    n=len(w); s=np.linspace(0,L,n); ds=s[1]-s[0]
    V_=np.cumsum(w[::-1])[::-1]*ds; M=np.cumsum(V_[::-1])[::-1]*ds   # shear, moment
    kap=M/EI; th=np.cumsum(kap)*ds; return np.sum(th)*ds
xi=np.linspace(0.005,1,60)
shape=np.sqrt((1-xi+1e-3)/xi); shape/=np.trapezoid(shape,xi)   # mean 1

def twist_strip(x, EI_v, dp_aero_unit, dp_in, alpha_g, pitch_v):
    """solve theta: TE deflection under aero(alpha_g-theta)+inertia -> theta. returns theta, CN"""
    c=W.chord(x); L=(c-W.MEMBRANE_Y0)/cs
    # load per unit vein length from strip width pitch_v*cs (perp to vein)
    b=pitch_v*cs
    # unit-load deflection (1 Pa = 1e-6 N/mm^2)
    d_aero=beam_tip_defl(EI_v, L, shape*1e-6*b)
    d_in=beam_tip_defl(EI_v, L, np.ones_like(xi)*1e-6*b)
    def f(th):
        d=d_aero*dp_aero_unit*CN(alpha_g-th)+d_in*dp_in
        return th-np.arctan2(d, c)
    lo,hi=-np.pi/2+1e-3,np.pi/2-1e-3
    th=brentq(f,lo,hi)
    return th, CN(alpha_g-th)

def EI_tpu(x,hf,wf,E=E_TPU): return E*wf(x)*hf(x)**3/12   # N mm^2

def run(f_hz, EIfun, pitch_v=W.VEIN_PITCH, nt=72):
    om=2*np.pi*f_hz; t=np.linspace(0,1/f_hz,nt,endpoint=False)
    xs=np.linspace(60,580,27); r=xs*1e-3
    TH=np.zeros((nt,len(xs))); Lz=np.zeros(nt); Mroot_aero=np.zeros(nt)
    for i,tt in enumerate(t):
        phi=PHI_AMP*np.cos(om*tt)                # start top of stroke; downstroke first half
        phid=-PHI_AMP*om*np.sin(om*tt)           # negative = going down
        phidd=-PHI_AMP*om**2*np.cos(om*tt)
        lift=0; mr=0
        for j,x in enumerate(xs):
            w_flap=-r[j]*phid                     # downward plunge vel (+ on downstroke)
            Ueff2=V**2+w_flap**2; q=0.5*RHO_AIR*Ueff2
            alpha_g=ALPHA0+np.arctan2(w_flap,V)
            # inertial pressure on membrane (+ = pushes TE up): membrane lags when wing accel downward
            a_down=-r[j]*phidd
            dp_in=mA_kgm2*a_down
            th,cn=twist_strip(x,EIfun(x),q,dp_in,alpha_g,pitch_v)
            TH[i,j]=th
            Nn=q*cn*W.chord(x)*1e-3              # N/m normal force
            # vertical component: plate normal tilted by pitch (alpha0-th) and dihedral phi
            Fz=Nn*np.cos(ALPHA0-th)*np.cos(phi)
            dx=(xs[1]-xs[0])*1e-3
            lift+=Fz*dx; mr+=Nn*dx*r[j]
        Lz[i]=lift; Mroot_aero[i]=mr
    return dict(t=t,xs=xs,TH=TH,Lz=Lz,Lmean=2*Lz.mean(),Mroot_aero=Mroot_aero)

res={}
cur=lambda x: EI_tpu(x,W.vein_height,W.vein_width)
for fh in (4.0,4.5,5.0):
    res[('cur',fh)]=run(fh,cur)
# Rigid reference (no twist)
res[('rigid',4.5)]=run(4.5,lambda x:1e12)
# Required EI for target twist: target at mid-downstroke theta_t(x)=3->20 deg (linear in x)
def theta_target(x): return np.radians(3+17*np.clip((x-40)/550,0,1))
def EI_required(fh,pitch_v=W.VEIN_PITCH):
    om=2*np.pi*fh; xs=np.linspace(60,580,27); req=[]
    for x in xs:
        r=x*1e-3; w=r*PHI_AMP*om; q=0.5*RHO_AIR*(V**2+w**2); ag=ALPHA0+np.arctan2(w,V)
        th=theta_target(x); c=W.chord(x); L=(c-W.MEMBRANE_Y0)/cs; b=pitch_v*cs
        d_need=c*np.tan(th); d_unit=beam_tip_defl(1.0,L,shape*1e-6*b)*q*CN(ag-th)
        req.append(d_unit/d_need)
    return xs,np.array(req)
xs_r,EIreq=EI_required(4.5); _,EIreq5=EI_required(5.0); _,EIreq4=EI_required(4.0)
out['EIreq_4.5']=dict(zip(map(float,xs_r),map(float,EIreq)))
# designed EI curve: fit power law between root and tip and re-run
def EI_design(x,xs=xs_r,EIr=EIreq): return float(np.exp(np.interp(x,xs,np.log(EIr))))
res[('design',4.5)]=run(4.5,EI_design)
res[('design',5.0)]=run(5.0,EI_design)
res[('design',4.0)]=run(4.0,EI_design)
np.save('/home/rscl/sopdu-wing/analysis/res.npy',{str(k):v for k,v in res.items()},allow_pickle=True)

def mid_down(R):  # phase of peak downstroke = t = T/4
    i=len(R['t'])//4; return R['xs'],np.degrees(R['TH'][i])
for k,R in res.items():
    xs,th=mid_down(R); print(k,'Lmean/W=%.2f'%(R['Lmean']/WEIGHT),'twist mid-down root/mid/tip',th[0].round(1),th[13].round(1),th[-1].round(1))
print('mass',{k:round(v,2) for k,v in mass.items()},'total',round(m_wing,1),'root',round(m_root,1))
print('A_mem',A_mem,'nveins',len(xv),'mA',mA_kgm2,'S',S,'WL kg/m2',M_AUW/S,'CLreq',CL_req)
print('EIreq 4.5Hz',np.round(EIreq[[0,6,13,20,26]],0))
print('EIreq 5Hz',np.round(EIreq5[[0,6,13,20,26]],0),'4Hz',np.round(EIreq4[[0,6,13,20,26]],0))
for x in (40,315,590): print('cur EI',x,round(cur(x),2))

# plot
fig,ax=plt.subplots(1,2,figsize=(12,4.6))
for k,ls,lab in [(('cur',4.5),'-','current TPU veins (E=26 MPa)'),(('design',4.5),'-','required-EI veins (design)'),(('design',5.0),'--','design @5 Hz'),(('design',4.0),':','design @4 Hz')]:
    xs,th=mid_down(res[k]); ax[0].plot(xs,th,ls,lw=2,label=lab+' %.1f Hz'%k[1] if 'cur' in k[0] else lab)
xx=np.linspace(40,590,50); ax[0].plot(xx,np.degrees([theta_target(x) for x in xx]),'k',lw=1,alpha=.5,label='target 3->20 deg')
ax[0].axhspan(15,25,color='g',alpha=.08); ax[0].set_xlabel('span station X [mm]'); ax[0].set_ylabel('nose-down twist at mid-downstroke [deg]')
ax[0].set_title('Passive twist vs span (quasi-steady, V=6 m/s)'); ax[0].legend(fontsize=8); ax[0].grid(alpha=.3)
ax[1].semilogy(xs_r,EIreq,'b-',lw=2,label='required EI per vein @4.5 Hz')
ax[1].semilogy(xs_r,EIreq5,'b--',label='@5 Hz'); 
ax[1].semilogy(xx,[cur(x) for x in xx],'r-',lw=2,label='current TPU vein, E=26 MPa')
ax[1].semilogy(xx,[cur(x)*60/26 for x in xx],'r:',label='current TPU, E=60 MPa')
for d,col in [(1.0,'g'),(0.8,'c'),(0.6,'m')]:
    ax[1].axhline(120e3*np.pi*d**4/64,color=col,ls='-.',lw=1,label=f'CF rod d={d} mm (E=120 GPa)')
ax[1].set_xlabel('span station X [mm]'); ax[1].set_ylabel('vein bending stiffness EI [N mm$^2$]'); ax[1].legend(fontsize=7); ax[1].grid(alpha=.3,which='both')
ax[1].set_title('Vein stiffness: required vs available (22 mm pitch)')
plt.tight_layout(); plt.savefig('/home/rscl/sopdu-wing/out/twist_vs_span.png',dpi=140)

# ---------------- 4. SPAR ----------------
# mass per length along spar (kg/m): spar + sleeve + strip of membrane
xs_s=np.linspace(40,590,111); ds=(xs_s[1]-xs_s[0])*1e-3
def spar_check(od,idd,E=120e9,sleeve_scale=1.0):
    mp=(tube(od,idd,1)*1e-3*1e3)  # g/mm -> kg/m: g/mm *1e-3 kg/g *1e3 mm/m
    mp_sl=A_sl*W.TPU_DENSITY*sleeve_scale  # kg/m same conversion
    mem=np.array([W.chord(x)-W.MEMBRANE_Y0 for x in xs_s])*1e-3*mA_kgm2   # kg/m
    m_line=mp+mp_sl+mem
    I=np.pi*(od**4-idd**4)/64*1e-12; Z=np.pi*(od**4-idd**4)/(32*od)*1e-9
    r=xs_s*1e-3; out_={}
    for fh in (4.0,4.5,5.0):
        om=2*np.pi*fh; R=res[('design',fh)]; t=R['t']
        Mmax=0
        for i,tt in enumerate(t):
            phidd=-PHI_AMP*om**2*np.cos(om*tt)
            q_in=-m_line*r*phidd           # N/m (sign: same as aero when accelerating down)
            # aero line load: scale design run's normal force distribution to this phase
            # (recompute from run: use Mroot_aero ratio with triangular-ish distribution)
            Ma=R['Mroot_aero'][i]
            Mi=np.sum(q_in*(r-0.040))*ds
            Mmax=max(Mmax,abs(Ma+Mi))
        # first bending mode (Rayleigh, cantilever from x=40) with mean line mass
        L=0.550; mbar=m_line.mean(); f1=(1.875**2/(2*np.pi))*np.sqrt(E*I/(mbar*L**4))
        amp=1/abs(1-(fh/f1)**2)
        # static tip deflection under peak inertial load (triangular approx) * amplification
        q0=m_line[-1]*0.59*PHI_AMP*om**2
        dtip=11*q0*L**4/(120*E*I)
        out_[fh]=dict(Mmax=Mmax,sig=Mmax/Z/1e6,sig_dyn=Mmax/Z/1e6*amp,f1=f1,amp=amp,dtip_mm=dtip*1e3*amp)
    return out_, (mp*0.577*1e3)
for od,idd in [(4,2.5),(5,3),(6,4),(5,4)]:
    o,m=spar_check(od,idd); print('spar',od,idd,'mass g %.1f'%m,{k:{kk:round(vv,2) for kk,vv in v.items()} for k,v in o.items()})
o,m=spar_check(4,2.5,sleeve_scale=0.25); print('spar 4/2.5 clip sleeves',{k:{kk:round(vv,2) for kk,vv in v.items()} for k,v in o.items()})
o,m=spar_check(5,3,sleeve_scale=0.25); print('spar 5/3 clip sleeves',{k:{kk:round(vv,2) for kk,vv in v.items()} for k,v in o.items()})
o,m=spar_check(6,4,sleeve_scale=0.25); print('spar 6/4 clip sleeves',{k:{kk:round(vv,2) for kk,vv in v.items()} for k,v in o.items()})
for k,R in res.items():
    print(k,'peak root aero moment N m',round(R['Mroot_aero'].max(),3))

# ======== trim + aero-matched twist + spar envelope ========
print('\n==== TRIM / AERO-MATCHED ====')
A_EFF=np.radians(10.0)
def theta_matched(x,fh):
    om=2*np.pi*fh; w=x*1e-3*PHI_AMP*om; return max(np.radians(2), ALPHA0+np.arctan2(w,V)-A_EFF)
def EI_req_general(fh,thfun,pitch_v=W.VEIN_PITCH):
    om=2*np.pi*fh; xs=np.linspace(60,580,27); req=[]
    for x in xs:
        r=x*1e-3; w=r*PHI_AMP*om; q=0.5*RHO_AIR*(V**2+w**2); ag=ALPHA0+np.arctan2(w,V)
        th=thfun(x); c=W.chord(x); L=(c-W.MEMBRANE_Y0)/cs; b=pitch_v*cs
        req.append(beam_tip_defl(1.0,L,shape*1e-6*b)*q*CN(ag-th)/(c*np.tan(th)))
    return xs,np.array(req)
import builtins
summary={}
for a0 in (6,10,14):
    ALPHA0=np.radians(a0)
    for name,thf in [('A_3to20',theta_target),('B_matched',lambda x:theta_matched(x,4.5))]:
        xs_,EIr=EI_req_general(4.5,thf)
        fE=lambda x,xs_=xs_,EIr=EIr: float(np.exp(np.interp(x,xs_,np.log(EIr))))
        for fh in (4.5,5.0):
            R=run(fh,fE); xs,th=mid_down(R)
            summary[(a0,name,fh)]=dict(L_W=R['Lmean']/WEIGHT,th=(th[0],th[13],th[-1]),EI=(EIr[0],EIr[13],EIr[-1]),Mpk=R['Mroot_aero'].max(),R=R,EIr=EIr,xs=xs_)
            print(a0,name,fh,'L/W %.2f'%(R['Lmean']/WEIGHT),'twist',np.round(th[[0,13,26]],1),'EIreq',np.round(EIr[[0,13,26]]),'Maero_pk %.2f'%R['Mroot_aero'].max())
    Rr=run(4.5,lambda x:1e12); print(a0,'rigid L/W %.2f'%(Rr['Lmean']/WEIGHT))
    Rc=run(4.5,cur); print(a0,'current L/W %.2f'%(Rc['Lmean']/WEIGHT), np.round(np.degrees(Rc['TH'][len(Rc['t'])//4][[0,13,26]]),1))
import pickle; pickle.dump({str(k):{kk:vv for kk,vv in v.items() if kk!='R'} for k,v in summary.items()},open('summary.pkl','wb'))
