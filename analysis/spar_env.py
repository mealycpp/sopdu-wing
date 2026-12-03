import sys; sys.path.insert(0,'/home/rscl/sopdu-wing/analysis'); sys.argv=['x']
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()):
    import sanity as S
import numpy as np, wingspec as W
S.ALPHA0=np.radians(12.5)
xs_,EIr=S.EI_req_general(4.5,S.theta_target)
fE=lambda x: float(np.exp(np.interp(x,xs_,np.log(EIr))))
print('alpha0=12.5 EIreq (x,EI):',[(int(a),int(b)) for a,b in zip(xs_[::4],EIr[::4])], int(xs_[-1]),int(EIr[-1]))
for fh in (4.5,5.0):
    R=S.run(fh,fE); print(fh,'L/W %.2f'%(R['Lmean']/S.WEIGHT),'twist mid-down',np.round(np.degrees(R['TH'][len(R['t'])//4][[0,6,13,20,26]]),1))
# M(x) envelope with line loads
def envelope(fh,sleeve_scale=0.3,spar_lm=None):
    om=2*np.pi*fh; xs=np.linspace(60,580,27); r=xs*1e-3; dx=(xs[1]-xs[0])*1e-3
    mem=np.array([W.chord(x)-W.MEMBRANE_Y0 for x in xs])*1e-3*S.mA_kgm2
    m_line=spar_lm(xs)+S.A_sl*W.TPU_DENSITY*sleeve_scale+mem
    nt=72; t=np.linspace(0,1/fh,nt,endpoint=False); Menv=np.zeros(len(xs))
    for tt in t:
        phid=-S.PHI_AMP*om*np.sin(om*tt); phidd=-S.PHI_AMP*om**2*np.cos(om*tt); phi=S.PHI_AMP*np.cos(om*tt)
        q=np.zeros(len(xs))
        for j,x in enumerate(xs):
            wf=-r[j]*phid; qd=0.5*S.RHO_AIR*(S.V**2+wf**2); ag=S.ALPHA0+np.arctan2(wf,S.V)
            th,cn=S.twist_strip(x,fE(x),qd,S.mA_kgm2*(-r[j]*phidd),ag,W.VEIN_PITCH)
            q[j]=qd*cn*W.chord(x)*1e-3 + m_line[j]*(-r[j]*phidd)
        M=np.array([np.sum(q[k:]*(r[k:]-r[k]))*dx for k in range(len(xs))])
        Menv=np.maximum(Menv,np.abs(M))
    return xs,Menv
def Zt(od,idd): return np.pi*(od**4-idd**4)/(32*od)
lm4=lambda xs: np.full(len(xs),S.tube(4,2.5,1))   # g/mm == kg/m
for fh in (4.5,5.0):
    xs,M=envelope(fh,spar_lm=lm4)
    print(fh,'M env N.m @x:',[(int(a),round(b,2)) for a,b in zip(xs[::3],M[::3])])
    print('  sigma 4/2.5 MPa:',[(int(a),int(b*1e3/Zt(4,2.5))) for a,b in zip(xs[::3],M[::3])])
    print('  sigma 6/4 over 4/2.5 (6/2.5 eff) MPa:',[(int(a),int(b*1e3/Zt(6,2.5))) for a,b in zip(xs[::3],M[::3])])
