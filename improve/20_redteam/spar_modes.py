import numpy as np, scipy.linalg as la
E=120e9; rho=1550
X0,X1,XD=0.040,0.585,0.310   # clamp at socket end X 40 (rigid fitting inboard)
def I(od,id): return np.pi*(od**4-id**4)/64
def A(od,id): return np.pi*(od**2-id**2)/4
chordX=[40,120,180,250,315,380,450,520,590]; chordC=[210,212,210,204,194,178,156,128,96]
mA=0.3024; sleeve=0.00918
def EI(x): return E*(I(4e-3,2.5e-3)+(I(6e-3,4e-3) if x<=XD else 0))
def m(x): return rho*(A(4e-3,2.5e-3)+(A(6e-3,4e-3) if x<=XD else 0))+sleeve+(np.interp(x*1e3,chordX,chordC)-3.5)*1e-3*mA
def modes(kroot=None, ne=120, membrane=True):
    xs=np.linspace(X0,X1,ne+1); N=2*(ne+1); K=np.zeros((N,N)); Mm=np.zeros((N,N))
    for e in range(ne):
        L=xs[e+1]-xs[e]; xm=0.5*(xs[e]+xs[e+1]); ei=EI(xm); mm=m(xm) if membrane else m(xm)-(np.interp(xm*1e3,chordX,chordC)-3.5)*1e-3*mA
        k=ei/L**3*np.array([[12,6*L,-12,6*L],[6*L,4*L*L,-6*L,2*L*L],[-12,-6*L,12,-6*L],[6*L,2*L*L,-6*L,4*L*L]])
        mm_=mm*L/420*np.array([[156,22*L,54,-13*L],[22*L,4*L*L,13*L,-3*L*L],[54,13*L,156,-22*L],[-13*L,-3*L*L,-22*L,4*L*L]])
        idx=[2*e,2*e+1,2*e+2,2*e+3]; K[np.ix_(idx,idx)]+=k; Mm[np.ix_(idx,idx)]+=mm_
    if kroot is None: free=list(range(2,N))
    else:
        K[1,1]+=kroot; free=list(range(1,N))   # pinned at X40 with rotational spring
    w2=la.eigh(K[np.ix_(free,free)],Mm[np.ix_(free,free)],eigvals_only=True)
    return np.sqrt(w2[:3])/2/np.pi
print('total line mass half-wing (g):', round(1e3*np.trapezoid([m(x) for x in np.linspace(X0,X1,500)],np.linspace(X0,X1,500)),1))
print('clamped at X40, with membrane mass:', np.round(modes(),2))
print('clamped, spar only                :', np.round(modes(membrane=False),2))
# root fitting compliance: topopt max disp 0.76 mm at 3.1 N m (assume at socket end, lever 40 mm) -> k
for th_mm,lev in [(0.76,40),(0.76,16)]:
    k=3.1/(th_mm/lev); print(f'root spring k={k:.0f} N m/rad (0.76 mm at {lev} mm):', np.round(modes(kroot=k),2))
