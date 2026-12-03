import numpy as np
W=0.35*9.81; S=0.21385; rho=1.225; b=1.26; AR=b**2/S; a=2*np.pi*AR/(AR+2); cbar=S/b
print(f'AR {AR:.2f}  CLa {a:.2f}/rad  W/S {W/S:.1f} N/m2  cbar {cbar*1e3:.0f} mm')
for V in [7,8,12]:
    CL=W/(0.5*rho*V*V*S); mu=2*(W/S)/(rho*cbar*a*9.81); Kg=0.88*mu/(5.3+mu)
    dn=rho*V*a*3.0*S/(2*W)*Kg
    print(f'V {V}: CL_req {CL:.2f}; gust 3 m/s dn {dn:.2f} (Kg {Kg:.2f}); Re {V*cbar/1.5e-5:.0f}')
for CLmax in [0.8,1.0]: print('glide stall speed CLmax',CLmax, round(np.sqrt(2*W/(rho*S*CLmax)),1),'m/s')
print('dive height 7->12 m/s (no drag):', round((144-49)/19.62,2),'m; 8->12:',round((144-64)/19.62,2))
# LE suction efficiency needed and Theodorsen
for tag,Tn,Tl,D in [('12/20/3.5/6',0.131,0.948,0.778),('12 trimmed',0.236,0.955,0.778)]:
    eta=(D-Tn)/(Tl-Tn); print(tag,'eta_req',round(eta,2),' with |C(k=0.18)|^2=0.59 ->',round(eta/0.59,2))
# body bounce from wing flapping (rigid-body, both wings in phase)
x=np.linspace(0.04,0.585,400); chordX=[40,120,180,250,315,380,450,520,590]; chordC=[210,212,210,204,194,178,156,128,96]
A=lambda od,id: np.pi*(od**2-id**2)/4*1e-6
m=1550*(A(4,2.5)+np.where(x<=0.31,A(6,4),0))+0.00918+(np.interp(x*1e3,chordX,chordC)-3.5)*1e-3*0.3024
mw=np.trapezoid(m,x); rcg=np.trapezoid(m*x,x)/mw
print(f'half-wing flapping mass {mw*1e3:.1f} g, spanwise CG {rcg*1e3:.0f} mm')
for amp,f in [(20,3.5),(30,4)]:
    z=2*mw*rcg*np.sin(np.radians(amp))/0.35; acc=z*(2*np.pi*f)**2
    print(f'±{amp} {f} Hz: body heave amplitude ~{z*1e3:.0f} mm, peak accel {acc/9.81:.1f} g')
# pushrod / crank
for tag,sig in [('cruise 12/20/3.5',100),('7-8 m/s ±30/4',145)]:
    Z=np.pi*(6**4-2.5**4)/(32*6); M=sig*Z/1e3; F=M/0.016
    print(f'{tag}: root moment {M:.2f} N m, pushrod {F:.0f} N/wing')
for amp in [20,30]:
    s=2*16*np.sin(np.radians(amp)); print(f'±{amp}: pushrod stroke {s:.1f} mm, crank radius {s/2:.1f} mm')
# chordwise wing CG vs spar
memb=0.3024*np.trapezoid(np.interp(x*1e3,chordX,chordC)-3.5,x*1e3)*1e-3  # kg
yc=np.trapezoid((np.interp(x*1e3,chordX,chordC)-3.5)**2/2,x*1e3)/np.trapezoid(np.interp(x*1e3,chordX,chordC)-3.5,x*1e3)
print(f'membrane+veins mass {memb*1e3:.1f} g at ~{yc:.0f} mm aft of spar; spar group 15.1 g at 0 -> wing chordwise CG {memb*1e3*yc/(memb*1e3+15.1):.0f} mm aft; 25% MAC = {0.25*cbar*1e3:.0f} mm')
# vein rigid-body pitch mode with soft root
for k in [33,100,300,900]:
    L=0.205; mline=0.3024*0.022+1.2e-3; I=mline*L**3/3; print(f'k_root {k} Nmm/rad: vein pitch mode {np.sqrt(k*1e-3/I)/2/np.pi:.1f} Hz')
# rod bench test predictions: 10 g at 100 mm
EI=120e3*np.pi/64; P=0.0981
for k in [0,33,100,300,900]:
    d=P*100**3/(3*EI)+(P*100/k*100 if k else 0); print(f'bench 10 g @100 mm, k={k or "clamped"}: tip defl {d:.1f} mm')
