import sys; sys.path.insert(0,'.')
import numpy as np, topopt as T
src=open('feather.py').read()
exec(src.split("def make_part")[0].replace("return res","return res, g, vm, solid, Us"))
prof,_=profile()
res,g,vm,solid,Us=fe_check(prof,h=0.125)
vm1,_=T.von_mises(g,Us[0]); vm1=np.where(solid,vm1,0)
idx=np.argsort(vm1)[-6:]
print(np.round(g.ec[idx],2).tolist(), np.round(vm1[idx],1))
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
ext=[g.u0,g.u0+g.nx*g.h,g.v0,g.v0+g.ny*g.h]
plt.figure(figsize=(13,4)); plt.imshow(g.grid(np.where(solid,vm1,np.nan)),origin='lower',extent=ext,cmap='turbo',vmax=22); plt.colorbar(); plt.title('feather variant PA6-CF, F1 cruise vM (MPa); fatigue allow 21'); plt.savefig('feather_stress.png',dpi=90)
