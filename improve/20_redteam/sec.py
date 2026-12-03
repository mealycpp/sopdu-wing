import trimesh, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig,axs=plt.subplots(2,1,figsize=(12,6))
for ax,(f,x) in zip(axs,[('P1',84.0),('P3',370.0)]):
    m=trimesh.load(f'/home/rscl/sopdu-wing/parts/{f}.stl')
    print(f,m.bounds)
    # slice along the vein: plane containing vein direction (tan14) and Z. Use plane normal perpendicular to vein in XY
    t=np.radians(14); n=np.array([np.cos(t),-np.sin(t),0])  # perpendicular to direction (sin t, cos t)
    o=np.array([x,0,0])
    s=m.section(plane_origin=o,plane_normal=n)
    p,_=s.to_2D(to_2D=np.array([[0,0,0,0]]) if False else None) if False else (None,None)
    # project manually
    for e in s.discrete:
        Y=e[:,1]; Z=e[:,2]; ax.plot(Y,Z,'k-',lw=0.6)
    ax.set_xlim(-6,30); ax.set_aspect('equal'); ax.set_title(f'{f} section along vein root at X={x}'); ax.grid(True,lw=0.3)
plt.tight_layout(); plt.savefig('rod_root_section.png',dpi=130)
