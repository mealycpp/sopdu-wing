import trimesh, numpy as np, glob, os, json
P='/home/rscl/sopdu-wing/out/print/'
out={}
for r in sorted(glob.glob(P+'*_R.stl')):
    l=r.replace('_R.stl','_L.stl')
    mr=trimesh.load(r); ml=trimesh.load(l)
    # mirror R about bed X=128
    v=mr.vertices.copy(); v[:,0]=256-v[:,0]
    mm=trimesh.Trimesh(v,mr.faces[:,::-1])
    # compare via sampled point distance
    from scipy.spatial import cKDTree
    t=cKDTree(mm.vertices); d=t.query(ml.vertices)[0]
    b=mr.bounds
    out[os.path.basename(r)]=dict(wt=bool(mr.is_watertight and ml.is_watertight),vol_R=round(mr.volume,1),vol_L=round(ml.volume,1),
        mirror_maxdev=round(float(d.max()),3),bbox_R=[list(np.round(b[0],1)),list(np.round(b[1],1))],
        zmin=round(float(b[0][2]),3), in_bed=bool(b[0][0]>=0 and b[0][1]>=0 and b[1][0]<=256 and b[1][1]<=256))
for k,v in out.items(): print(k,v)
