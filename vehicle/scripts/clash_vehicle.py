"""Rev D vehicle clash check: drive (incl. pushrods + wing root fittings posed over the crank cycle, strokes 20/25/30)
vs the body shells and drive-mount frames. -> vehicle/clash_vehicle.json"""
import sys, os, math, json, numpy as np, trimesh, manifold3d as mf
sys.path.insert(0, '/home/rscl/sopdu-wing/vehicle/body')
from place import drive_meshes
V = '/home/rscl/sopdu-wing/vehicle'
BG = json.load(open(f'{V}/body/body_geom.json'))
body = {n[:-4]: trimesh.load(f'{V}/body/stl/{n}') for n in BG['parts'] if not (n.startswith('drive_mount') and f"_i{int(round(BG['I_W'])):02d}" not in n)}
def tomf(m): return mf.Manifold(mf.Mesh(vert_properties=np.asarray(m.vertices, np.float32), tri_verts=np.asarray(m.faces, np.uint32)))
BM = {k: tomf(v) for k, v in body.items()}
def inter(a, bname):
    b = body[bname]; lo = np.maximum(a.bounds[0], b.bounds[0]); hi = np.minimum(a.bounds[1], b.bounds[1])
    if np.any(lo > hi): return 0.0
    try: return (tomf(a) ^ BM[bname]).volume()
    except Exception: return float('nan')
rep = {}
for stroke in (20, 25, 30):
    worst = {}
    for th in np.linspace(0, 2 * math.pi, 16, endpoint=False):
        ms, ph = drive_meshes(th, stroke, i_w=BG['I_W'])
        for n, m in ms.items():
            for b in body:
                v = inter(m, b)
                if v != v or abs(v) > 0.05: k = f'{n} x {b}'; worst[k] = max(worst.get(k, 0), round(v, 2)) if v == v else 'nan'
    rep[f'stroke_{stroke}'] = worst; print(stroke, worst, flush=True)
json.dump(rep, open(f'{V}/clash_vehicle.json', 'w'), indent=1)
