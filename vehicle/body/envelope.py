import math, json, numpy as np, trimesh
from place import drive_meshes
env = {}
xs = np.arange(-56, 36, 2.0)
for stroke in (20, 30):
    for th in np.linspace(0, 2 * math.pi, 8, endpoint=False):
        ms, ph = drive_meshes(th, stroke)
        for n, m in ms.items():
            if n.startswith('root_fitting'): continue
            lo, hi = m.bounds[0][0], m.bounds[1][0]
            for x in xs:
                if x < lo or x > hi: continue
                s = m.section(plane_origin=[x, 0, 0], plane_normal=[1, 0, 0])
                if s is None: continue
                v = s.vertices
                e = env.setdefault(float(x), [1e9, -1e9, 0.0])
                e[0] = min(e[0], v[:, 2].min()); e[1] = max(e[1], v[:, 2].max()); e[2] = max(e[2], np.abs(v[:, 1]).max())
for x in sorted(env): print(x, np.round(env[x], 1))
json.dump({str(k): v for k, v in env.items()}, open('drive_envelope.json', 'w'))
