"""Place the rev D drive (vehicle/drive/stl, drive frame) and the wing root fittings in the BODY frame
(x aft from the spar line, y right, z up; origin at the pivot line on the centreline). Drive pitched nose-up by I_W."""
import math, os, sys, json, numpy as np, trimesh
sys.path.insert(0, '/home/rscl/sopdu-wing/vehicle/drive/scripts')
import design as DD
from design import layout
from kin import synth, phi_of_theta, eye
DSTL = '/home/rscl/sopdu-wing/vehicle/drive/stl'
I_W = 9.0
def M_d2b(i_w=I_W):
    c, s = math.cos(math.radians(i_w)), math.sin(math.radians(i_w))
    # body = R @ drive :  x = Y c + Z s ; y = X ; z = -Y s + Z c
    R = np.array([[0, c, s, 0], [1, 0, 0, 0], [0, -s, c, 0], [0, 0, 0, 1.0]])
    return R
def drive_meshes(theta=math.pi / 2, stroke=20, i_w=I_W, with_motor=True):
    """static drive parts + pushrods + root fittings posed at crank angle theta; returns {name: mesh in body frame}, flap angle"""
    import assemble as AS
    out = {}
    for f in sorted(os.listdir(DSTL)):
        if not f.endswith('.stl') or f.startswith('pushrod'): continue
        out[f[:-4]] = trimesh.load(os.path.join(DSTL, f))
    rodA, ph, E, P = AS.rod_pose('A', theta, stroke)
    rodB = rodA.copy(); rodB.apply_transform(np.diag([-1, 1, 1, 1])); rodB.invert()
    out['pushrod_A'] = rodA; out['pushrod_B'] = rodB
    out['root_fitting_R'] = AS.root_fitting('A', ph); out['root_fitting_L'] = AS.root_fitting('B', ph)
    if with_motor:
        C2, C1, MO = layout(26, 93, -160)
        mot = trimesh.creation.cylinder(radius=14, height=16.5, sections=40)
        mot.apply_transform(trimesh.transformations.rotation_matrix(math.pi / 2, [1, 0, 0])); mot.apply_translation([MO[0], DD.Y['plate_front'][0] - 1 - 8.25, MO[1]])
        out['motor_AS2303'] = mot
    R = M_d2b(i_w)
    for k in out:
        m = out[k].copy(); m.apply_transform(R)
        if m.volume < 0: m.invert()   # trimesh already flips the winding for a reflection
        out[k] = m
    return out, ph
if __name__ == '__main__':
    print('det', np.linalg.det(M_d2b()[:3, :3]))
    env = {}
    for stroke in (20, 30):
        for th in np.linspace(0, 2 * math.pi, 12, endpoint=False):
            ms, ph = drive_meshes(th, stroke)
            for n, m in ms.items():
                if n.startswith('root_fitting'): continue
                v = m.vertices
                for x in np.arange(-60, 40, 2.0):
                    sel = v[np.abs(v[:, 0] - x) < 1.0]
                    if len(sel) == 0: continue
                    e = env.setdefault(round(x), [1e9, -1e9, 0])
                    e[0] = min(e[0], sel[:, 2].min()); e[1] = max(e[1], sel[:, 2].max()); e[2] = max(e[2], np.abs(sel[:, 1]).max())
    for x in sorted(env): print(x, np.round(env[x], 1))
    json.dump({str(k): v for k, v in env.items()}, open('drive_envelope.json', 'w'))
