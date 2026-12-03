"""Assembly + motion clash check + previews.  Root fittings (read-only, wing frame) are placed at the pivots."""
import json, math, os, numpy as np, trimesh, manifold3d as mf
from kin import phi_of_theta, eye
from design import *
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, '..'); STL = os.path.join(OUT, 'stl')
ROOT = '/home/rscl/sopdu-wing/parts/root_fitting.stl'
def load(n): return trimesh.load(os.path.join(STL, n + '.stl'))
def to_mf(m): return mf.Manifold(mf.Mesh(vert_properties=np.asarray(m.vertices, np.float32), tri_verts=np.asarray(m.faces, np.uint32)))
def inter_vol(a, b):
    if not trimesh.bounds.contains if False else None: pass
    lo = np.maximum(a.bounds[0], b.bounds[0]); hi = np.minimum(a.bounds[1], b.bounds[1])
    if np.any(lo > hi): return 0.0
    return (to_mf(a) ^ to_mf(b)).volume()
def root_fitting(side, phi):
    m = trimesh.load(ROOT).copy()
    m.apply_translation([0, 0, -4.4])                       # pivot (wing X 0, Z 4.4) -> origin
    R = trimesh.transformations.rotation_matrix(phi, [0, -1, 0])   # tip up (+phi) about the wing Y axis: X->Z positive
    m.apply_transform(R)
    if side == 'B':
        m.apply_transform(np.diag([-1, 1, 1, 1])); m.invert()
        m.apply_translation([-P_HALF, 0, 0])
    else:
        m.apply_translation([P_HALF, 0, 0])
    return m
def rod_pose(side, theta, stroke=20):
    """pushrod STL is drawn from E0=(x,0) to P0=(x,-45). Place it from the actual eye to the actual pin."""
    r = R_CRANK[stroke]; g = synth_g(stroke)
    ph = phi_of_theta(theta, g['XC'], g['H'], g['r'], g['L'])
    sgn = 1 if side == 'A' else -1
    piv = np.array([sgn * P_HALF, 0.0])
    e = eye(ph); E = piv + np.array([sgn * e[0], e[1]])
    P = np.array([sgn * (P_HALF + g['XC'] + g['r'] * math.sin(theta)), -g['H'] + g['r'] * math.cos(theta)])
    m = load('pushrod_' + side).copy()
    x0 = A_C[0] * sgn
    v0 = np.array([0, -L_ROD]); v1 = P - E
    ang = math.atan2(v1[1], v1[0]) - math.atan2(v0[1], v0[0])
    T = trimesh.transformations.translation_matrix([-x0, 0, 0])
    Rm = trimesh.transformations.rotation_matrix(ang, [0, -1, 0])       # rotation in the XZ plane (about -Y = CCW in X-Z)
    m.apply_transform(T); m.apply_transform(Rm); m.apply_translation([E[0], 0, E[1]])
    return m, ph, E, P
from kin import synth
def synth_g(stroke): return synth(stroke, XC=G0['XC'], H=G0['H'])
if __name__ == '__main__':
    names = [n[:-4] for n in os.listdir(STL) if n.endswith('.stl')]
    static = {n: load(n) for n in names if not n.startswith('pushrod')}
    report = {'clash': {}}
    frame_like = [n for n in static if n.startswith(('plate', 'standoff', 'motor'))]
    rotating = ['gear_final_A', 'gear_final_B', 'crank_web_A', 'crank_web_B', 'compound_1', 'compound_2']
    # static pairs (gears are rotationally symmetric envelopes only at the teeth; check as drawn)
    pairs = {}
    for i, a in enumerate(rotating + frame_like):
        for b in (rotating + frame_like)[i + 1:]:
            if a.startswith(('plate', 'standoff', 'motor')) and b.startswith(('plate', 'standoff', 'motor')): continue
            v = inter_vol(static[a], static[b])
            if v > 0.5: pairs[f'{a} x {b}'] = round(v, 2)
    report['clash']['static_parts'] = pairs
    # motion: 24 crank angles x 3 strokes, rods + root fittings vs everything
    mot = {}
    for stroke in (20, 25, 30):
        worst = {}
        for th in np.linspace(0, 2 * math.pi, 24, endpoint=False):
            for side in ('A', 'B'):
                th_s = th if side == 'A' else -th          # B crank turns the other way (mirror)
                rod, ph, E, P = rod_pose(side, th_s if side == 'A' else th, stroke)
                if side == 'B':   # exact mirror of A
                    rod = rod_pose('A', th, stroke)[0].copy(); rod.apply_transform(np.diag([-1, 1, 1, 1])); rod.invert()
                rf = root_fitting(side, ph)
                for n in rotating + frame_like:
                    for lab, mm in (('rod', rod), ('fitting', rf)):
                        v = inter_vol(mm, static[n])
                        if v > 0.05:
                            k = f'{lab}_{side} x {n}'; worst[k] = max(worst.get(k, 0), round(v, 2))
                v = inter_vol(rod, rf)
                if v > 0.05:
                    k = f'rod_{side} x fitting_{side}'; worst[k] = max(worst.get(k, 0), round(v, 2))
        mot[f'stroke_{stroke}'] = worst
        print('stroke', stroke, worst, flush=True)
    report['clash']['motion'] = mot
    print('static', pairs)
    json.dump(report, open(os.path.join(OUT, 'clash_report.json'), 'w'), indent=1)
