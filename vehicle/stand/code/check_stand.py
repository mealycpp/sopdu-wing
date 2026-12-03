"""Clearance / kinematics check for the stand + assembly STL + render.  python3 code/check_stand.py
- root fittings (shared parts/root_fitting.stl, read-only) swung +-25 deg on their pins, at incidence -4/0/6/16
- pushrods (ball links as r 4.5 spheres + r 1.5 rod) over a full crank turn on every crank-pin radius
- crank disk + hub envelope vs hinge frame; hinge frame vs cradle over the incidence range
Reports interference volumes (mm^3) and the exact flap angle vs crank angle for each pin (pushrod = ZP)."""
import json, math, os
import numpy as np, trimesh
from trimesh import transformations as T
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

H = os.path.dirname(os.path.abspath(__file__)); S = os.path.join(H, '..', 'stl')
L = lambda n: trimesh.load(os.path.join(S, n + '.stl'))
hf, cd, cs, bl, mc = L('hinge_frame'), L('crank_disk'), L('cradle_saddle'), L('bracket_lift_thrust'), L('mast_cap')
rf = trimesh.load(os.path.join(H, '..', '..', '..', 'out', 'SOPDU_wing_right_assembly.stl'))   # full wing incl. root fitting
KEY = json.load(open(os.path.join(H, '..', 'stand_parts.json')))['key']
ZP, YP, ARM = KEY['ZP'], KEY['YP'], 16.0
MOTOR = trimesh.creation.cylinder(radius=18.5, height=112, transform=T.translation_matrix([0, -14 - 56, 0]) @ T.rotation_matrix(math.pi / 2, [1, 0, 0]))

def place_rf(phi_deg, side):
    m = rf.copy()
    # wing (X span, Y aft, Z up; pivot (0,0,4.4)) -> stand right wing: x=-Y, y=YP+X, z=ZP+Z-4.4
    M = np.array([[0, -1, 0, 0], [1, 0, 0, YP], [0, 0, 1, ZP - 4.4], [0, 0, 0, 1]], float)
    m.apply_transform(M)
    m.apply_transform(T.rotation_matrix(math.radians(phi_deg), [1, 0, 0], [0, YP, ZP]))
    if side < 0:
        m.apply_transform(T.reflection_matrix([0, 0, 0], [0, 1, 0])); m.fix_normals()
    return m

def inter(a, b):
    try:
        i = trimesh.boolean.intersection([a, b], engine='manifold')
        return float(i.volume) if not i.is_empty else 0.0
    except Exception as e:
        return float('nan')

def flap_of_crank(r, th):            # exact 4-bar: eye on circle radius ARM about pivot, pin at (r sin th, r cos th), rod 65
    # eye at (x=0, y=6) plane; vertical plane x-z: eye z = ZP - ARM sin(phi) (horn inboard), eye x = 0
    px, pz = r * math.sin(th), r * math.cos(th)
    # solve |eye - pin| = ZP for phi (eye x = 0 since horn rotates about an x-axis; eye moves in y-z: y = YP - ARM cos phi)
    f = lambda phi: math.hypot(px, (ZP - ARM * math.sin(phi)) - pz) ** 2 + ((YP - ARM * math.cos(phi)) - (YP - ARM)) ** 2 - ZP ** 2
    lo, hi = -0.9, 0.9
    for _ in range(80):
        mid = (lo + hi) / 2
        if f(lo) * f(mid) <= 0: hi = mid
        else: lo = mid
    return math.degrees((lo + hi) / 2)

rep = {}
# 1. root fittings vs hinge frame (and each other) over stroke, at incidence 0 (frame fixed; fittings move with it)
worst = 0; worst_rr = 0
for phi in range(-32, 33, 4):   # rev D: strokes up to +-30
    for s in (1, -1):
        worst = max(worst, inter(place_rf(phi, s), hf) + inter(place_rf(phi, s), MOTOR) + inter(place_rf(phi, s), cs))
    worst_rr = max(worst_rr, inter(place_rf(phi, 1), place_rf(phi, -1)))
rep['wing_vs_hinge_frame+motor_mm3_max(+-32deg)'] = round(worst, 3)
rep['wing_L_vs_R_mm3_max'] = round(worst_rr, 3)
# 2. pushrods + ball links over crank rotation, vs hinge frame (incl. pin r 6.76)
def rod(th, r, s):
    px, pz = r * math.sin(th), r * math.cos(th)
    top = np.array([0, s * (YP - ARM), ZP]); bot = np.array([px, s * 6.0, pz])   # rev D: eye at YP-ARM = 24.1, crank pin ball at 6
    c = trimesh.creation.cylinder(radius=1.5, segment=[bot, top])
    b1 = trimesh.creation.icosphere(2, 4.5).apply_translation(bot)
    b2 = trimesh.creation.icosphere(2, 4.5).apply_translation(top)
    return trimesh.boolean.union([c, b1, b2], engine='manifold')
wr = 0
for r in (5.47, 6.76, 8.00):   # rev D throws
    for th in np.linspace(0, 2 * math.pi, 12, endpoint=False):
        for s in (1, -1):
            wr = max(wr, inter(rod(th, r, s), hf))
rep['pushrod_balllinks_vs_hinge_frame_mm3_max'] = round(wr, 3)
# 3. crank disk swept (cylinder r20 + hub r16 y -14..-3) vs hinge frame
env = trimesh.creation.cylinder(radius=20.5, height=6.6, transform=T.rotation_matrix(math.pi / 2, [1, 0, 0]))
hub = trimesh.creation.cylinder(radius=16.5, height=11, transform=T.translation_matrix([0, -8.5, 0]) @ T.rotation_matrix(math.pi / 2, [1, 0, 0]))
rep['crank_disk+hub_envelope_vs_hinge_frame_mm3'] = round(inter(trimesh.boolean.union([env, hub], engine='manifold'), hf), 3)
# 4. incidence: hinge frame (+ fittings, disk envelope) vs cradle
wi = {}
for inc in (-4, 0, 6, 12, 16):
    R = T.rotation_matrix(math.radians(-inc), [0, 1, 0])          # nose-up = rotation about +y by -inc
    h = hf.copy(); h.apply_transform(R)
    v = inter(h, cs)
    for s in (1, -1):
        for phi in (-25, 25):
            f = place_rf(phi, s); f.apply_transform(R); v += inter(f, cs)
    wi[inc] = round(v, 3)
rep['hinge_frame+fittings_vs_cradle_mm3_by_incidence'] = wi
# 5. static stack interferences
rep['cradle_vs_bracket_mm3'] = round(inter(cs, bl), 3)
rep['bracket_vs_mastcap_mm3'] = round(inter(bl, mc), 3)
# load cells as boxes: they must touch only their pads
tc = trimesh.creation.box([12.7, 12.7, 55.0], T.translation_matrix([0, 0, -80.5]))
lc = trimesh.creation.box([80.0, 12.7, 12.7], T.translation_matrix([5, 0, -128.35]))
rep['thrust_cell_vs_cradle_mm3'] = round(inter(tc, cs), 3)
rep['thrust_cell_vs_bracket_mm3'] = round(inter(tc, bl), 3)
rep['lift_cell_vs_bracket_mm3'] = round(inter(lc, bl), 3)
rep['lift_cell_vs_mastcap_mm3'] = round(inter(lc, mc), 3)
# 6. kinematics: flap angle vs crank angle (exact), amplitude and up/down asymmetry
kin = {}
for amp, r in ((20, 5.47), (25, 6.76), (30, 8.00)):   # rev D throws
    th = np.linspace(0, 2 * math.pi, 361)
    ph = np.array([flap_of_crank(r, t) for t in th])
    kin[amp] = dict(r=r, phi_max=round(ph.max(), 2), phi_min=round(ph.min(), 2),
                    harmonic2_rel=round(float(abs(np.fft.rfft(ph[:-1])[2]) / abs(np.fft.rfft(ph[:-1])[1])), 4))
rep['kinematics'] = kin
# minimum vertical clearance wing underside -> motor top over the stroke (motor fixed to the hinge frame)
clr = {}
for phi in (-20, -25, -28):
    w = place_rf(phi, -1); v = w.vertices; m = (v[:, 1] < -14) & (v[:, 1] > -126) & (np.abs(v[:, 0]) < 18.5)
    clr[phi] = round(float(v[m, 2].min() - 18.5), 1) if m.any() else None
rep['wing_to_motor_top_clearance_mm'] = clr
json.dump(rep, open(os.path.join(H, '..', 'stand_check.json'), 'w'), indent=1)
print(json.dumps(rep, indent=1))

# assembly STL (incidence 6 deg, wing roots at mid stroke) + load cells + render
R6 = T.rotation_matrix(math.radians(-6), [0, 1, 0])
asm = []
for m in (hf, cd):
    k = m.copy(); k.apply_transform(R6); asm.append(k)
for s in (1, -1):
    k = place_rf(0, s); k.apply_transform(R6)
    k = k.slice_plane([0, s * 160.0, 0], [0, -s, 0]); asm.append(k)        # inboard 160 mm of each wing in the render
mot = MOTOR.copy()
asm += [mot, cs, bl, mc, tc, lc]
for s in (1, -1):
    asm.append(rod(math.pi / 2, 5.47, s))
mast = trimesh.creation.box([20, 20, 150], T.translation_matrix([0, 0, -147.7 - 75]))
asm.append(mast)
A = trimesh.util.concatenate(asm)
A.export(os.path.join(S, 'stand_assembly_preview.stl'))
cols = ['#c0504d', '#4f81bd', '#888888', '#888888', '#333333', '#9bbb59', '#f79646', '#8064a2', '#e0c000', '#e0c000', '#c0504d', '#c0504d', '#aaaaaa']
fig = plt.figure(figsize=(12, 6))
for k, (el, az) in enumerate(((20, -60), (0, -90))):
    ax = fig.add_subplot(1, 2, k + 1, projection='3d')
    for m, c in zip(asm, cols):
        ax.plot_trisurf(m.vertices[:, 0], m.vertices[:, 1], m.vertices[:, 2], triangles=m.faces, color=c, linewidth=0, alpha=0.9, shade=True)
    ax.view_init(el, az); ax.set_box_aspect((1, 1, 1))
    lim = 130; ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_zlim(-230, 80)
    ax.set_xlabel('x fwd'); ax.set_ylabel('y span'); ax.set_zlabel('z')
fig.suptitle('SOPDU stand (incidence 6 deg): hinge frame red, wing roots grey, motor black, cradle/saddle green,\nbracket orange, mast cap purple, load cells yellow (TAL220B vertical = thrust, TAL220 horizontal = lift)')
plt.tight_layout(); plt.savefig(os.path.join(H, '..', 'stand_render.png'), dpi=110)
