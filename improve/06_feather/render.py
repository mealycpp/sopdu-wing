import trimesh, numpy as np, math, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
H='/home/rscl/sopdu-wing/improve/06_feather/'
def draw(ax, m, col, alpha=1.0):
    m = m.copy(); 
    if len(m.faces) > 40000: m = m.simplify_quadric_decimation(face_count=40000)
    tri = m.vertices[m.faces]; n = m.face_normals; L = np.array([0.4, -0.5, 0.75]); L /= np.linalg.norm(L)
    sh = 0.45 + 0.55 * np.clip(n @ L, 0, 1); c = np.array(matplotlib.colors.to_rgb(col))
    pc = Poly3DCollection(tri, facecolors=np.clip(sh[:, None] * c, 0, 1), edgecolor='none', alpha=alpha); ax.add_collection3d(pc)
yk = trimesh.load(H+'feather_yoke.stl'); hn = trimesh.load(H+'feather_horn.stl'); ec = trimesh.load(H+'feather_eccentric.stl')
rib = trimesh.load('/home/rscl/sopdu-wing/parts/root_rib.stl')
ribc = rib.slice_plane([0, 30, 0], [0, -1, 0])
fig = plt.figure(figsize=(15, 5.5))
for k, th in enumerate((0, 20, -20)):
    ax = fig.add_subplot(1, 3, k + 1, projection='3d')
    R = trimesh.transformations.rotation_matrix(math.radians(-th), [1, 0, 0], [0, 0, 4.4])   # nose-up = +Y side down
    h2 = hn.copy(); h2.apply_transform(R); r2 = ribc.copy(); r2.apply_transform(R)
    sp = trimesh.creation.cylinder(3.0, 55, sections=32); sp.apply_transform(trimesh.transformations.rotation_matrix(math.pi/2, [0,1,0])); sp.apply_translation([8+27.5, 0, 4.4])
    draw(ax, yk, '#556070'); draw(ax, h2, '#c8902a'); draw(ax, sp, '#222222'); draw(ax, r2, '#7a8a99', 0.8)
    ball = trimesh.creation.icosphere(2, 2.4); ball.apply_translation(R[:3, :3] @ np.array([0, 15, 0]) + [0, 0, 4.4]); draw(ax, ball, '#b03030')
    ax.set_xlim(-22, 50); ax.set_ylim(-20, 40); ax.set_zlim(-25, 30); ax.set_box_aspect((72, 60, 55))
    ax.view_init(24, -58); ax.set_axis_off(); ax.set_title(f'feather {th:+d} deg (nose-up +)', fontsize=10)
fig.suptitle('SOPDU optional root feathering: yoke (grey, flaps, does not feather), horn (gold, bonded to the 6 mm doubler),\nball (red) on the flap-hinge axis at X 0, Y 15, Z 4.4; 6x10x3 bearings inside the yoke at X 8.5-11.5 and 36.6-39.6', fontsize=9)
plt.tight_layout(); plt.savefig(H+'feather_render.png', dpi=130)
fig = plt.figure(figsize=(5, 4)); ax = fig.add_subplot(projection='3d'); draw(ax, ec, '#556070'); ax.set_xlim(-9, 9); ax.set_ylim(-9, 9); ax.set_zlim(-2, 9)
ax.set_box_aspect((18, 18, 11)); ax.view_init(40, -60); ax.set_axis_off(); ax.set_title('feather eccentric (crank shaft side)\nstud holes for 15/20/25 deg', fontsize=9)
plt.savefig(H+'eccentric_render.png', dpi=120)
# waveform plot
import json
g, phi, th = np.loadtxt(H+'linkage_cycle.csv', delimiter=',', unpack=True)
P = json.load(open(H+'linkage_table.json'))['P_rad']
fl = json.load(open(H+'feather_loads.json'))
fig, ax = plt.subplots(1, 2, figsize=(12, 4))
t = ((g + math.degrees(P)) % 360) / 360
o = np.argsort(t)
ax[0].plot(t[o], phi[o], label='flap phi (linkage)'); ax[0].plot(t[o], th[o], label='feather theta (linkage)')
tt = np.linspace(0, 1, 200); ax[0].plot(tt, 20 * np.cos(2 * np.pi * tt + math.radians(60)), '--', label='target 20 cos(wt+60)')
ax[0].set_xlabel('t/T (sim time base, phi = 35 cos wt)'); ax[0].set_ylabel('deg'); ax[0].legend(fontsize=8); ax[0].grid(alpha=.3)
tf = np.array(fl['t']) * fl['f']
for k, v in fl['parts'].items(): ax[1].plot(tf, v, lw=1, label=k)
ax[1].plot(tf, fl['T'], 'k', lw=2, label='total actuator torque'); ax[1].set_xlabel('t/T'); ax[1].set_ylabel('N m (nose-up +)')
ax[1].legend(fontsize=7, ncol=2); ax[1].grid(alpha=.3); ax[1].set_title('feather torque, 11 m/s ±35° 4 Hz, θ0 20° ψ 60°', fontsize=9)
plt.tight_layout(); plt.savefig(H+'feather_waveforms.png', dpi=120)
