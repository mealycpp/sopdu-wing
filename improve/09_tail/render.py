import io, contextlib, json, math
import numpy as np, trimesh
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
with contextlib.redirect_stdout(io.StringIO()):
    import gen_tail as G
H = G.HERE
d = json.load(open(f'{H}/tail_parts.json'))
# 1) panel preview (print layout)
fig, ax = plt.subplots(figsize=(7, 8))
o = np.asarray(G.OUT.exterior.coords); ax.fill(o[:, 0], o[:, 1], color='#f4e7c5', ec='k', lw=0.8, label='ripstop + 0.9 rim')
for r in d['rays']:
    p = np.asarray(r['path']); ax.plot(p[:, 0], p[:, 1], 'r', lw=1.6)
    ax.text(p[-1, 0], p[-1, 1], f"{r['label']} {r['cut']}", fontsize=6)
for a, b in d['bosses']:
    ax.add_patch(plt.Rectangle((a, -G.BOSS_R), b - a, 2 * G.BOSS_R, color='#6a8fd0'))
ax.plot([0, G.tube_x1], [0, 0], 'k--', lw=0.8, label='hinge tube 4/2.5 (Y=0)')
ax.set_aspect('equal'); ax.set_xlabel('X span along hinge, mm'); ax.set_ylabel('Y chord aft of hinge, mm')
ax.set_title(f"SOPDU tail half (R) TPU {d['parts']['tail_half_R']['mass_g']} g, {len(d['rays'])} rods 1.0, pause 0.4 / 1.6 / top 2.0\nred = enclosed rod channels, blue = keyhole bosses", fontsize=9)
ax.legend(fontsize=7, loc='lower right'); plt.tight_layout(); plt.savefig(f'{H}/tail_half_preview.png', dpi=130); plt.close()
# 2) assembly in the body frame with the wing planform for context
asm = trimesh.load(f'{H}/tail_assembly_body_frame.stl')
fig = plt.figure(figsize=(13, 6))
for k, (el, az, ttl) in enumerate([(25, -60, 'iso (x aft)'), (0, -90, 'side'), (90, -90, 'top')]):
    a = fig.add_subplot(1, 3, k + 1, projection='3d')
    tri = asm.vertices[asm.faces]
    a.add_collection3d(Poly3DCollection(tri[::3], facecolor='#c9a227', edgecolor='none', alpha=0.9))
    # wing (right half) planform outline at z = +40 (wing above CG/boom), spar line and CG/NP markers
    xs = np.linspace(40, 590, 60); cs = [G.W.chord(x) for x in xs]
    a.plot(np.r_[0, cs, 0], np.r_[xs[0], xs, xs[-1]], np.full(62, 40), 'b-', lw=0.8)
    a.plot([0, 0], [0, 590], [40, 40], 'b-', lw=1.2)
    a.scatter([30], [0], [0], c='g', s=30); a.scatter([d_np := 56], [0], [0], c='r', s=30)
    a.set_xlim(-50, 650); a.set_ylim(-350, 350); a.set_zlim(-120, 120); a.view_init(el, az); a.set_title(ttl, fontsize=9)
    a.set_box_aspect((700, 700, 240))
plt.suptitle('SOPDU V-fan tail on the rev C.3 wing (blue: right wing planform, spar at x=0; green = CG 30 mm; red = NP ~56 mm @ 7-8 m/s)', fontsize=9)
plt.tight_layout(); plt.savefig(f'{H}/tail_assembly.png', dpi=120); plt.close()
# 3) hub close-up
hub = trimesh.load(f'{H}/tail_hub.stl')
fig = plt.figure(figsize=(10, 4.5))
for k, (el, az) in enumerate([(20, -50), (0, 0), (60, -120)]):
    a = fig.add_subplot(1, 3, k + 1, projection='3d')
    a.add_collection3d(Poly3DCollection(hub.vertices[hub.faces], facecolor='#555', edgecolor='#222', lw=0.05, alpha=0.9))
    lo, hi = hub.bounds; c = (lo + hi) / 2; r = (hi - lo).max() / 2
    a.set_xlim(c[0] - r, c[0] + r); a.set_ylim(c[1] - r, c[1] + r); a.set_zlim(c[2] - r, c[2] + r); a.view_init(el, az)
plt.suptitle(f"tail hub (PETG-CF, {d["parts"]["tail_hub"]["mass_g"]} g): 6/4 boom socket, two bearing sleeves on the +-35 deg hinge axes", fontsize=9)
plt.tight_layout(); plt.savefig(f'{H}/tail_hub_preview.png', dpi=120); plt.close()
