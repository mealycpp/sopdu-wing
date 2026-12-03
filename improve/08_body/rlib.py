import numpy as np, trimesh, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

def shade(mesh, color, light=(0.4, -0.6, 0.7)):
    n = mesh.face_normals
    L = np.array(light, float); L /= np.linalg.norm(L)
    k = 0.35 + 0.65 * np.clip(n @ L, 0, 1)
    c = np.array(matplotlib.colors.to_rgb(color))
    return np.clip(c[None, :] * k[:, None], 0, 1)

def render(meshes, fname, elev=20, azim=-60, size=(10, 6), lims=None, title=None, alpha=1.0):
    fig = plt.figure(figsize=size, dpi=140)
    ax = fig.add_subplot(111, projection="3d")
    allv = []
    for m, col in meshes:
        tris = m.vertices[m.faces]
        pc = Poly3DCollection(tris, facecolors=shade(m, col), edgecolors="none", alpha=alpha)
        ax.add_collection3d(pc)
        allv.append(m.vertices)
    V = np.vstack(allv)
    if lims is None:
        lo, hi = V.min(0), V.max(0)
    else:
        lo, hi = np.array(lims[0]), np.array(lims[1])
    c = (lo + hi) / 2; r = (hi - lo).max() / 2
    ax.set_xlim(c[0] - r, c[0] + r); ax.set_ylim(c[1] - r, c[1] + r); ax.set_zlim(c[2] - r, c[2] + r)
    ax.set_box_aspect((1, 1, 1))
    ax.view_init(elev=elev, azim=azim)
    ax.set_axis_off()
    if title:
        ax.set_title(title, fontsize=10)
    plt.tight_layout()
    fig.savefig(fname, bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)
