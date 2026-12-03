"""Shaded matplotlib renders of the SOPDU rev-B right half-wing.
Run after assemble_revB.py. Writes out/render_top.png, out/render_iso.png, out/render_detail_tip.png
"""
import sys
sys.path.insert(0, '/home/rscl/sopdu-wing')
sys.path.insert(0, '/home/rscl/sopdu-wing/parts')
import numpy as np
import trimesh
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import wingspec as W
import panel_lib as L
import gen_P1, gen_P4

ROOT = '/home/rscl/sopdu-wing'
OUT = f'{ROOT}/out'
TPU = '#D85A30'
CARBON = '#2b2b2e'
RIGID = '#8a8d91'
FABRIC = '#F4F0E6'

# ------------------------------------------------------------------ scene
items = []          # (triangles (n,3,3), rgb, alpha)
for p in ('P1', 'P2', 'P3', 'P4'):
    items.append((trimesh.load(f'{ROOT}/parts/{p}.stl'), TPU, 1.0))
for n in ('root_fitting', 'root_rib', 'collar_1', 'collar_2', 'collar_3', 'spar_tip_plug'):
    items.append((trimesh.load(f'{ROOT}/parts/{n}.stl'), RIGID, 1.0))
for n in ('_carbon_spar', '_carbon_rods'):
    items.append((trimesh.load(f'{OUT}/{n}.stl'), CARBON, 1.0))

fab_specs = [gen_P1.build(), L.standard_panel('P2'), L.standard_panel('P3'), gen_P4.build()]
fabric_polys = []
for s in fab_specs:
    for poly in L.polys(s.fabric):
        mm = L.extrude(poly.simplify(0.2), W.FABRIC_Z, W.FABRIC_Z + 0.02).to_mesh()
        v = np.asarray(mm.vert_properties)[:, :3]
        t = v[np.asarray(mm.tri_verts)]
        top = np.all(np.abs(t[:, :, 2] - (W.FABRIC_Z + 0.02)) < 1e-4, axis=1)
        fabric_polys.append(t[top])
fabric_tris = np.concatenate(fabric_polys)
MAX_EDGE = 6.0                              # subdivide so painter's depth sort stays local
_v = fabric_tris.reshape(-1, 3); _f = np.arange(len(_v)).reshape(-1, 3)
_v, _f = trimesh.remesh.subdivide_to_size(_v, _f, max_edge=4.0)
fabric_tris = _v[_f]


def clip_mesh(tm, clip):
    import manifold3d as m3
    lo, hi = np.asarray(clip[0], float), np.asarray(clip[1], float)
    mm = m3.Manifold(m3.Mesh(vert_properties=np.asarray(tm.vertices, np.float32),
                             tri_verts=np.asarray(tm.faces, np.uint32)))
    mm = mm ^ m3.Manifold.cube((hi - lo).tolist()).translate(lo.tolist())
    o = mm.to_mesh()
    return trimesh.Trimesh(np.asarray(o.vert_properties)[:, :3], np.asarray(o.tri_verts), process=False)


def shade(normals, rgb, light, amb=0.38):
    l = np.asarray(light, float); l /= np.linalg.norm(l)
    h = l + np.array([0, 0, 1.0]); h /= np.linalg.norm(h)
    diff = np.clip(normals @ l, 0, 1)
    spec = np.clip(normals @ h, 0, 1) ** 30 * 0.25
    c = np.asarray(to_rgb(rgb))[None, :] * (amb + (1 - amb) * diff[:, None]) + spec[:, None]
    return np.clip(c, 0, 1)


def scene(light, clip=None, view=None):
    tris, cols = [], []
    for tm, rgb, a in items:
        if clip is not None:
            tm = clip_mesh(tm, clip)
        nrm0 = tm.face_normals
        v, f, idx = trimesh.remesh.subdivide_to_size(tm.vertices, tm.faces, max_edge=MAX_EDGE, return_index=True)
        t = v[f]
        nrm = nrm0[idx]                     # keep the true facet normals for shading
        if len(t) == 0:
            continue
        if view is not None:                 # back-face culling (ortho camera direction)
            keep = nrm @ view > -1e-3
            t, nrm = t[keep], nrm[keep]
        rgbs = shade(nrm, rgb, light)
        tris.append(t)
        cols.append(np.c_[rgbs, np.full(len(t), a)])
    ft = fabric_tris
    if clip is not None:
        ft = ft[np.all((ft >= clip[0]) & (ft <= clip[1]), axis=(1, 2))]
    fc = shade(np.tile([0, 0, 1.0], (len(ft), 1)), FABRIC, light, amb=0.75)
    return np.concatenate(tris), np.concatenate(cols), ft, np.c_[fc, np.full(len(ft), 0.85)]


def _finish(tmp, path, caption, width_px=2000, margin=40):
    """crop the square 3D canvas to its content, scale to width_px, add a caption strip"""
    from PIL import Image, ImageDraw, ImageFont, ImageChops
    im = Image.open(tmp).convert('RGB')
    bg = Image.new('RGB', im.size, (255, 255, 255))
    bb = ImageChops.difference(im, bg).getbbox()
    if bb[0] <= 2 or bb[1] <= 2 or bb[2] >= im.width - 2 or bb[3] >= im.height - 2:
        print('WARNING: content touches the canvas edge (clipped) ->', bb, im.size)
    im = im.crop((max(bb[0] - margin, 0), max(bb[1] - margin, 0),
                  min(bb[2] + margin, im.width), min(bb[3] + margin, im.height)))
    h = int(im.height * width_px / im.width)
    im = im.resize((width_px, h), Image.LANCZOS)
    font = ImageFont.truetype(matplotlib.get_data_path() + '/fonts/ttf/DejaVuSans.ttf', 22)
    out = Image.new('RGB', (width_px, h + 50), (255, 255, 255))
    out.paste(im, (0, 0))
    if caption:
        ImageDraw.Draw(out).text((24, h + 10), caption, fill=(60, 60, 60), font=font)
    out.save(path)
    print('wrote', path, out.size)


def render(path, elev, azim, lims, light, caption=None, clip=None, flip_y=False, canvas=3000, zoom=1.0):
    e, a_ = np.radians(elev), np.radians(azim)
    view = np.array([np.cos(e) * np.cos(a_), np.cos(e) * np.sin(a_), np.sin(e)])
    if flip_y:
        view[1] *= -1
    tris, cols, ft, fc = scene(light, clip, view)
    lo, hi = np.array(lims[0], float), np.array(lims[1], float)
    if flip_y:                                   # display frame: chord runs down the page in top view
        tris = tris.copy(); tris[:, :, 1] *= -1
        ft = ft.copy(); ft[:, :, 1] *= -1
        lo[1], hi[1] = -hi[1], -lo[1]
    dpi = 100
    fig = plt.figure(figsize=(canvas / dpi, canvas / dpi), dpi=dpi)
    ax = fig.add_axes([0, 0, 1, 1], projection='3d')
    ax.set_proj_type('ortho')
    ax.computed_zorder = False                   # fabric sheet first, lattice/carbon on top
    ax.add_collection3d(Poly3DCollection(ft, facecolors=fc, edgecolors='none', linewidths=0,
                                         antialiased=False, zorder=1))
    ax.add_collection3d(Poly3DCollection(tris, facecolors=cols, edgecolors='none', linewidths=0,
                                         antialiased=False, zorder=2))
    ax.set_xlim(lo[0], hi[0]); ax.set_ylim(lo[1], hi[1]); ax.set_zlim(lo[2], hi[2])
    ax.set_box_aspect(hi - lo, zoom=zoom)
    ax.view_init(elev=elev, azim=azim)
    ax.set_axis_off()
    tmp = path + '.tmp.png'
    fig.savefig(tmp, dpi=dpi, facecolor='white')
    plt.close(fig)
    _finish(tmp, path, caption)
    import os; os.remove(tmp)


cap = ('SOPDU bionic-bird half-wing rev D (right). TPU 95A lattice on Icarex, telescoped pultruded carbon spar, '
       '21 x 1.0 rods bonded to the spar, gull-tip P4, PA6-CF root. Span 609 mm.')

if __name__ == '__main__':
    render(f'{OUT}/render_top.png', elev=90, azim=-90, lims=([-20, -10, -2], [592, 215, 12]),
           light=[-0.35, 0.5, 1.0], flip_y=True, zoom=0.98,
           caption=cap + ' Top view, LE up, root left.')
    render(f'{OUT}/render_iso.png', elev=24, azim=-58, lims=([-20, -10, -2], [592, 215, 12]),
           light=[-0.3, -0.6, 1.0], zoom=1.0, caption=cap + ' Iso from the LE.')
    render(f'{OUT}/render_detail_tip.png', elev=32, azim=-62, lims=([445, -6, -2], [592, 160, 12]),
           light=[-0.3, -0.6, 1.0], clip=([442, -20, -5], [600, 200, 20]), zoom=1.0,
           caption='P4 gull tip (rev D): 5 rods, each rooted in its own saddle boss with a bond window; '
                   'lead primary along the swept LE, spar ends at the tip boss (tip plug stop).')
