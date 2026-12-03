"""Checks for a 01_bosses candidate build (build/<name>/P*.stl + rods json):
watertight, solid bodies / channel cavities, pause levels 0.4 / 1.6, channel floor / open slot /
roof checks (same slices as parts/check_revC_panels.py), off-layer horizontal faces, support-free
overhangs (down-facing faces steeper than 45 deg, excluding flat bridges), mass, boss TPU, rod roots."""
import sys, json
sys.path.insert(0, '/home/rscl/sopdu-wing'); sys.path.insert(0, '/home/rscl/sopdu-wing/parts')
import numpy as np, trimesh, manifold3d as m3
from shapely.geometry import Polygon
from shapely.ops import unary_union
import wingspec as W, panel_lib as L

B = '/home/rscl/sopdu-wing/improve/01_bosses/build'


def slice_poly(man, z):
    g = Polygon()
    for ring in man.slice(z).to_polygons():
        if len(ring) >= 3:
            g = g.symmetric_difference(Polygon(ring).buffer(0))
    return g.buffer(0)


def to_man(tm):
    return m3.Manifold(m3.Mesh(np.asarray(tm.vertices, np.float32), np.asarray(tm.faces, np.uint32)))


def check(name):
    out = {}
    tot = dict(mass=0, boss=0, ovh=0, bridge=0)
    for p in ('P1', 'P2', 'P3', 'P4'):
        tm = trimesh.load(f'{B}/{name}/{p}.stl')
        ref = trimesh.load(f'{B}/none/{p}.stl')
        J = json.load(open(f'{B}/{name}/{p}_rods.json'))
        man = to_man(tm)
        shells = tm.split(only_watertight=False)
        solid = [s for s in shells if s.volume > 0]; cav = [s for s in shells if s.volume < 0]
        p1, p2 = J['pause1_z'], J['pause2_z']
        ch = unary_union([L.band(np.array(r['path']), r['d'] + W.CHANNEL_CLEAR) for r in J['rods']])
        chs = ch.buffer(-0.06)
        walls = ch.buffer(W.CHANNEL_WALL - 0.06).difference(ch.buffer(0.03))
        s_floor, s_above = slice_poly(man, p1 - 0.1), slice_poly(man, p1 + 0.1)
        s_open, s_r1, s_r2 = slice_poly(man, p2 - 0.1), slice_poly(man, p2 + 0.1), slice_poly(man, p2 + 0.3)
        nz = tm.face_normals[:, 2]; zc = tm.triangles_center[:, 2]; A = tm.area_faces
        zf = zc[np.abs(nz) > 0.999]
        zl = sorted(set(np.round(zf[zf < 3.0], 3)))
        off = [float(z) for z in zl if abs(z / W.LAYER - round(z / W.LAYER)) > 1e-3]
        ovh = float(A[(nz < -0.7072) & (nz > -0.999) & (zc > 0.05)].sum())
        bridge = float(A[(nz <= -0.999) & (zc > 0.05)].sum())
        roots = [round(r['path'][0][1], 2) for r in J['rods'] if r['root'] == 'boss']
        m = tm.volume * W.TPU_DENSITY; bm = (tm.volume - ref.volume) * W.TPU_DENSITY
        out[p] = dict(watertight=bool(tm.is_watertight), solid_bodies=len(solid), cavities=len(cav),
                      n_rods=len(J['rods']), pause=(p1, p2), mass_g=round(m, 3), boss_tpu_g=round(bm, 3),
                      n_bosses=len(J['bosses']), bosses=[(round(a, 2), round(b, 2)) for a, b in J['bosses']],
                      floor_gap=round(chs.difference(s_floor).area, 3), void_above_p1=round(chs.intersection(s_above).area, 3),
                      slot_blocked=round(chs.intersection(s_open).area, 3),
                      wall_frac=round(walls.intersection(s_open).area / walls.area, 4),
                      roof_gap=(round(chs.difference(s_r1).area, 3), round(chs.difference(s_r2).area, 3)),
                      off_layer=off, overhang_gt45_mm2=round(ovh, 2), bridge_mm2=round(bridge, 1),
                      rod_root_y=roots, rod_cut=[r['cut_length'] for r in J['rods']],
                      wrap_notch_mm=round(sum(b - a for a, b, k in J['wrap']['notches']), 2),
                      wrap_area=J['wrap']['area_mm2'])
        tot['mass'] += m; tot['boss'] += bm; tot['ovh'] += ovh; tot['bridge'] += bridge
    out['total'] = {k: round(v, 3) for k, v in tot.items()}
    return out


if __name__ == '__main__':
    res = {}
    for n in sys.argv[1:]:
        res[n] = check(n)
        print(n, json.dumps(res[n]['total']))
        for p in ('P1', 'P2', 'P3', 'P4'):
            r = res[n][p]
            print('  ', p, {k: r[k] for k in ('watertight', 'solid_bodies', 'cavities', 'n_rods', 'mass_g', 'boss_tpu_g', 'floor_gap',
                                             'void_above_p1', 'slot_blocked', 'wall_frac', 'roof_gap', 'off_layer', 'overhang_gt45_mm2', 'rod_root_y', 'wrap_notch_mm')})
    json.dump(res, open('/home/rscl/sopdu-wing/improve/01_bosses/checks.json', 'w'), indent=1)
