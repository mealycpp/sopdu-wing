"""Rev C/D panel checks (rev D: roof checks exclude the declared D2 bond windows, which must be OPEN) + parts/revC_panels.json.
Checks per panel: watertight, 1 solid shell (+ enclosed rod-channel cavities), footprint <= 240,
horizontal faces below Z 3 on 0.2 layer boundaries, Z-slices: channel floor solid at 0.3,
channel open (void, walls present) at pause2-0.1, roof fully covering every channel at
pause2+0.1 and pause2+0.3; neighbour overlap: no solid above Z 0.8 shared by two panels."""
import sys, json
sys.path.insert(0, '/home/rscl/sopdu-wing'); sys.path.insert(0, '/home/rscl/sopdu-wing/parts')
import numpy as np, trimesh, manifold3d as m3
from shapely.geometry import LineString
from shapely.ops import unary_union
import wingspec as W, panel_lib as L

BEFORE = {'P1': 8.92, 'P2': 5.27, 'P3': 3.02, 'P4': 4.19}     # rev C.3 STL masses (backup_revC3/parts/revC_panels.json)


def slice_poly(man, z):
    from shapely.geometry import Polygon
    g = Polygon()
    for ring in man.slice(z).to_polygons():
        if len(ring) >= 3:
            g = g.symmetric_difference(Polygon(ring).buffer(0))
    return g.buffer(0)




def to_man(tm):
    return m3.Manifold(m3.Mesh(np.asarray(tm.vertices, np.float32), np.asarray(tm.faces, np.uint32)))


res = {}
mans = {}
for name in ('P1', 'P2', 'P3', 'P4'):
    tm = trimesh.load(f'{L.PARTS}/{name}.stl')
    J = json.load(open(f'{L.PARTS}/{name}_rods.json'))
    p1, p2, top = J['pause1_z'], J['pause2_z'], J['vein_top_z']
    man = to_man(tm)
    shells = tm.split(only_watertight=False)
    solid = [s for s in shells if s.volume > 0]
    cav = [s for s in shells if s.volume < 0]
    ch = unary_union([L.band(np.array(r['path']), r['d'] + W.CHANNEL_CLEAR) for r in J['rods']])
    from shapely.geometry import Polygon as _P
    win = unary_union([_P(w) for w in J.get('windows', [])]) if J.get('windows') else _P()
    chs_all = ch.buffer(-0.06)
    chs = chs_all.difference(win.buffer(0.1))          # roofed part of the channels
    walls = ch.buffer(W.CHANNEL_WALL - 0.06).difference(ch.buffer(0.03))
    s_floor = slice_poly(man, p1 - 0.1)
    s_open = slice_poly(man, p2 - 0.1)
    s_roof1 = slice_poly(man, p2 + 0.1)
    s_roof2 = slice_poly(man, p2 + 0.3)
    s_above = slice_poly(man, p1 + 0.1)
    # horizontal faces
    nz = tm.face_normals[:, 2]
    zf = tm.triangles_center[np.abs(nz) > 0.999][:, 2]
    zl = sorted(set(np.round(zf[zf < 3.0], 3)))
    off = [z for z in zl if abs(z / W.LAYER - round(z / W.LAYER)) > 1e-3]
    lo, hi = tm.bounds
    chk = dict(
        floor_solid_under_channels=round(chs.difference(s_floor).area, 3),          # want 0
        channel_void_at_p1_plus=round(chs.intersection(s_above).area, 3),          # want 0
        channel_open_below_p2=round(chs.intersection(s_open).area, 3),            # want 0 (open slot)
        wall_present_below_p2_frac=round(walls.intersection(s_open).area / walls.area, 4),
        roof_gap_p2_plus_0_1=round(chs.difference(s_roof1).area, 3),               # want 0
        roof_gap_p2_plus_0_3=round(chs.difference(s_roof2).area, 3),               # want 0
        windows=len(J.get('windows', [])),
        window_open_frac_p2_plus_0_1=(round(1 - win.buffer(-0.08).intersection(s_roof1).area / max(win.buffer(-0.08).area, 1e-9), 4) if not win.is_empty else None),   # want 1
        horiz_face_z_below_3=[float(z) for z in zl], off_layer_z=off)
    rods = {}
    for r in J['rods']:
        k = r['d']
        rods.setdefault(k, []).append(r['cut_length'])
    res[name] = dict(pause1_z=p1, pause2_z=p2, vein_top_z=top, watertight=bool(tm.is_watertight),
                     solid_bodies=len(solid), channel_cavities=len(cav),
                     mass_g=round(tm.volume * W.TPU_DENSITY, 2), mass_before_g=BEFORE[name],
                     bbox=[lo.round(2).tolist(), hi.round(2).tolist()],
                     footprint=[round(hi[0] - lo[0], 1), round(hi[1] - lo[1], 1)],
                     fits_240=bool(hi[0] - lo[0] <= 240 and hi[1] - lo[1] <= 240),
                     rods=[dict(id=r['label'], d=r['d'], channel_length=round(r['length'], 1), cut_length=r['cut_length'], root=r['root']) for r in J['rods']],
                     rods_by_d={str(k): dict(count=len(v), total_cut_mm=round(sum(v), 0), cut_lengths=v) for k, v in rods.items()},
                     bosses=J['bosses'], peg_holes=J['holes'], checks=chk)
    mans[name] = man
    print(name, {k: v for k, v in res[name].items() if k not in ('rods', 'bosses', 'checks', 'peg_holes')})
    print('   ', chk)
ov = {}
for a, b in (('P1', 'P2'), ('P2', 'P3'), ('P3', 'P4')):
    I = (mans[a] ^ mans[b])
    mm = I.to_mesh()
    v = np.asarray(mm.vert_properties)[:, :3]
    ov[f'{a}x{b}'] = dict(vol_mm3=round(I.volume(), 1), zmax=round(float(v[:, 2].max()), 3) if len(v) else 0.0)
print('overlaps', ov)
for a, b in (('P1', 'P3'), ('P2', 'P4'), ('P1', 'P4')):
    assert (mans[a] ^ mans[b]).volume() < 1e-6
json.dump(dict(rev=W.REV, units='mm, g', frame='global wing frame', panels=res, neighbour_overlap=ov,
               note='solid_bodies counts positive-volume shells; channel_cavities are the enclosed rod channels (closed voids)'),
          open(f'{L.PARTS}/revC_panels.json', 'w'), indent=1)
