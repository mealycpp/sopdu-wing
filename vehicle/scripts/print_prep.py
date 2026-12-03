"""Rev D vehicle print prep: every printed vehicle part oriented on the P1S bed (256 x 256 x 256), centred at (128,128),
min Z = 0 -> vehicle/stl/print/<group>/*.stl + vehicle/stl/print_report.json. Drive orientations from 07; body shells
upright (x vertical, coupler/aft end on the bed, 08 practice); mounts flat on their drive-Y face; stand parts by
max first-layer contact among the 6 axis orientations."""
import os, json, math, numpy as np, trimesh, sys
V = '/home/rscl/sopdu-wing/vehicle'; OUT = f'{V}/stl/print'
Rx = lambda d: trimesh.transformations.rotation_matrix(math.radians(d), [1, 0, 0])
Ry = lambda d: trimesh.transformations.rotation_matrix(math.radians(d), [0, 1, 0])
I_W = json.load(open(f'{V}/body/body_geom.json'))['I_W']
DRIVE_OR = {'gear_final_A': Rx(90), 'gear_final_B': Rx(90), 'compound_1': Rx(90), 'compound_2': Rx(90), 'crank_web_A': Rx(-90), 'crank_web_B': Rx(-90),
            'pushrod_A': Ry(-90), 'pushrod_B': Ry(90), 'plate_front': Rx(90), 'plate_aft': Rx(-90), 'motor_plate': Rx(90)}
DRIVE_NOTE = {'gear': 'PAHT-CF dried 80 C 8-12 h, hardened 0.4 nozzle, 0.12-0.16 layer, 100 % infill; web on the bed; ream bores',
              'compound': 'PAHT-CF dried, 100 % infill, 0.12-0.16 layer; big-gear web on the bed; ream bores',
              'crank': 'PAHT-CF, web on the bed, 100 %', 'pushrod': 'PAHT-CF on edge, 100 %; ream the 9.05 seat and 2.1 pin hole',
              'plate': 'PAHT-CF, outer face on the bed, 1.6 mm = 4 walls solid', 'motor': 'PAHT-CF flat, 100 %'}
BODY_NOTE = {'body_chassis': 'PETG-CF 0.42 single-wall lattice, upright, aft coupler (x 70) on the bed; 3 mm brim; cover with Oralight after bonding the mounts',
             'body_canopy': 'PETG 0.42 lattice, upright, aft edge on the bed', 'body_head': 'PETG 0.42, upright, coupler end on the bed (beak up)',
             'body_tailcone': 'PETG 0.42 lattice, upright, coupler end (x 60) on the bed', 'drive_mount': 'PETG-CF, flat on its drive-Y face, 100 %; incidence built in'}
def place(m):
    m.apply_translation([128 - m.bounds[:, 0].mean(), 128 - m.bounds[:, 1].mean(), -m.bounds[0, 2]]); return m
def contact(m):
    fz = m.triangles[:, :, 2].max(axis=1) < 1e-3; return float(m.area_faces[fz].sum())
def best_axis(m):
    best = None
    for R in (np.eye(4), Rx(90), Rx(-90), Rx(180), Ry(90), Ry(-90)):
        q = place(m.copy().apply_transform(R)); ext = q.bounds[1] - q.bounds[0]
        ok = ext[0] <= 250 and ext[1] <= 250 and ext[2] <= 250
        sc = (ok, contact(q)); 
        if best is None or sc > best[0]: best = (sc, q)
    return best[1]
rep = {}
def emit(group, name, m, note):
    os.makedirs(f'{OUT}/{group}', exist_ok=True); m.export(f'{OUT}/{group}/{name}.stl')
    ext = m.bounds[1] - m.bounds[0]
    rep[f'{group}/{name}'] = dict(bed_extent_mm=np.round(ext, 1).tolist(), fits_P1S_256=bool(np.all(ext <= 256)), within_240=bool(ext[0] <= 240 and ext[1] <= 240 and ext[2] <= 240),
                                 first_layer_mm2=round(contact(m), 1), watertight=bool(m.is_watertight), note=note)
for f in sorted(os.listdir(f'{V}/drive/stl')):
    n = f[:-4]; m = trimesh.load(f'{V}/drive/stl/{f}')
    emit('drive', n, place(m.apply_transform(DRIVE_OR.get(n, Rx(90)))), DRIVE_NOTE[next(k for k in DRIVE_NOTE if n.startswith(k))])
for f in sorted(os.listdir(f'{V}/body/stl')):
    n = f[:-4]; m = trimesh.load(f'{V}/body/stl/{f}')
    if n.startswith('drive_mount'):
        iw = float(n.split('_i')[-1]); c, s = math.cos(math.radians(iw)), math.sin(math.radians(iw))
        R = np.eye(4); R[:3, :3] = np.array([[0, 1, 0], [c, 0, -s], [s, 0, c]])      # body -> drive frame (X lat, Y aft, Z up) ...
        m.apply_transform(R); m.apply_transform(Rx(90))                              # ... drive-Y face down
        if contact(place(m.copy())) < 50: m.apply_transform(Rx(180))
        emit('body', n, place(m), BODY_NOTE['drive_mount'])
    else:
        m.apply_transform(Ry(-90) if n in ('body_chassis', 'body_canopy', 'body_tailcone') else Ry(90))   # aft end down (x -> -z) / head: beak up
        emit('body', n, place(m), BODY_NOTE[n])
for f in sorted(os.listdir(f'{V}/stand/stl')):
    if 'assembly' in f: continue
    n = f[:-4]; emit('stand', n, best_axis(trimesh.load(f'{V}/stand/stl/{f}')), 'improve/10_stand settings (PETG-CF), rev D YP 40.09')
json.dump(rep, open(f'{V}/stl/print_report.json', 'w'), indent=1)
for k, v in rep.items(): print(k, v['bed_extent_mm'], 'fits' if v['fits_P1S_256'] else 'NO FIT', 'contact', v['first_layer_mm2'], 'wt', v['watertight'])
