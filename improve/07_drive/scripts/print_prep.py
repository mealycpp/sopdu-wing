"""Orient every part for the P1S (256 mm bed) with its flat face down; report first-layer contact and footprint."""
import os, json, math, numpy as np, trimesh
HERE = os.path.dirname(os.path.abspath(__file__)); STL = os.path.join(HERE, '..', 'stl'); PRN = os.path.join(HERE, '..', 'print')
os.makedirs(PRN, exist_ok=True)
Rx = lambda d: trimesh.transformations.rotation_matrix(math.radians(d), [1, 0, 0])
Ry = lambda d: trimesh.transformations.rotation_matrix(math.radians(d), [0, 1, 0])
ORIENT = {'gear_final_A': Rx(90), 'gear_final_B': Rx(90), 'compound_1': Rx(90), 'compound_2': Rx(90),
          'crank_web_A': Rx(-90), 'crank_web_B': Rx(-90), 'pushrod_A': Ry(-90), 'pushrod_B': Ry(90),
          'plate_front': Rx(90), 'plate_aft': Rx(-90), 'motor_plate': Rx(90)}
NOTE = {'compound': '100% infill (or 6 walls + 60% gyroid), 0.12-0.16 layer, hardened 0.4 nozzle, PAHT-CF dried; big gear web on the bed; ream bores', 'gear': '100% infill (or 6 walls + 60% gyroid), 0.12-0.16 layer, hardened 0.4 nozzle, PAHT-CF dried 80 C 8-12 h; ream bores',
        'plate': '4 walls, 40% gyroid, 0.2 layer, PAHT-CF; outer face on the bed',
        'pushrod': 'on edge, 100% infill, PAHT-CF; ream the 9.05 seat and the 2.1 pin hole',
        'crank': 'web on the bed, 100% infill, PAHT-CF', 'standoff': 'upright, PETG-CF, 3 walls', 'motor_plate': 'flat, PAHT-CF, 4 walls 40% gyroid', 'motor_tube': 'upright, PETG-CF'}
out = {}
for f in sorted(os.listdir(STL)):
    if not f.endswith('.stl'): continue
    n = f[:-4]; m = trimesh.load(os.path.join(STL, f))
    m.apply_transform(ORIENT.get(n, Rx(90)))
    m.apply_translation([128 - m.bounds[:, 0].mean(), 128 - m.bounds[:, 1].mean(), -m.bounds[0, 2]])
    m.export(os.path.join(PRN, f))
    fz = m.triangles[:, :, 2].max(axis=1) < 1e-3
    contact = float(m.area_faces[fz].sum())
    ext = m.bounds[1] - m.bounds[0]
    key = next((k for k in NOTE if n.startswith(k)), 'plate')
    out[n] = dict(footprint_mm=np.round(ext[:2], 1).tolist(), height_mm=round(float(ext[2]), 1), first_layer_mm2=round(contact, 1),
                  fits_240=bool(ext[0] <= 240 and ext[1] <= 240), note=NOTE[key])
    print(n, out[n])
json.dump(out, open(os.path.join(HERE, '..', 'print_report.json'), 'w'), indent=1)
