"""02_rims verification: (1) baseline copy == shared parts/ STLs (volume + symmetric difference), (2) every variant's rods/
bosses/holes/pauses are identical to the shared rev C.3 *_rods.json (rod cut list untouched), (3) variant is a subset of
baseline (only material removed -> every clearance to root rib / collars / tip plug / neighbour panels preserved),
(4) slice/pause checks from check_revC_panels (gen/out_<v>/revC_panels.json), (5) exact grams. Writes verify.json."""
import sys, json
sys.path.insert(0, '/home/rscl/sopdu-wing')
import numpy as np, trimesh, manifold3d as m3
import wingspec as W
H = '/home/rscl/sopdu-wing/improve/02_rims'; SH = '/home/rscl/sopdu-wing/parts'
def man(f):
    t = trimesh.load(f, force='mesh')
    return m3.Manifold(m3.Mesh(np.asarray(t.vertices, np.float32), np.asarray(t.faces, np.uint32)))
CH = ['floor_solid_under_channels', 'channel_void_at_p1_plus', 'channel_open_below_p2', 'roof_gap_p2_plus_0_1', 'roof_gap_p2_plus_0_3']
HW = {k: man(f'{SH}/{k}.stl') for k in ('root_rib', 'collar_1', 'collar_2', 'collar_3', 'spar_tip_plug')}
out = {}
base = {p: man(f'{H}/gen/out_baseline/{p}.stl') for p in ('P1', 'P2', 'P3', 'P4')}
for p in base:
    s = man(f'{SH}/{p}.stl')
    out.setdefault('baseline_vs_shared', {})[p] = dict(vol_copy=round(base[p].volume(), 2), vol_shared=round(s.volume(), 2),
                                                        symdiff_mm3=round((base[p] - s).volume() + (s - base[p]).volume(), 3))
for v in ('baseline', 'm_rim_joint', 'm_rim_free', 'm_le', 'm_solar', 'm_barbs', 'm_stub', 'rec', 'max'):
    P = json.load(open(f'{H}/gen/out_{v}/revC_panels.json'))
    r = dict(panels={}, total_g=0.0)
    for p in ('P1', 'P2', 'P3', 'P4'):
        Jv = json.load(open(f'{H}/gen/out_{v}/{p}_rods.json')); Js = json.load(open(f'{SH}/{p}_rods.json'))
        same = all(Jv[k] == Js[k] for k in ('pause1_z', 'pause2_z', 'vein_top_z', 'bosses', 'holes', 'fabric_area_mm2')) and \
            [(a['label'], a['cut_length'], a['path']) for a in Jv['rods']] == [(a['label'], a['cut_length'], a['path']) for a in Js['rods']] and \
            Jv['wrap']['segments'] == Js['wrap']['segments']
        m = man(f'{H}/gen/out_{v}/{p}.stl')
        ck = P['panels'][p]['checks']
        r['panels'][p] = dict(mass_g=round(m.volume() * W.TPU_DENSITY, 3), rods_bosses_holes_fabric_wrap_identical=bool(same),
                              added_vs_baseline_mm3=round((m - base[p]).volume(), 4),
                              removed_vs_baseline_mm3=round((base[p] - m).volume(), 1),
                              hw_interference_mm3={k: round((m ^ h).volume(), 3) for k, h in HW.items() if (m ^ h).volume() > 1e-6},
                              watertight=P['panels'][p]['watertight'], solid_bodies=P['panels'][p]['solid_bodies'],
                              channel_cavities=P['panels'][p]['channel_cavities'],
                              slice_checks_pass=all(ck[c] == 0 for c in CH) and ck['wall_present_below_p2_frac'] == 1.0,
                              off_layer_z=ck['off_layer_z'], fits_240=P['panels'][p]['fits_240'])
        r['total_g'] += m.volume() * W.TPU_DENSITY
    r['total_g'] = round(r['total_g'], 3)
    r['neighbour_overlap'] = P['neighbour_overlap']
    out[v] = r
for v in out:
    if v == 'baseline_vs_shared': continue
    out[v]['saved_g'] = round(out['baseline']['total_g'] - out[v]['total_g'], 3)
json.dump(out, open(f'{H}/verify.json', 'w'), indent=1)
print('baseline vs shared', out['baseline_vs_shared'])
for v, r in out.items():
    if v == 'baseline_vs_shared': continue
    pp = r['panels']
    print(f"{v:12s} total {r['total_g']:.3f} saved {r['saved_g']:.3f} | ", {p: (x['mass_g'], x['rods_bosses_holes_fabric_wrap_identical'], x['added_vs_baseline_mm3'],
          x['slice_checks_pass'], x['solid_bodies'], x['watertight'], x['hw_interference_mm3']) for p, x in pp.items()})
