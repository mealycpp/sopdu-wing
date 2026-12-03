"""Build sim/index.html (SOPDU wing simulator) from the current parts and spec.

Reads (read-only): wingspec.py, parts/P1..P4.stl, parts/P*_rods.json, parts/revC_panels.json,
parts/root_fitting.stl, root_rib.stl, collars_all.stl, spar_tip_plug.stl.
Writes: sim/index.html (self-contained: model.js + data + base64 GLB inlined), sim/build_data.json.

The "rev C (current)" preset is derived here from the rods json: rodded vein roots and rod
diameters, the P4 finger geometry and rod fraction (if the P4 json carries finger_len /
finger_root_x / finger_tip_x -> spanwise finger model, else chordwise strips), panel TPU mass.
Usage:  python3 sim/build.py            (about 20 s)
"""
import sys, os, re, json, base64, math, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
import wingspec as W

P = os.path.join(ROOT, 'parts')
RHO_CF = 1.55e-3


def extract_data():
    rods, roots, droot = [], [], []
    p4notes = {}
    for name in ('P1', 'P2', 'P3', 'P4'):
        J = json.load(open(os.path.join(P, f'{name}_rods.json')))
        notes = J.get('notes', {}) or {}
        if name == 'P4':
            p4notes = notes
        for r in J['rods']:
            lab = r['label']
            rods.append(dict(panel=name, label=lab, d=float(r['d']), cut=float(r.get('cut_length', r.get('length', 0))),
                             length=float(r.get('length', 0)), root=r.get('root', '')))
            m = re.search(r'-v(\d+(?:\.\d+)?)$', lab)
            geq = {g['label']: g['equiv_root'] for g in (notes.get('gull') or {}).get('rods', [])}
            if m:
                roots.append(float(m.group(1))); droot.append(float(r['d']))
            elif lab in geq:          # rev D gull-tip fan / lead rods: equivalent 14-deg grid root
                roots.append(float(geq[lab])); droot.append(float(r['d']))
            elif lab.endswith('-base'):
                roots.append(float(notes.get('base_root', 458.0))); droot.append(float(r['d']))
    order = np.argsort(roots)
    roots = [roots[i] for i in order]; droot = [droot[i] for i in order]
    p4 = [r for r in rods if r['panel'] == 'P4']
    tipD = max(r['d'] for r in p4) if p4 else 0.7
    fingers = None
    if all(k in p4notes for k in ('finger_len', 'finger_root_x', 'finger_tip_x')):
        fingers = dict(len=p4notes['finger_len'], rootX=p4notes['finger_root_x'], tipX=p4notes['finger_tip_x'])
    frac = float(p4notes.get('finger_rod_frac', getattr(W, 'FINGER_ROD_FRAC', 1.0)))
    try:
        PJ = json.load(open(os.path.join(P, 'revC_panels.json')))
        tpu_g = sum(v['mass_g'] for v in PJ['panels'].values()); rev = PJ.get('rev', W.REV)
        tpu_by = {k: v['mass_g'] for k, v in PJ['panels'].items()}
    except Exception:
        tpu_g, rev, tpu_by = 23.1, W.REV, {}
    revs = re.findall(r'^# REV ([A-Z](?:\.\d+)?)\b', open(os.path.join(ROOT, 'wingspec.py')).read(), re.M)
    if revs: rev = revs[-1]          # latest REV block in wingspec.py (e.g. C.2)
    rod_g = sum(RHO_CF * math.pi / 4 * r['d'] ** 2 * r['cut'] for r in rods)
    sleeve_A = (math.pi * ((W.SLEEVE_BORE / 2 + W.SLEEVE_WALL) ** 2 - (W.SLEEVE_BORE / 2) ** 2)
                + (2 * (W.SLEEVE_BORE / 2 + W.SLEEVE_WALL) ** 2 - math.pi * (W.SLEEVE_BORE / 2 + W.SLEEVE_WALL) ** 2 / 2))
    gull = bool(p4notes.get('gull'))
    if gull:      # rev D: gull planform sampled every 2.5 mm (chord = TE - LE) + LE table (analysis/revD_twist.py uses the same)
        PX = np.arange(40.0, 590.0 + 1e-9, 2.5)
        plan = dict(planX=[float(x) for x in PX], planC=[float(W.chord(x)) for x in PX],
                    leX=[float(x) for x in PX], leY=[float(W.leading_edge_y(x)) for x in PX])
    else:
        plan = dict(planX=[float(v) for v in W._PLAN_X], planC=[float(v) for v in W._PLAN_C])
    return dict(
        rev=rev, built=time.strftime('%Y-%m-%d %H:%M'),
        geo=dict(**plan, membraneY0=float(W.MEMBRANE_Y0),
                 sweepDeg=float(W.VEIN_SWEEP_DEG), fabricGsm=float(W.FABRIC_GSM), sparZ=float(W.SPAR_Z),
                 tpuDensity=float(W.TPU_DENSITY), sleeveLM=sleeve_A * W.TPU_DENSITY * 0.3,
                 doublerX1=float(getattr(W, 'SPAR_DOUBLER_X1', 310.0)),
                 coreX0=float(getattr(W, 'SPAR_CORE_X0', 0.0)), sparX1=float(W.SPAR_X1)),
        rootK=dict(window=[float(getattr(W, 'ROOT_K_DBL', 0)), float(getattr(W, 'ROOT_K_TUBE', 0))],
                   tpu=[float(v) for v in getattr(W, 'ROOT_K_TPU_ONLY', (0, 0))], split=312.5),
        gull=p4notes.get('gull'),
        channelClear=float(getattr(W, 'CHANNEL_CLEAR', 0.10)), channelWall=float(getattr(W, 'CHANNEL_WALL', 0.45)),
        roots=roots, dOfRoot=droot, tipModel='fingers' if fingers else ('gull' if gull else 'strips'), tipD=tipD,
        fingers=fingers, fingerFrac=frac, tpu_g=tpu_g, tpu_by_panel=tpu_by, rod_g=rod_g,
        rods=[{k: r[k] for k in ('panel', 'label', 'd', 'cut')} for r in rods])


# ------------------------------------------------------------------ geometry
def build_glb():
    import trimesh
    from shapely.geometry import Polygon
    from shapely.ops import unary_union

    def tube(path_xy, z, d):
        pts = [np.array([p[0], p[1], z]) for p in path_xy]
        pts = pts[::max(1, len(pts) // 14)] + [pts[-1]]
        parts = []
        for a, b in zip(pts[:-1], pts[1:]):
            if np.linalg.norm(b - a) < 1e-6: continue
            parts.append(trimesh.creation.cylinder(radius=d / 2, segment=[a, b], sections=6))
        return trimesh.util.concatenate(parts)

    def fabric(mesh):
        tri = mesh.triangles[:, :, :2]
        polys = [Polygon(t) for t in tri if Polygon(t).area > 1e-6]
        u = unary_union(polys).buffer(0.3).buffer(-0.3)
        big = max(getattr(u, 'geoms', [u]), key=lambda g: g.area)
        poly = Polygon(big.exterior).simplify(0.5)
        v2, f = trimesh.creation.triangulate_polygon(poly)
        v = np.column_stack([v2, np.full(len(v2), W.FABRIC_Z)])
        v, f = trimesh.remesh.subdivide_to_size(v, f, max_edge=14.0)
        return trimesh.Trimesh(v, f)

    cats = {'tpu': [], 'fabric': [], 'rods': [], 'spar': [], 'rigid': []}
    for name in ('P1', 'P2', 'P3', 'P4'):
        m = trimesh.load(os.path.join(P, f'{name}.stl'))
        m.merge_vertices()
        cats['tpu'].append(m)
        cats['fabric'].append(fabric(m))
        J = json.load(open(os.path.join(P, f'{name}_rods.json')))
        for r in J['rods']:
            cats['rods'].append(tube(r['path'], r.get('z', 1.0), r['d']))
    for name in ('root_fitting', 'root_rib', 'collars_all', 'spar_tip_plug'):
        fn = os.path.join(P, f'{name}.stl')
        if os.path.exists(fn):
            cats['rigid'].append(trimesh.load(fn))
    z = W.SPAR_Z
    cats['spar'].append(trimesh.creation.cylinder(radius=W.SPAR_OD / 2, segment=[[getattr(W, 'SPAR_CORE_X0', W.SPAR_X0), 0, z], [W.SPAR_X1, 0, z]], sections=20))   # rev D T1: 4/2.5 from X 270
    cats['spar'].append(trimesh.creation.cylinder(radius=getattr(W, 'SPAR_DOUBLER_OD', 6.0) / 2,
                        segment=[[getattr(W, 'SPAR_DOUBLER_X0', 8.0), 0, z], [getattr(W, 'SPAR_DOUBLER_X1', 310.0), 0, z]], sections=20))
    scene = trimesh.Scene(); stats = {}
    for cat, lst in cats.items():
        if not lst: continue
        m = trimesh.util.concatenate(lst)
        if cat in ('tpu', 'rigid') and len(m.faces) > 60000:
            try:
                m = m.simplify_quadric_decimation(face_count=60000)
            except Exception as e:
                print('decimation skipped', cat, e)
        m.visual = trimesh.visual.ColorVisuals(m)
        stats[cat] = len(m.faces)
        scene.add_geometry(m, node_name=cat, geom_name=cat)
    glb = scene.export(file_type='glb')
    return glb, stats


def seal_uri():   # RSCL lab seal (header + favicon); the 192 px PNG keeps the page small
    fn = os.path.join(HERE, 'assets', 'rscl_logo_192.png')
    return 'data:image/png;base64,' + base64.b64encode(open(fn, 'rb').read()).decode() if os.path.exists(fn) else 'data:,'


def main():
    t0 = time.time()
    data = extract_data()
    sw = os.path.join(HERE, 'sweep.json')   # operating-point sweep summary (python3 sim/sweep.py --run)
    if os.path.exists(sw):
        S = json.load(open(sw))
        data['sweep'] = {k: S[k] for k in ('recommended', 'recommended_rule', 'counts', 'min_stall_feasible_normal', 'drag_model', 'grid', 'n_points', 'layout')}
        data['sweep']['top_normal'] = S['top_normal'][:4]; data['sweep']['top_les'] = S['top_les'][:4]
        if 'feather' in S:
            data['sweep']['feather'] = {k: S['feather'][k] for k in ('recommended', 'counts', 'model')}
    json.dump(data, open(os.path.join(HERE, 'build_data.json'), 'w'), indent=1)
    glb, stats = build_glb()
    tpl = open(os.path.join(HERE, 'template.html')).read()
    model = open(os.path.join(HERE, 'model.js')).read()
    bird = open(os.path.join(HERE, 'bird.js')).read()
    html = (tpl.replace('/*__MODEL__*/', model).replace('/*__BIRD__*/', bird)
               .replace('"__DATA__"', json.dumps(data, separators=(',', ':')))
               .replace('__GLB__', base64.b64encode(glb).decode())
               .replace('__SEAL__', seal_uri()))
    out = os.path.join(HERE, 'index.html')
    open(out, 'w').write(html)
    print(f'rev {data["rev"]}: {len(data["roots"])} rodded roots, tip model {data["tipModel"]}, finger frac {data["fingerFrac"]}, '
          f'TPU {data["tpu_g"]:.2f} g, rods {data["rod_g"]:.2f} g')
    print('faces', stats, f'GLB {len(glb)/1e6:.2f} MB, page {len(html)/1e6:.2f} MB -> {out}  ({time.time()-t0:.1f} s)')


if __name__ == '__main__':
    main()
