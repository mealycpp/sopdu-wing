import json, numpy as np, run as R, materials as MT
out = []
for lab, kw, mod in [('V1 nominal (rigid junction)', dict(junction='rigid'), None),
                     ('V1 hinge junction (finger rod butts, TPU 1.5 mm)', dict(junction='hinge'), None),
                     ('V1 no barbs', dict(junction='rigid'), 'nobarb'),
                     ('V1 rims x0.01', dict(junction='rigid'), 'norim'),
                     ('V1 E_TPU 9.2', dict(junction='rigid', E_tpu=9.2), None),
                     ('V0 E_TPU 60', dict(E_tpu=60.0), None)]:
    G, M, mat = R.build('P4', **kw)
    if mod == 'nobarb':
        mat['beams']['barb'] = {k: v * 1e-4 for k, v in mat['beams']['barb'].items()}
    if mod == 'norim':
        mat['beams']['rim'] = {k: v * 1e-2 for k, v in mat['beams']['rim'].items()}
    Md, d, res = R.run_case(G, M, mat, 'B', 'cruise', coupled_too=False, lock=lab.startswith('V1'))
    r = dict(label=lab, theta=[round(s['theta_deg'], 1) if s else None for s in res['stations']],
             tips={k: round(v.get('w', v.get('w_tip', 0)), 1) for k, v in res['tips'].items()})
    print(r); out.append(r)
# P3 without the LE strip / with rims removed, and P3 rims-only effect
for lab, mod in [('P3 rims x0.01', 'norim'), ('P3 LE strip x0.01 (bosses only, case A)', 'nole')]:
    G, M, mat = R.build('P3')
    key = 'rim' if mod == 'norim' else 'le_strip'
    mat['beams'][key] = {k: v * 1e-2 for k, v in mat['beams'][key].items()}
    Md, d, res = R.run_case(G, M, mat, 'B' if mod == 'norim' else 'A', 'cruise', coupled_too=False)
    r = dict(label=lab, theta=[round(s['theta_deg'], 2) for s in res['stations']], wle=[round(s['w_le'], 2) for s in res['stations']],
             tips={k: round(v['w'], 2) for k, v in res['tips'].items()})
    print(r); out.append(r)
json.dump(out, open('extras.json', 'w'), indent=1)
