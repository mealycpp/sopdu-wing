"""Verify the merge recipe: wingspec + revC4 block, merge/panel_lib.py, the UNCHANGED shipped
gen_P1..P4.py -> build/MERGE/*.stl; compare volumes with build/REC (candidate harness)."""
import sys, types, runpy, json
sys.path.insert(0, '/home/rscl/sopdu-wing')
import wingspec as W
exec(open('/home/rscl/sopdu-wing/improve/01_bosses/merge/wingspec_revC4_block.py').read(), W.__dict__)
sys.path.insert(0, '/home/rscl/sopdu-wing/improve/01_bosses/merge')
import panel_lib
panel_lib.PARTS = '/home/rscl/sopdu-wing/improve/01_bosses/build/MERGE'
sys.modules['panel_lib'] = panel_lib
import trimesh
for n in (1, 2, 3, 4):
    runpy.run_path(f'/home/rscl/sopdu-wing/parts/gen_P{n}.py', run_name='__main__')
for p in ('P1', 'P2', 'P3', 'P4'):
    a = trimesh.load(f'/home/rscl/sopdu-wing/improve/01_bosses/build/MERGE/{p}.stl')
    b = trimesh.load(f'/home/rscl/sopdu-wing/improve/01_bosses/build/REC/{p}.stl')
    ja = json.load(open(f'/home/rscl/sopdu-wing/improve/01_bosses/build/MERGE/{p}_rods.json'))
    jb = json.load(open(f'/home/rscl/sopdu-wing/improve/01_bosses/build/REC/{p}_rods.json'))
    print(p, 'MERGE', round(a.volume, 2), 'REC', round(b.volume, 2), 'watertight', a.is_watertight,
          'bosses equal', ja['bosses'] == jb['bosses'], 'cuts equal', [r['cut_length'] for r in ja['rods']] == [r['cut_length'] for r in jb['rods']])
