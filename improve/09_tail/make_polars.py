"""wing_polars.json: cycle-averaged wing lift/moment at the six operating points (runs wing_moments.js)."""
import json, subprocess
ops = [(12, 20, 3.5), (11, 15, 3.75), (10, 17.5, 3.0), (9, 15, 3.0), (8, 15, 3.0), (7, 15, 3.5)]
pts = [[V, a, f, al] for V, a, f in ops for al in [x * 0.5 for x in range(0, 37)]]
out = subprocess.run(['/opt/node22/bin/node', 'wing_moments.js', json.dumps(pts)], capture_output=True, text=True, check=True,
                     cwd='/home/rscl/sopdu-wing/improve/09_tail').stdout
json.dump(dict(ops=ops, points=json.loads(out)), open('/home/rscl/sopdu-wing/improve/09_tail/wing_polars.json', 'w'))
