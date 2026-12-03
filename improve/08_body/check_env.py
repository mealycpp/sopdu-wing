import numpy as np, gen_body as G
from shapely.geometry import Polygon, box as sbox
def check(name, env, off=G.T_CHASSIS):
    worst = (1e9, None)
    for x in np.arange(env["x"][0], env["x"][1] + 0.01, 1.0):
        P = Polygon(G.section_pts(x, off))
        R = sbox(-env["yh"], env["z"][0], env["yh"], env["z"][1])
        if not P.contains(R):
            d = -R.difference(P).area
        else:
            d = P.exterior.distance(R)
        if d < worst[0]:
            worst = (d, x)
    print(f"{name:8s} worst margin {worst[0]:7.2f} at x={worst[1]}")
for n, e in (("drive", G.DRIVE), ("batt", G.BATT), ("fc", G.FC),
             ("b650", dict(x=(G.BATT['x'][0], G.BATT['x'][0] + 57), yh=15.5, z=(G.BATT_DECK_Z, G.BATT_DECK_Z + 12))),
             ("b450L", dict(x=(G.BATT['x'][0], G.BATT['x'][0] + 62.5), yh=8.1, z=(G.BATT_DECK_Z, G.BATT_DECK_Z + 14.7)))):
    check(n, e)
