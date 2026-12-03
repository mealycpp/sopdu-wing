import sys, json
sys.path.insert(0, '/home/rscl/sopdu-wing/parts')
src = open('/home/rscl/sopdu-wing/improve/14_fatigue/fit_fe.py').read().split('\nout = {}')[0]
ns = {}; exec(compile(src, 'fit_fe_defs', 'exec'), ns)
GR, shapely = ns['GR'], ns['shapely']
from shapely.geometry import Polygon
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = '/home/rscl/sopdu-wing/improve/14_fatigue'
F1, F3 = json.load(open(f'{H}/fit_fe.json')), json.load(open(f'{H}/fit_fe3.json'))
base = ns['profile']()
wedge = Polygon([(16, GR.F_Z0), (40, GR.SOCK_ZB - 0.6), (40, GR.SOCK_ZT + 0.6), (16, GR.F_Z1)])
tw = shapely.union_all([base, wedge.intersection(GR.sbox(GR.F_X0, GR.F_Z0, GR.F_X1, GR.F_Z1))]).difference(GR.fitting_holes_2d())
fig, ax = plt.subplots(2, 1, figsize=(11, 5.6))
for a, p, key, t in ((ax[0], base, F1['base_cruise'], 'as shipped (rev C): hot spot = shoulder where the body steps down to the socket'),
                     (ax[1], tw, F3['taper16.0_0.6_cruise'], 'tweak: shoulder tapered from X 16 to the socket end, socket walls +0.6 (+0.3 g)')):
    for P in getattr(p, 'geoms', [p]):
        a.fill(*P.exterior.xy, fc='#cfd3e6', ec='k', lw=0.6)
        for i in P.interiors: a.fill(*i.xy, fc='w', ec='k', lw=0.6)
    h = key['hot']; a.plot(*h['x'], 'r*', ms=13)
    a.annotate(f"cruise hot spot: {h['s_down']:+.1f} / {h['s_up']:+.1f} MPa (amp {h['amp']:.1f})", h['x'], (h['x'][0] - 12, 13.5), color='r', fontsize=9,
               arrowprops=dict(arrowstyle='->', color='r'))
    a.set_aspect('equal'); a.set_ylim(-3, 16); a.set_title(t, fontsize=9); a.set_xlabel('X mm (pivot at 0, socket X 8-40)'); a.set_ylabel('Z mm')
plt.tight_layout(); plt.savefig(f'{H}/root_fitting_hotspot.png', dpi=110)
