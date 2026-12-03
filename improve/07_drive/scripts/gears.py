"""Involute spur gears by rack generation (shapely), profile shift, backlash; Lewis data; working centre distance."""
import math, numpy as np, shapely
from shapely.geometry import Polygon, Point
from shapely import affinity
PA = math.radians(20.0)
def inv(a): return math.tan(a) - a
def working_cd(m, z1, z2, x1, x2):
    if abs(x1 + x2) < 1e-9: return m * (z1 + z2) / 2
    t = inv(PA) + 2 * math.tan(PA) * (x1 + x2) / (z1 + z2)
    lo, hi = 0.0, 1.2
    for _ in range(80):
        mid = (lo + hi) / 2
        if inv(mid) < t: lo = mid
        else: hi = mid
    return m * (z1 + z2) / 2 * math.cos(PA) / math.cos(lo)
def tip_r(m, z, x): return m * (z / 2 + 1 + x)
def root_r(m, z, x): return m * (z / 2 - 1.25 + x)
def gear_profile(m, z, x=0.0, bl=0.15, steps=160, tip_relief=0.0):
    """2-D outline (shapely Polygon) centred at origin; tooth 0 centred on +X axis.
    bl = total backlash allowance (mm at the pitch line) taken out of this gear's tooth."""
    rp = m * z / 2; vp = rp + x * m
    ra = tip_r(m, z, x) - tip_relief
    h_c = 1.25 * m                      # cutter addendum (gear dedendum)
    def cutter(u0):
        half_p = math.pi * m / 4 + bl / 2
        t = math.tan(PA)
        vb, vt = vp - h_c, vp + 2.5 * m
        return [(u0 - (half_p - (vp - vb) * t), vb), (u0 + (half_p - (vp - vb) * t), vb),
                (u0 + half_p + (vt - vp) * t, vt), (u0 - half_p - (vt - vp) * t, vt)]
    # cut the space centred at angle pi/z (between tooth 0 and tooth 1): rack tooth at u=0 when phi=0, space on +Y side
    phimax = (7 * m) / rp
    polys = []
    for ph in np.linspace(-phimax, phimax, steps):
        pts = []
        for (u, v) in cutter(rp * ph):
            # rack frame: tangent u along +Y-ish at angle 0 direction (radial = +X). point at (v, u) then rotate by -ph
            X, Y = v, u
            c, s = math.cos(-ph), math.sin(-ph)
            pts.append((X * c - Y * s, X * s + Y * c))
        polys.append(Polygon(pts))
    space = shapely.union_all(polys)
    space = affinity.rotate(space, 180.0 / z, origin=(0, 0))
    blank = Point(0, 0).buffer(ra, 4 * z if z > 30 else 128)
    spaces = shapely.union_all([affinity.rotate(space, 360.0 * k / z, origin=(0, 0)) for k in range(z)])
    g = blank.difference(spaces)
    return g.simplify(0.004)
LEWIS = [(12, .245), (13, .261), (14, .277), (15, .290), (16, .296), (17, .303), (18, .309), (19, .314), (20, .322), (21, .328),
         (22, .331), (24, .337), (26, .346), (28, .353), (30, .359), (34, .371), (38, .384), (43, .397), (50, .409), (60, .422),
         (75, .435), (100, .447), (150, .460)]
def lewis_Y(z): return float(np.interp(z, [a for a, _ in LEWIS], [b for _, b in LEWIS]))   # Shigley Table 14-2, 20 deg full depth
