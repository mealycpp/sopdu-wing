"""choose the rectrix-ray fan: focus + targets so every membrane cell spans <= 30 mm (rev C rule)."""
import numpy as np, math
from shapely.geometry import LineString, Point, box, Polygon
from shapely.ops import unary_union
from shapely import maximum_inscribed_circle
def layout(OUT, XH, S, focus, spacing, rim_w=0.9, vein_w=2.1, tube_x1=148.0, clear=3.0):
    inner = OUT.buffer(-(rim_w + clear))
    ring = LineString(OUT.exterior.coords)
    # aft boundary: walk the outline from the notch start (min X at Y>0 aft of hinge) around the TE and tip to the LE tip
    coords = np.asarray(OUT.exterior.coords)
    # parametrise by angle seen from the focus: targets = boundary points spaced `spacing` along the far boundary
    fx, fy = focus
    far = []
    for s_ in np.linspace(0, ring.length, 4000, endpoint=False):
        p = ring.interpolate(s_); d = np.array([p.x - fx, p.y - fy]); n = np.linalg.norm(d)
        ln = LineString([(fx, fy), (p.x + d[0] / n * 0.01, p.y + d[1] / n * 0.01)])
        # far side = the ray from the focus exits the polygon here (point is the last boundary hit)
        far.append((s_, p, math.atan2(d[1], d[0])))
    # keep boundary points that are "exits": point beyond which the ray leaves OUT
    ex = []
    for s_, p, a in far:
        q = Point(p.x + math.cos(a) * 0.5, p.y + math.sin(a) * 0.5)
        r = Point(p.x - math.cos(a) * 0.5, p.y - math.sin(a) * 0.5)
        if (not OUT.contains(q)) and OUT.contains(r): ex.append((s_, p, a))
    # walk exits in angle order, place targets every `spacing` mm of boundary
    ex.sort(key=lambda t: t[2])
    tg, last = [], None
    for s_, p, a in ex:
        if last is None or p.distance(last) >= spacing:
            tg.append((p, a)); last = p
    rays = []
    for p, a in tg[1:]:
        d = np.array([math.cos(a), math.sin(a)])
        ln = LineString([(fx, fy), (p.x + d[0] * 5, p.y + d[1] * 5)])
        seg = ln.intersection(inner)
        if seg.is_empty: continue
        if seg.geom_type != 'LineString': seg = max(seg.geoms, key=lambda g: g.length)
        if seg.length < 30: continue
        rays.append(np.asarray(seg.coords))
    bands = [LineString(r).buffer(vein_w / 2, cap_style=2) for r in rays]
    cells = OUT.buffer(-rim_w).difference(unary_union(bands + [box(0, -1.5, tube_x1, 1.5)]))
    spans = sorted([2 * maximum_inscribed_circle(c, 0.05).length for c in getattr(cells, 'geoms', [cells]) if c.area > 1], reverse=True)
    return rays, spans
