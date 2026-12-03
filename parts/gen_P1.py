"""Feather panel P1 (root panel, X 41.6..180+skew) -- SOPDU bionic-bird wing, REV C.
All numbers come from wingspec.py; exported in the GLOBAL wing frame.

Rev C: enclosed rod channels (pause 1 Z 0.4 fabric, pause 2 Z 1.6 rods, vein top 2.0),
outboard joint skewed parallel to the veins (x = 180 + s(y)), vein-root keyhole bosses
only, 0.9 x 0.8 rims, no cross-veins, solar-cell frame (lip 2.0 = flush with the vein tops, the cell seat;
4 corner locators 2.4), ROOT SNAP: inboard band X 41.6..43.6 1.0 tall with a 0.8 x 0.6 ridge at
X 42.6 along the whole chord (clicks into the root-rib slot relief; clamp holes removed).
Veins v40 and v18 cross the straight root edge and are rooted on the snap band / rigid rib.
Collar-1 peg pads + 1.5 holes in the outboard shingle overlap.
Run: python gen_P1.py -> parts/P1.stl, P1_rods.json, P1_preview.png
"""
import sys
sys.path.insert(0, '/home/rscl/sopdu-wing')
sys.path.insert(0, '/home/rscl/sopdu-wing/parts')
from shapely.geometry import box
from shapely.ops import unary_union
import wingspec as W
import panel_lib as L

NAME = "P1"
RIB_ROOTED = (18.0, 40.0)


def solar_frame():
    """Rev C: frame lip flush with the vein tops (cell seat) + 4 corner locators 0.4 proud."""
    S = W.SOLAR_FRAME
    o = box(S["x0"], S["y0"], S["x1"], S["y1"])
    # rev D: 02 ring thinned from OUTSIDE to SOLAR_RIM_C (cell pocket unchanged); D8 frame sized for 8 C60 tiles
    ring = o.buffer(-(S["rim"] - getattr(W, 'SOLAR_RIM_C', S["rim"])), join_style=2).difference(o.buffer(-S["rim"], join_style=2))
    lg = W.SOLAR_CORNER["leg"]
    corners = unary_union([box(x - lg, y - lg, x + lg, y + lg) for x in (S["x0"], S["x1"]) for y in (S["y0"], S["y1"])])
    return ring, S["height"], ring.intersection(corners), W.SOLAR_CORNER["height"]


def build():
    spec = L.standard_panel(NAME, inboard_veins_from=W.P1_ROOT_RIM_X1, rib_rooted=RIB_ROOTED)
    X0, X1 = W.PANELS[NAME]
    SR = W.ROOT_SNAP_RIDGE
    # root snap band (in the rib slot) + ridge, and a 0.8 rim 43.6..44.6 up to the veins
    spec.feats.append((spec.outline.intersection(box(X0, -10, W.P1_SPAR_START_X, 400)), SR['band_h']))
    spec.feats.append((spec.outline.intersection(box(SR['x'] - SR['w'] / 2, -10, SR['x'] + SR['w'] / 2, 400)),
                       SR['band_h'] + SR['h']))
    spec.feats.append((spec.outline.intersection(box(W.P1_SPAR_START_X, -10, W.P1_ROOT_RIM_X1, 400)), W.RIM_HEIGHT))
    sf, sh, sc, sch = solar_frame()
    spec.feats.append((sf, sh))
    spec.feats.append((sc, sch))
    spec.notes['root_snap'] = dict(band=[X0, W.P1_SPAR_START_X, SR['band_h']], ridge=SR)
    return spec


if __name__ == "__main__":
    L.write_peg_holes()          # parts/collar_peg_holes.json (read by gen_hardware.py)
    spec = build()
    tm = L.build_panel(spec)
    tm, info = L.write_panel(spec, tm)
    L.preview(spec, tm, f"{L.PARTS}/{NAME}_preview.png",
              f"SOPDU {NAME} rev C  TPU {info['mass_g']} g  rods {info['n_rods']}  pause {spec.pause1}/{spec.pause2}  (red = rod channels)")
