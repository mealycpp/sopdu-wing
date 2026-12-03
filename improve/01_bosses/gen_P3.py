"""Feather panel P3 -- SOPDU bionic-bird wing, REV C, global wing frame.
Both joints skewed parallel to the veins (x = X0 + s(y), X1 + s(y)) so every primary vein
lies whole on this panel and is rooted on its own keyhole boss; enclosed rod channels
(pause 1 Z 0.4 fabric, pause 2 = channel top for this panel's largest rod, 2 roof layers);
0.9 x 0.8 rims, no cross-veins, 2.0 x 0.8 LE strip (not inside the inboard shingle overlap),
collar-peg pads + 1.5 holes in both shingle overlaps.
Run: python gen_P3.py -> parts/P3.stl, P3_rods.json, P3_preview.png
"""
import sys
sys.path.insert(0, '/home/rscl/sopdu-wing')
sys.path.insert(0, '/home/rscl/sopdu-wing/parts')
sys.path.insert(0, '/home/rscl/sopdu-wing/improve/01_bosses')
import wingspec as W
import bosslib as L

NAME = "P3"

if __name__ == "__main__":
    spec = L.standard_panel(NAME)
    tm = L.build_panel(spec)
    tm, info = L.write_panel(spec, tm)
    L.preview(spec, tm, f"{L.PARTS}/{NAME}_preview.png",
              f"SOPDU {NAME} rev C  TPU {info['mass_g']} g  rods {info['n_rods']}  pause {spec.pause1}/{spec.pause2}  (red = rod channels)")
