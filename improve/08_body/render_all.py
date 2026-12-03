import json, numpy as np, trimesh, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import rlib, wingxf as WX, gen_body as G

def L(n): return trimesh.load(n)
wing = L("/home/rscl/sopdu-wing/out/SOPDU_wing_right_assembly.stl")
def wing_b(th, side):
    return trimesh.Trimesh(WX.wing_to_body(wing.vertices, th, side), WX.faces(wing.faces, side), process=False)
body = [(L("body_chassis.stl"), "#4a5a4f"), (L("body_head.stl"), "#8a6f4d"), (L("body_tailcone.stl"), "#8a6f4d"),
        (L("body_hatch.stl"), "#8a6f4d"), (L("clevis_R.stl"), "#222222"), (L("clevis_L.stl"), "#222222")]
 smooth "skin" view (what it looks like covered): outer lofts
skin = G.to_tri(G.loft(G.X_NOSE, G.X_TAIL1, 0.0, step=2.0))
boom = trimesh.creation.cylinder(radius=3.0, segment=[[G.SOCK_X0 + 1.5, 0, G.BOOM_Z], [380, 0, G.BOOM_Z]], sections=16)
fit = L("/home/rscl/sopdu-wing/parts/root_fitting.stl")
def fit_b(th, side): return trimesh.Trimesh(WX.wing_to_body(fit.vertices, th, side), WX.faces(fit.faces, side), process=False)

covered = [(skin, "#9c7b55"), (boom, "#111111"), (wing_b(10, 1), "#c9c3b0"), (wing_b(10, -1), "#c9c3b0")]
rlib.render(covered, "render_bird_iso.png", elev=22, azim=-128, size=(12, 8), title="SOPDU bird: covered body + rev C.3 wings (+10 deg flap), 6 deg incidence")
rlib.render(covered, "render_bird_front.png", elev=4, azim=180, size=(12, 6), title="front view")
rlib.render([(skin, "#9c7b55"), (boom, "#111111"), (wing_b(0, 1), "#c9c3b0"), (wing_b(0, -1), "#c9c3b0")],
            "render_bird_top.png", elev=89.9, azim=-90, size=(10, 10), title="top view (x aft = down)")
side = [(skin, "#9c7b55"), (boom, "#111111"), (wing_b(0, 1), "#c9c3b0")]
rlib.render(side, "render_bird_side.png", elev=0, azim=-90, size=(12, 5), title="side view: 6 deg incidence (wing root chord nose-up)")
 structure (uncovered) with payload envelopes
def box(env, col):
    b = trimesh.creation.box(extents=[env["x"][1] - env["x"][0], 2 * env["yh"], env["z"][1] - env["z"][0]])
    b.apply_translation([(env["x"][0] + env["x"][1]) / 2, 0, (env["z"][0] + env["z"][1]) / 2]); return (b, col)
envs = [box(G.DRIVE, "#c0392b"), box(dict(x=(G.BATT["x"][0], G.BATT["x"][0] + 57), yh=15.5, z=(G.BATT_DECK_Z, G.BATT_DECK_Z + 12)), "#2e86c1"),
        box(dict(x=(42, 69), yh=13.5, z=(-30.4, -24)), "#27ae60")]
struct = [body[0], body[4], body[5], (fit_b(0, 1), "#333333"), (fit_b(0, -1), "#333333")] + envs
rlib.render(struct, "render_structure_iso.png", elev=28, azim=-125, size=(12, 8),
            title="chassis (hatch, head, tail off) + clevises + root fittings; red drive 60x40x30, blue 2S 650, green FC")
rlib.render(struct, "render_structure_side.png", elev=0, azim=-90, size=(12, 5), title="structure side view")
 exploded body
ex = []
off = {"body_head.stl": [-40, 0, 0], "body_tailcone.stl": [40, 0, 0], "body_hatch.stl": [0, 0, 40],
       "clevis_R.stl": [0, 45, 25], "clevis_L.stl": [0, -45, 25]}
for n, col in (("body_chassis.stl", "#4a5a4f"), ("body_head.stl", "#8a6f4d"), ("body_tailcone.stl", "#8a6f4d"),
               ("body_hatch.stl", "#8a6f4d"), ("clevis_R.stl", "#222222"), ("clevis_L.stl", "#222222")):
    m = L(n).copy(); m.apply_translation(off.get(n, [0, 0, 0])); ex.append((m, col))
rlib.render(ex, "render_body_exploded.png", elev=25, azim=-120, size=(12, 8), title="body pieces (exploded): head | chassis | tail cone, hatch, 2 clevises")
 clevis detail with fitting at 0 and +-20
det = [(L("clevis_R.stl"), "#222222")] + [(fit_b(t, 1), c) for t, c in ((0, "#b0a080"), (20, "#80a0b0"), (-20, "#a080b0"))]
rlib.render(det, "render_clevis_detail.png", elev=20, azim=-40, size=(9, 7), lims=[[-25, 0, -25], [25, 50, 25]],
            title="right clevis (14 mm gap = 10 mm knuckle + 2x2 mm shims), fitting at 0 / +20 / -20 deg")
print("done")
close = [(skin, "#9c7b55"), (boom, "#111111"), (wing_b(10, 1), "#c9c3b0"), (wing_b(10, -1), "#c9c3b0"),
         (fit_b(10, 1), "#333333"), (fit_b(10, -1), "#333333")]
rlib.render(close, "render_bird_closeup.png", elev=18, azim=-140, size=(11, 9), lims=[[-200, -200, -120], [250, 200, 100]],
            title="body close-up: head/neck fairing, tapered body, wing roots in the shoulder slots")
