import json, numpy as np, trimesh, gen_body as G, wingxf as WX
from manifold3d import Manifold, Mesh
def man(m): return Manifold(Mesh(vert_properties=np.asarray(m.vertices, np.float32), tri_verts=np.asarray(m.faces, np.uint32)))
def ld(n): return trimesh.load(n)
res = {}
body = {n: ld(n) for n in ["body_chassis.stl", "body_hatch.stl", "clevis_R.stl", "clevis_L.stl", "body_head.stl", "body_tailcone.stl"]}
static = Manifold.batch_boolean([man(m) for m in body.values()], __import__("manifold3d").OpType.Add)
fit = ld("/home/rscl/sopdu-wing/parts/root_fitting.stl")
rib = ld("/home/rscl/sopdu-wing/parts/root_rib.stl")
p1 = ld("/home/rscl/sopdu-wing/parts/P1.stl")
# drive envelope
D = G.DRIVE
drive = G.cube(D["x"][0], D["x"][1], -D["yh"], D["yh"], D["z"][0], D["z"][1])
sweep = []
for th in np.arange(-25, 25.1, 2.5):
    row = dict(flap=float(th))
    movers = []
    for side in (1, -1):
        for nm, m in (("fit", fit), ("rib", rib), ("P1", p1)):
            V = WX.wing_to_body(m.vertices, th, side)
            F = WX.faces(m.faces, side)
            mm = man(trimesh.Trimesh(V, F, process=False))
            movers.append((nm, side, mm))
    for nm, side, mm in movers:
        row[f"{nm}{'R' if side>0 else 'L'}_x_body"] = round((mm ^ static).volume(), 2)
        if nm == "fit":
            row[f"fit{'R' if side>0 else 'L'}_x_drive"] = round((mm ^ drive).volume(), 2)
            bb = mm.bounding_box()
    fr = [m for n, s, m in movers if n == "fit"]
    if abs(th) in (0.0, 20.0, 25.0):
        row["fitR_min_gap_body_mm"] = round(fr[0].min_gap(static, 6.0), 2)
        row["fitR_min_gap_drive_env_mm"] = round(fr[0].min_gap(drive, 15.0), 2)
    row["fitR_x_fitL"] = round((fr[0] ^ fr[1]).volume(), 2)
    sweep.append(row)
    print(row)
res["sweep"] = sweep
# horn eye positions (pushrod interface)
eye = {}
for th in (-20, 0, 20):
    e = WX.wing_to_body(np.array([[-16.0, 0.0, 4.4]]), th, 1)[0]
    eye[th] = np.round(e, 2).tolist()
res["eye_R"] = eye
print("eye", eye)
json.dump(res, open("validation_body.json", "w"), indent=1)
