"""Bed-oriented copies (P1S, centred at 128,128, Z min 0) + overhang audit."""
import json, numpy as np, trimesh
R = lambda M: M
def T_rows(rows):  # 3x3 rotation rows mapping body (x,y,z) -> print (X,Y,Z)
    A = np.eye(4); A[:3, :3] = np.array(rows, float); return A
ORIENT = {
    "body_chassis":  ([[0, 0, 1], [0, 1, 0], [-1, 0, 0]], "tail end (x=+98) down; aft coupler + boom socket on the bed"),
    "body_head":     ([[0, 0, 1], [0, 1, 0], [-1, 0, 0]], "neck joint (x=-100) down, beak up"),   # Z = -x ... see check
    "body_tailcone": ([[0, 0, 1], [0, -1, 0], [1, 0, 0]], "big end (x=+90) down, boom hole up"),
    "body_hatch":    ([[0, 0, 1], [0, 1, 0], [-1, 0, 0]], "standing on its aft edge (x=+44)"),
    "clevis_R":      ([[-1, 0, 0], [0, 0, 1], [0, 1, 0]], "profile on the bed, extrusion (y) vertical"),
    "clevis_L":      ([[-1, 0, 0], [0, 0, -1], [0, -1, 0]], "profile on the bed, extrusion (y) vertical"),
    "shim":          ([[1, 0, 0], [0, 1, 0], [0, 0, 1]], "flat"),
}
rep = {}
for n, (rows, note) in ORIENT.items():
    m = trimesh.load(n + ".stl")
    A = T_rows(rows)
    if np.linalg.det(A[:3, :3]) < 0:
        raise SystemExit(f"{n}: reflection")
    m.apply_transform(A)
    # head: want beak up -> Z must increase toward -x
    m.apply_translation([128 - (m.bounds[0][0] + m.bounds[1][0]) / 2, 128 - (m.bounds[0][1] + m.bounds[1][1]) / 2, -m.bounds[0][2]])
    n_ = m.face_normals; a = m.area_faces
    zc = m.triangles_center[:, 2]
    down = n_[:, 2] < -np.cos(np.radians(40))           # downward face flatter than 50 deg from horizontal (overhang beyond 50 deg from vertical)
    bed = zc < 0.05
    over = down & ~bed
    rep[n] = dict(note=note, extent=np.round(m.extents, 1).tolist(), fits_240=bool((m.extents[:2] <= 240).all() and m.extents[2] <= 250),
                  bed_contact_mm2=round(a[bed & (n_[:, 2] < -0.99)].sum(), 1), overhang_gt50_mm2=round(a[over].sum(), 1),
                  overhang_max_span_note="")
    m.export(f"print/{n}_print.stl")
    if over.any():
        zz = zc[over]; aa = a[over]
        h, e = np.histogram(zz, bins=12, weights=aa)
        rep[n]["overhang_by_height"] = [(round(e[i], 0), round(h[i], 1)) for i in range(len(h)) if h[i] > 1]
    print(n, rep[n])
json.dump(rep, open("print/print_report.json", "w"), indent=1)
