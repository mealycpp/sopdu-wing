"""
SOPDU wing hardware (REV C): PINLESS snap collars + spar tip plug. Global wing frame (wingspec.py).

Each collar clamps the BARE carbon spar in the axial gap between the end bosses of the two
panels it separates (axial seat of both), exactly as rev B:
  - C-ring round the spar (bore 0.15 under spar OD -> clamp), aft-top lip at +35 deg
  - web under the spar (|Y| < 2.0) down to a flat key tab under both panels (top face Z=0)
REV C (less hand assembly): the loose 1.2 mm carbon pins + drilling are gone. The anti-rotation
tab carries TWO INTEGRATED PEGS (dia 1.6, from parts/collar_peg_holes.json, published by the
panel generator) that press into the 1.5 mm holes of both panels in the skewed 5 mm shingle
overlap: outboard panel pad (stack Z 0..0.8) then inboard panel pad (Z 0.8..1.6). Each peg:
shank dia 1.6 to Z=1.65, barb crest dia 1.85 (Z 1.65..1.75, flat underside locks over the top
pad), lead-in cone to dia 1.1 at Z 2.15. The tab is rectangular and reaches outboard of the
6 mm ring to cover the skewed hole positions (pad R 1.65 + 0.35 margin).
Print: profile flat, inboard X face on the bed, X up, 6 mm (+ tab extension) tall, no supports.
The pegs then lie horizontal: their section is a "drop" (round on the +X/up side, 45-deg flanks
+ 0.66 mm flat on the -X/bed side) so their underside is self-supporting.
"""
import sys, os, json
sys.path.insert(0, '/home/rscl/sopdu-wing')
import numpy as np
import cadquery as cq
import trimesh
import wingspec as W
from wingspec import SPAR_Z, SPAR_ID, SPAR_OD, SPAR_X1, PANELS, OVERLAP

OUTDIR = '/home/rscl/sopdu-wing/parts'
os.makedirs(OUTDIR, exist_ok=True)

CLAMP = getattr(W, 'COLLAR_CLAMP', 0.075)           # radial interference on the spar (rev D 14: 0.03)
WALL = 1.2
L = W.COLLAR_L                                      # collar length along X
LIP_DEG = 35.0                                      # aft-top lip end angle
CUT_Y0 = 2.0                                        # aft cut starts here at Z=0
WEB_HW = 2.0                                        # web half-width under the spar
TAB_T = 1.0                                         # tab thickness (below Z=0)
PEGJ = json.load(open(f"{OUTDIR}/collar_peg_holes.json"))
PEG_D = PEGJ["peg_d"]                               # 1.6 (holes 1.5 -> 0.05 radial press)
PEG_SHANK_Z = 1.65                                  # top of the 2-panel stack is Z 1.6
PEG_BARB_D, PEG_BARB_H = 1.85, 0.10                 # barb crest
PEG_TIP_D, PEG_TIP_Z = 1.10, 2.15                   # lead-in cone
TAB_MARGIN = 0.35                                   # tab edge beyond each panel pad
TAB_Y1 = max(h["y"] for c in PEGJ["collars"] for h in c["holes"]) + PEGJ["pad_r"] + TAB_MARGIN   # 11.5
assert all(abs(c["collar_x"] - W.COLLAR_X[i]) < 1e-6 for i, c in enumerate(PEGJ["collars"]))

JOINTS = [0.5 * (PANELS[a][1] + PANELS[b][0]) for a, b in (("P1", "P2"), ("P2", "P3"), ("P3", "P4"))]
# -> 177.5, 312.5, 447.5 (shingle-overlap centres); collar centres = W.COLLAR_X


def drop_section(r, n=24):
    """peg section in the X-Y plane: round toward +X (up in print), 45-deg flanks and a flat
    at -r toward -X (bed side) -> self-supporting horizontal peg. (dx, dy) about the axis, CCW."""
    pts = []
    for k in range(n + 1):
        a = np.radians(-135 + 270 * k / n)
        pts.append((r * np.cos(a), r * np.sin(a)))
    w = (np.sqrt(2) - 1) * r
    pts += [(-r, w), (-r, -w)]
    return pts


def peg(x, y):
    sec = lambda r: [(x + u, y + v) for u, v in drop_section(r)]
    shank = cq.Workplane("XY").polyline(sec(PEG_D / 2)).close().extrude(PEG_SHANK_Z)
    barb = (cq.Workplane("XY", origin=(0, 0, PEG_SHANK_Z)).polyline(sec(PEG_BARB_D / 2)).close()
            .extrude(PEG_BARB_H))
    z0 = PEG_SHANK_Z + PEG_BARB_H
    cone = (cq.Workplane("XY", origin=(0, 0, z0)).polyline(sec(PEG_BARB_D / 2)).close()
            .workplane(offset=PEG_TIP_Z - z0).polyline(sec(PEG_TIP_D / 2)).close().loft(ruled=True))
    return shank.union(barb).union(cone)


def collar(i):
    """Collar i in the global frame."""
    xc = W.COLLAR_X[i]
    od = W.spar_od(xc)
    RI = od / 2 - CLAMP
    RO = RI + WALL
    x0 = xc - L / 2
    wp = lambda: cq.Workplane("YZ", origin=(x0, 0, 0))
    holes = PEGJ["collars"][i]["holes"]
    x_tab1 = max(x0 + L, max(h["x"] for h in holes) + PEGJ["pad_r"] + TAB_MARGIN)
    ring = wp().center(0, SPAR_Z).circle(RO).extrude(L)
    tab = wp().center(TAB_Y1 / 2, -TAB_T / 2).rect(TAB_Y1, TAB_T).extrude(x_tab1 - x0)
    web = wp().center(0, (SPAR_Z - TAB_T) / 2).rect(2 * WEB_HW, SPAR_Z + TAB_T).extrude(L)
    body = ring.union(tab).union(web)
    body = body.cut(wp().center(0, SPAR_Z).circle(RI).extrude(L))
    a = np.radians(LIP_DEG)
    C = (0.0, SPAR_Z)
    far = 20.0
    pts = [C, (C[0] + far * np.cos(a), C[1] + far * np.sin(a)), (30.0, C[1] + far * np.sin(a)),
           (30.0, 0.0), (CUT_Y0, 0.0)]
    body = body.cut(wp().polyline(pts).close().extrude(L))
    tip_r = WALL / 2
    tc = (C[0] + (RI + tip_r) * np.cos(a), C[1] + (RI + tip_r) * np.sin(a))
    body = body.union(wp().center(*tc).circle(tip_r).extrude(L))
    body = body.union(wp().center(TAB_Y1, -TAB_T / 2).circle(TAB_T / 2).extrude(x_tab1 - x0))
    for h in holes:                                   # integrated press-fit pegs (no loose pins)
        body = body.union(peg(h["x"], h["y"]))
    return body, RI, RO


def tip_plug():
    """Revolved: barbed shank into tube ID, 0.6 mm collar = spar OD, truncated dome
    (rev B.2: flat dia 3.0 at the end so it prints standing on the dome, shank up)."""
    r0 = SPAR_ID / 2 - 0.05          # 1.20 shank
    rb = SPAR_ID / 2 + 0.08          # 1.33 barb crest (TPU/PETG crush)
    capR = SPAR_OD / 2               # 2.0
    xs = SPAR_X1 - 5.0
    # profile in (axial u, radius r); u=0 at shank inboard end
    pts = [(0, 0), (0, r0 - 0.15), (0.3, r0)]
    for u in (0.8, 2.6):
        pts += [(u, r0), (u + 1.2, rb), (u + 1.2, r0)]
    shR = getattr(W, 'TIP_PLUG_SHOULDER_D', 2 * capR) / 2    # rev D (01 bug): 5.0 shoulder bears on the tip boss face
    pts += [(5.0, r0), (5.0, shR), (5.6, shR), (5.6, capR)]
    h = float(np.sqrt(capR**2 - (W.TIP_PLUG_FLAT_D / 2) ** 2))   # rev B.2: dome truncated to a 3.0 flat (stands on the bed)
    for t in np.linspace(0, 1, 13)[1:]:
        u = h * t
        pts.append((5.6 + u, float(np.sqrt(max(capR**2 - u**2, 0)))))
    pts.append((5.6 + h, 0))
    # revolve about the u axis: sketch on XY plane with x=u, y=r, revolve around X axis
    prof = cq.Workplane("XY").polyline(pts).close().revolve(360, (0, 0, 0), (1, 0, 0))
    return prof.translate((xs, 0, SPAR_Z))


def to_mesh(wp, path, tol=0.02):
    cq.exporters.export(wp, path, tolerance=tol, angularTolerance=0.1)
    m = trimesh.load(path)
    if not m.is_watertight:
        import manifold3d as mf
        mm = mf.Manifold(mf.Mesh(np.asarray(m.vertices, np.float32), np.asarray(m.faces, np.uint32)))
        o = mm.to_mesh()
        m = trimesh.Trimesh(o.vert_properties[:, :3], o.tri_verts)
        m.export(path)
    return m


def update_rigid_json(entries):
    fn = f"{OUTDIR}/revC_rigid.json"
    d = json.load(open(fn)) if os.path.exists(fn) else {}
    d.update(entries)
    json.dump(d, open(fn, "w"), indent=1)


if __name__ == "__main__":
    report = {}
    cs = [collar(i) for i in range(3)]
    meshes = {}
    for i, (c, RI, RO) in enumerate(cs):
        meshes[f"collar_{i+1}"] = to_mesh(c, f"{OUTDIR}/collar_{i+1}.stl")
    meshes["joint_collar"] = to_mesh(cs[0][0], f"{OUTDIR}/joint_collar.stl")   # rev-A name kept = collar_1
    all_c = cs[0][0].union(cs[1][0]).union(cs[2][0])
    meshes["collars_all"] = to_mesh(all_c, f"{OUTDIR}/collars_all.stl")
    meshes["spar_tip_plug"] = to_mesh(tip_plug(), f"{OUTDIR}/spar_tip_plug.stl", tol=0.01)
    rho = W.PETG_CF_DENSITY
    js = {}
    for name, m in meshes.items():
        nb = len(m.split(only_watertight=False))
        report[name] = (m.bounds.round(3).tolist(), m.is_watertight, round(m.volume, 2), nb)
        print(name, report[name])
        bp = f"/home/rscl/backup_revB2/parts/{name}.stl"
        before = round(trimesh.load(bp).volume * rho, 3) if os.path.exists(bp) else None
        if name == "joint_collar":
            continue
        js[name] = dict(mass_g=round(m.volume * rho, 3), mass_before_g=before, volume_mm3=round(m.volume, 2),
                        watertight=bool(m.is_watertight), bodies=nb,
                        bbox_min=m.bounds[0].round(3).tolist(), bbox_max=m.bounds[1].round(3).tolist())
    for i in range(3):
        js[f"collar_{i+1}"].update(
            pegs=[dict(x=h["x"], y=h["y"], d=PEG_D, shank_top_z=PEG_SHANK_Z, barb_d=PEG_BARB_D, tip_z=PEG_TIP_Z)
                  for h in PEGJ["collars"][i]["holes"]],
            print="profile flat, inboard X face on bed, X up; pegs horizontal with drop section (flat side down); no supports")
    js["spar_tip_plug"]["print"] = "standing on the 3.0 flat, shank up (brim)"
    update_rigid_json(js)
    for i, (c, RI, RO) in enumerate(cs):
        a = np.radians(LIP_DEG)
        lip = np.array([RI * np.cos(a), SPAR_Z + RI * np.sin(a)])
        t = -np.arctan2(SPAR_Z, CUT_Y0)
        root = np.array([RI * np.cos(t), SPAR_Z + RI * np.sin(t)])
        op = np.linalg.norm(lip - root)
        print("collar %d X=%.1f bore %.2f OD %.2f opening chord %.2f mm = %.0f%% of spar OD, pegs %s"
              % (i + 1, W.COLLAR_X[i], 2 * RI, 2 * RO, op, 100 * op / (2 * RI + 2 * CLAMP),
                 [(h["x"], h["y"]) for h in PEGJ["collars"][i]["holes"]]))

    # ---------- preview ----------
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    fig = plt.figure(figsize=(14, 5))
    ax = fig.add_subplot(1, 3, 1)
    m1 = meshes["collar_1"]
    sec = m1.section(plane_origin=[W.COLLAR_X[0], 0, 0], plane_normal=[1, 0, 0])
    p2, _ = sec.to_2D(to_2D=np.array([[0, 1, 0, 0], [0, 0, 1, 0], [1, 0, 0, 0], [0, 0, 0, 1]], float))
    for e in p2.discrete:
        ax.fill(e[:, 0], e[:, 1], color="#c9a227", alpha=0.8, lw=1, ec="k")
    ax.add_patch(plt.Circle((0, SPAR_Z), W.SPAR_DOUBLER_OD / 2, color="#333", alpha=0.6, label="6 mm doubler"))
    ax.fill_between([W.le_strip_y0(100), 16], 0, 0.8, color="tab:orange", alpha=0.4, label="panel LE strip/fabric")
    ax.set_aspect("equal"); ax.set_xlabel("Y (chord) mm"); ax.set_ylabel("Z mm")
    for h in PEGJ["collars"][0]["holes"]:
        ax.add_patch(plt.Rectangle((h["y"] - PEG_D / 2, 0), PEG_D, PEG_SHANK_Z, color="#c9a227", ec="k", lw=0.5))
        ax.add_patch(plt.Rectangle((h["y"] - PEG_BARB_D / 2, PEG_SHANK_Z), PEG_BARB_D, PEG_TIP_Z - PEG_SHANK_Z,
                                   color="#c9a227", ec="k", lw=0.5, alpha=0.7))
    ax.set_title("Collar 1 section at X=%.1f (+ pegs projected)" % W.COLLAR_X[0]); ax.legend(fontsize=7, loc="upper right"); ax.grid(alpha=.3)
    for i, (m, title, col) in enumerate(((m1, "collar_1.stl", "#c9a227"),
                                         (meshes["spar_tip_plug"], "spar_tip_plug.stl", "#7a8fa6"))):
        ax3 = fig.add_subplot(1, 3, i + 2, projection="3d")
        ax3.add_collection3d(Poly3DCollection(m.triangles, facecolor=col, edgecolor="k", lw=0.05, alpha=0.95))
        b = m.bounds; c = b.mean(0); r = (b[1] - b[0]).max() / 2
        ax3.set_xlim(c[0] - r, c[0] + r); ax3.set_ylim(c[1] - r, c[1] + r); ax3.set_zlim(c[2] - r, c[2] + r)
        ax3.view_init(25, -60); ax3.set_title(title); ax3.set_xlabel("X"); ax3.set_ylabel("Y"); ax3.set_zlabel("Z")
    plt.tight_layout()
    plt.savefig(f"{OUTDIR}/hardware_preview.png", dpi=130)
    print("preview saved")
