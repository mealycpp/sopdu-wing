"""Mass table, CG and wing aerodynamic centre in the BODY frame (x aft from the spar line)."""
import json, math, sys, numpy as np, trimesh
sys.path.insert(0, "/home/rscl/sopdu-wing")
import wingspec as W
import gen_body as G, wingxf as WX

PARTS = "/home/rscl/sopdu-wing/parts/"
val = json.load(open("/home/rscl/sopdu-wing/out/validation_revC.json"))["mass"]

# ---------------------------------------------------------------- one wing, wing frame
items = []   # (name, mass, (X,Y,Z) wing frame)
tpu = {}
for p in ("P1", "P2", "P3", "P4"):
    m = trimesh.load(PARTS + p + ".stl"); tpu[p] = (m.volume * W.TPU_DENSITY, m.center_mass)
k = val["tpu_panels"] / sum(v[0] for v in tpu.values())
for p, (ms, c) in tpu.items():
    items.append((f"TPU panel {p}", ms * k, c))
for n, key in (("root_fitting", None), ("root_rib", None)):
    m = trimesh.load(PARTS + n + ".stl"); items.append((n, m.volume * W.PETG_CF_DENSITY, m.center_mass))
m = trimesh.load(PARTS + "collars_all.stl"); mp = trimesh.load(PARTS + "spar_tip_plug.stl")
cc = (m.center_mass * m.volume + mp.center_mass * mp.volume) / (m.volume + mp.volume)
items.append(("collars + tip plug", val["collars_plug"], cc))
items.append(("spar 4/2.5", val["spar"], np.array([(8 + 585) / 2, 0, 4.4])))
items.append(("doubler 6/4", val["doubler"], np.array([(8 + 310) / 2, 0, 4.4])))
# rods: length-weighted centroid of all rod paths
L = 0.0; S = np.zeros(2)
for p in ("P1", "P2", "P3", "P4"):
    for r in json.load(open(PARTS + p + "_rods.json"))["rods"]:
        P = np.array(r["path"]); seg = np.linalg.norm(np.diff(P, axis=0), axis=1)
        mid = 0.5 * (P[1:] + P[:-1]); L += seg.sum(); S += (mid * seg[:, None]).sum(0)
rc = S / L
items.append(("carbon rods", val["rods"], np.array([rc[0], rc[1], 0.9])))
# fabric: membrane from Y 3.5 to the TE (planform), wrap (0.3 g) on the spar
xs = np.linspace(41.6, 590, 600); c = np.array([W.chord(x) for x in xs])
A = np.trapezoid(c - 3.5, xs); yc = np.trapezoid((c ** 2 - 3.5 ** 2) / 2, xs) / A; xc = np.trapezoid((c - 3.5) * xs, xs) / A
items.append(("fabric membrane", val["fabric"] - 0.3, np.array([xc, yc, 0.4])))
items.append(("fabric LE wrap", 0.3, np.array([xc, 0.0, 4.4])))
items.append(("adhesive", val["adhesive"], np.array([250.0, 20.0, 2.0])))
wing_mass = sum(i[1] for i in items)
wing_cg = sum(i[1] * np.asarray(i[2]) for i in items) / wing_mass

# ---------------------------------------------------------------- aerodynamic centre (exposed panel, straight LE)
def le_y(x): return -(W.spar_od(x) / 2 + W.WRAP_FABRIC_T)
cf = np.array([W.chord(x) - le_y(x) for x in xs])
S_half = np.trapezoid(cf, xs)
MAC = np.trapezoid(cf ** 2, xs) / S_half
X_mac = np.trapezoid(cf * xs, xs) / S_half
Y_le_mac = le_y(X_mac)
Y_ac = Y_le_mac + 0.25 * MAC
ac_b = WX.wing_to_body(np.array([[X_mac, Y_ac, 0.4]]), 0.0, 1)[0]
le_mac_b = WX.wing_to_body(np.array([[X_mac, Y_le_mac, 0.4]]), 0.0, 1)[0]
S_wing = 2 * S_half / 1e6
span = 2 * (590 + G.YP) / 1e3
AR = span ** 2 / S_wing

# ---------------------------------------------------------------- body parts (from STLs)
geom = json.load(open("body_geom.json"))["parts"]
def area_outer(x0, x1):
    return G.to_tri(G.loft(x0, x1, 0.0)).area - 2 * 0  # caps tiny
def pos(*a): return np.array(a, float)

def table(batt_mass, batt_x, tail_mass=20.0, tail_x=370.0):
    rows = []
    wcg_R = WX.wing_to_body(wing_cg[None, :], 0.0, 1)[0]; wcg_L = wcg_R * [1, -1, 1]
    rows.append(("Wing R (incl. root fitting + rib)", wing_mass, wcg_R, "rev C.3 parts / validation_revC.json"))
    rows.append(("Wing L (incl. root fitting + rib)", wing_mass, wcg_L, "mirror"))
    for n in ("body_chassis.stl", "body_head.stl", "body_tailcone.stl", "body_hatch.stl", "clevis_R.stl", "clevis_L.stl"):
        rows.append((n.replace(".stl", ""), geom[n]["mass_g"], np.array(geom[n]["centroid"]), f"STL volume x {geom[n]['material']}"))
    rows.append(("shims 4 x 2 mm", 4 * geom["shim.stl"]["mass_g"], pos(0, 0, 0), "STL"))
    rows.append(("body covering film (Oralight 43 g/m2)", FILM_G, FILM_C, "43 g/m2 x covered area"))
    rows.append(("pivot pins 2 x d3x20 steel", 2 * 1.11, pos(0, 0, 0), "7.85 g/cc"))
    rows.append(("M2 screws (4 clevis, 8 drive, 2 retain) steel", 14 * 0.22, pos(-12, 0, -25), "assumed 0.22 g each"))
    rows.append(("pushrods 2", 2 * 1.0, pos(0, 0, -12), "assumed"))
    rows.append(("flapping drive (motor+gearbox)", 60.0, pos(0, 0, -27), "brief; centroid assumed at envelope centre"))
    rows.append((f"LiPo 2S ({batt_mass:.0f} g)", batt_mass, pos(batt_x, 0, G.BATT_DECK_Z + 7), "vendor spec"))
    rows.append(("flight controller 20x20 F4", 7.0, pos(56, 0, -27), "assumed"))
    rows.append(("receiver", 2.0, pos(56, 0, -22), "assumed"))
    rows.append(("ESC (if not in drive)", 6.0, pos(25, 0, -38), "assumed"))
    rows.append(("wiring + XT30 + CA", 7.0, pos(-25, 0, -30), "assumed"))
    rows.append(("tail boom 6/4 carbon x 316 mm", BOOM_G, pos((G.SOCK_X0 + 1.5 + 380) / 2, 0, G.BOOM_Z), "1.55 g/cc"))
    rows.append(("tail surfaces + 2 servos + linkage", tail_mass, pos(tail_x, 0, G.BOOM_Z), "ASSUMED (no tail design yet)"))
    M = sum(r[1] for r in rows); cg = sum(r[1] * r[2] for r in rows) / M
    return rows, M, cg

# film: whole outer surface of chassis + tail cone (hatch is part of the chassis loft)
mch = G.to_tri(G.loft(G.X_CH0, G.X_TAIL1, 0.0)); FILM_A = mch.area / 1e6
FILM_G = 43.0 * FILM_A; FILM_C = mch.center_mass * [1, 0, 1]
BOOM_G = (380 - G.SOCK_X0 - 1.5) * math.pi / 4 * (6 ** 2 - 4 ** 2) * 1.55e-3

def pct_mac(x): return 100 * (x - le_mac_b[0]) / (MAC * G.ci)

# neutral point with an assumed tail
def neutral_point(S_t=0.035, x_t=380.0, AR_t=2.0, eta=0.9):
    a_w = 2 * math.pi * AR / (2 + math.sqrt(AR ** 2 + 4)); a_t = 2 * math.pi * AR_t / (2 + math.sqrt(AR_t ** 2 + 4))
    de = 2 * a_w / (math.pi * AR)
    lt = (x_t - ac_b[0]) / 1e3
    Vh = S_t * lt / (S_wing * MAC / 1e3)
    dNP = eta * Vh * a_t / a_w * (1 - de)
    return ac_b[0] + dNP * MAC * G.ci, dict(a_w=a_w, a_t=a_t, deps=de, Vh=Vh, dNP_mac=dNP)

if __name__ == "__main__":
    out = dict(wing=dict(items=[(n, round(m, 2), np.round(c, 1).tolist()) for n, m, c in items],
                         mass=round(wing_mass, 2), cg_wingframe=np.round(wing_cg, 1).tolist()),
               aero=dict(S_m2=round(S_wing, 4), span_m=span, AR=round(AR, 2), MAC=round(MAC, 1), X_mac=round(X_mac, 1),
                         Y_ac_wing=round(Y_ac, 1), ac_body=np.round(ac_b, 1).tolist(), le_mac_body_x=round(le_mac_b[0], 1)))
    print("wing", out["wing"]["mass"], out["wing"]["cg_wingframe"], "aero", out["aero"])
    print("film area m2", round(FILM_A, 4), "film g", round(FILM_G, 2), "boom g", round(BOOM_G, 2))
    cases = {}
    for label, bm, bx in (("650 mAh, pack forward", 43.0, G.BATT["x"][0] + 57 / 2),
                          ("650 mAh, pack aft", 43.0, G.BATT["x"][1] - 57 / 2),
                          ("450 mAh long, forward", 29.0, G.BATT["x"][0] + 62.5 / 2)):
        rows, M, cg = table(bm, bx)
        cases[label] = dict(AUW=round(M, 1), cg=np.round(cg, 1).tolist(), cg_pct_mac=round(pct_mac(cg[0]), 1),
                            cg_minus_ac_mm=round(cg[0] - ac_b[0], 1))
        print(label, cases[label])
    rows, M, cg = table(43.0, G.BATT["x"][0] + 57 / 2)
    out["table_650_fwd"] = [(r[0], round(r[1], 2), np.round(r[2], 1).tolist(), r[3]) for r in rows]
    out["cases"] = cases
    np_x, npd = neutral_point()
    out["neutral_point_assumed_tail"] = dict(x=round(np_x, 1), pct_mac=round(pct_mac(np_x), 1), **{k: round(v, 3) for k, v in npd.items()})
    print("NP", out["neutral_point_assumed_tail"])
    # sensitivity
    r0, M0, c0 = table(43.0, G.BATT["x"][0] + 57 / 2)
    r1, M1, c1 = table(43.0, G.BATT["x"][0] + 57 / 2, tail_mass=21.0)
    out["sens_tail_mm_per_g"] = round(c1[0] - c0[0], 2)
    for tm in (10, 15, 20, 25, 30):
        r, Mx, cx = table(43.0, G.BATT["x"][0] + 57 / 2, tail_mass=tm)
        out.setdefault("tail_mass_sweep", {})[tm] = dict(cg_x=round(cx[0], 1), pct_mac=round(pct_mac(cx[0]), 1))
    print(out["sens_tail_mm_per_g"], out["tail_mass_sweep"])
    body_total = sum(geom[n]["mass_g"] for n in ("body_chassis.stl", "body_head.stl", "body_tailcone.stl", "body_hatch.stl", "clevis_R.stl", "clevis_L.stl")) + 4 * geom["shim.stl"]["mass_g"]
    out["body_printed_g"] = round(body_total, 2); out["body_with_film_g"] = round(body_total + FILM_G, 2)
    print("body printed", out["body_printed_g"], "with film", out["body_with_film_g"])
    json.dump(out, open("mass_cg.json", "w"), indent=1)
    for r in out["table_650_fwd"]:
        print(f"{r[0]:48s} {r[1]:7.2f}  {r[2]}")
