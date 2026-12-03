"""SOPDU solar integration: tile layout, power, mass, energy budget.
Run: python3 solar_budget.py  -> layout.png, solar_table.csv, solar_budget.json
All cited inputs are tagged [src:...] (see REPORT.md). Everything else is a labelled assumption.
"""
import sys, json, math, csv
sys.path.insert(0, "/home/rscl/sopdu-wing")
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle
import wingspec as ws

OUT = "/home/rscl/sopdu-wing/improve/16_solar/"

# ---------------- cell: Maxeon/SunPower C60, bin H  [src:C60 bin sheet] ----------------
C60 = dict(side=125.0, diag=160.0, P=3.38, eta=0.221, Vmp=0.577, Imp=5.87, Voc=0.684,
           Isc=6.26, dVdT=-1.8e-3, dPdT=-0.0032, thick_um=165, mass_g=7.0)  # mass [src:entropy]
# pseudo-square area from the 160 mm diagonal
leg = (C60["side"] / 2 * math.sqrt(2) - C60["diag"] / 2) * math.sqrt(2)   # chamfer leg, mm
A_cell = C60["side"] ** 2 - 4 * leg ** 2 / 2                               # mm^2
TILE = 31.25                      # 1/16 cut (4 x 4 grid), mm
GAP = 1.0                         # flex gap between tiles (interconnect ribbon bridges it)
CUT_LOSS = 0.95                   # ASSUMPTION: laser-cut edge recombination / IBC finger loss
A_tile = TILE ** 2                # interior tiles; 4/16 tiles lose one chamfer triangle (-3.7 % current)
P_tile = C60["P"] * A_tile / A_cell * CUT_LOSS
I_tile = C60["Imp"] * A_tile / A_cell * CUT_LOSS
m_tile = C60["mass_g"] * A_tile / A_cell

# ---------------- layout (tile lower-left corners in local area frames) ----------------
def grid(nx, ny, x0, y0):
    return [(x0 + i * (TILE + GAP), y0 + j * (TILE + GAP)) for i in range(nx) for j in range(ny)]

# wing frame: X spanwise from pivot, Y chordwise aft from spar centreline
P1_FRAME_NOW = (ws.SOLAR_FRAME["x0"], ws.SOLAR_FRAME["x1"], ws.SOLAR_FRAME["y0"], ws.SOLAR_FRAME["y1"])
P1_FRAME_NEW = (45.0, 175.0, 10.0, 80.0)   # 130 x 70 (85 deep buys nothing: 3 rows need 95.75)
P2_AREA = (180.0, 250.0, 10.0, 85.0)       # 70 x 75 inner P2
wing_tiles = grid(4, 2, 46.0, 12.0) + grid(2, 2, 182.0, 12.0)            # 8 on P1 + 4 on P2
assert all(x + TILE <= 175 or x >= 180 for x, _ in wing_tiles)

# body: 200 mm long, assumed flat top deck >= 35 mm wide, 4 tiles in a row (v = fore-aft, 0 = spar LE line)
body_tiles = [(-TILE / 2, 20.0 - i * (TILE + GAP) - TILE) for i in range(4)]
# tail: trapezoid 60 mm wide at root -> 150 mm at trailing edge, 120 mm long, root at v = -120
TAIL_ROOT_V, TAIL_L, TAIL_W0, TAIL_W1 = -120.0, 120.0, 60.0, 150.0
def tail_w(s): return TAIL_W0 + (TAIL_W1 - TAIL_W0) * s / TAIL_L
tail_tiles = []
for s0, n in ((22.0, 2), (55.0, 3), (88.0, 3)):
    assert n * TILE + (n - 1) * GAP <= tail_w(s0) - 2, (s0, n)
    wrow = n * TILE + (n - 1) * GAP
    for i in range(n):
        tail_tiles.append((-wrow / 2 + i * (TILE + GAP), TAIL_ROOT_V - s0 - TILE))

N = dict(P1=8, P2=4)
n_wing = 2 * len(wing_tiles)
n_body, n_tail = len(body_tiles), len(tail_tiles)
n_tot = n_wing + n_body + n_tail
strings = {"S1 left wing": 12, "S2 right wing": 12, "S3 body+tail": n_body + n_tail}
assert len(set(strings.values())) == 1
NS = 12
V_string_mp = NS * C60["Vmp"]; V_string_oc = NS * C60["Voc"]

# ---------------- loss chain ----------------
L = dict(encaps=0.96,     # ASSUMPTION 50 um clear PET/ETFE top film + adhesive
         mismatch=0.96,   # ASSUMPTION chamfer tiles + string mismatch + wiring
         diode=1 - 0.30 / V_string_mp,   # Schottky blocking diode per string (0.3 V)
         mppt=0.97,       # ASSUMPTION fractional-VOC tracking error  [BQ25798 uses VOC MPPT, src:TI]
         conv=0.92,       # ASSUMPTION boost 7 V -> 8.4 V at 2-6 W (TI quotes 96.5 % only at 20 V->16 V, 3 A)
         batt=0.95)       # ASSUMPTION LiPo coulombic/charge efficiency
def temp_factor(Tcell): return 1 + C60["dPdT"] * (Tcell - 25.0)

# ---------------- sun model (Pomona 34.06 N), clear sky, Meinel DNI + 10 % diffuse ----------------
LAT = math.radians(34.06)
def sun(doy, hour):
    dec = math.radians(23.45) * math.sin(2 * math.pi * (284 + doy) / 365)
    ha = math.radians(15 * (hour - 12))
    s_el = math.sin(LAT) * math.sin(dec) + math.cos(LAT) * math.cos(dec) * math.cos(ha)
    return max(s_el, 0.0)
def ghi(doy, hour):
    se = sun(doy, hour)
    if se < 0.03: return 0.0
    am = 1 / se
    dni = 1353 * 0.7 ** (am ** 0.678)
    return 1.1 * dni * se        # horizontal surfaces (wings spread level, body deck, tail)
DAYS = {"Jun 21": 172, "Mar 20": 79, "Dec 21": 355}

def array_power(G, n_tiles, Tcell):
    """delivered into the battery, W"""
    P = n_tiles * P_tile * G / 1000 * temp_factor(Tcell)
    for k in L: P *= L[k]
    return P

res = {}
T_AMB = 25.0
for name, d in DAYS.items():
    hrs = np.arange(5, 19.01, 0.05)
    G = np.array([ghi(d, h) for h in hrs])
    Tperch = T_AMB + 25 * G / 800        # NOCT-like rise, ASSUMPTION (no airflow, dark membrane)
    Pspread = np.array([array_power(g, n_tot, t) for g, t in zip(G, Tperch)])
    Pfold = np.array([array_power(g, n_body + n_tail, t) for g, t in zip(G, Tperch)])
    Pfly = np.array([array_power(g, n_tot, T_AMB + 5) * 0.97 for g in G])  # flapping cosine ~0.97
    res[name] = dict(G_peak=float(G.max()), P_spread_peak=float(Pspread.max()),
                     P_fold_peak=float(Pfold.max()), P_fly_peak=float(Pfly.max()),
                     E_spread_Wh=float(np.trapezoid(Pspread, hrs)), E_fold_Wh=float(np.trapezoid(Pfold, hrs)))

# ---------------- flight power / battery ----------------
P_aero = 14.0                          # sim recommended cruise (BUILD_NOTES): aero + inertial
eta_dt = dict(motor=0.75, gear=0.85, linkage=0.92, esc=0.95)   # ASSUMPTIONS (small BLDC + spur/crank)
eta = math.prod(eta_dt.values())
P_avionics = 2.0                       # ASSUMPTION FC + RX + 2 tail servos
P_elec = P_aero / eta + P_avionics
P_elec_lo = P_aero / 0.70 + 1.5; P_elec_hi = P_aero / 0.45 + 2.5
PACK = dict(name="Tattu 2S 650 mAh 75C", Wh=7.4 * 0.65, mass_g=43.0)   # [src:readymaderc]
DOD = 0.80
E_use = PACK["Wh"] * DOD
t_flight = E_use / P_elec * 60

# ---------------- mass added ----------------
A_tiles_m2 = n_tot * A_tile * 1e-6
mass = {
    "C60 tiles (bare, 7 g/cell pro rata)": n_tot * m_tile,
    "top film 50 um PET/ETFE + adhesive (~0.10 kg/m2)": A_tiles_m2 * 100,
    "interconnect ribbon + solder (36 x 2 x 10 mm Cu 0.1x2)": n_tot * 2 * 10 * 0.2 * 8.96e-3 + 0.5,
    "string wiring AWG30 (3 x 2 x 0.4 m, ~0.5 g/m) + 3 Schottky": 3 * 2 * 0.4 * 0.5 + 0.3,
    "BQ25798 charger PCB ~20x25 mm w/ 2.2 uH inductor": 3.0,
}
m_add = sum(mass.values())
AUW = 350.0
pen = ((AUW + m_add) / AUW) ** 1.5      # induced+profile power ~ W^1.5 at fixed speed-ish, ASSUMPTION
dP_mass = P_aero * (pen - 1) / eta
net_fly_noon = res["Jun 21"]["P_fly_peak"] - dP_mass

out = dict(tile=dict(size_mm=TILE, area_cm2=A_tile / 100, P_W=P_tile, Imp_A=I_tile, Vmp=C60["Vmp"],
                     mass_g=m_tile, W_per_g_bare=P_tile / m_tile),
           cell_area_cm2=A_cell / 100, n_tiles=dict(wing_each=len(wing_tiles), body=n_body, tail=n_tail, total=n_tot),
           strings=dict(n=3, tiles_each=NS, Vmp=V_string_mp, Voc=V_string_oc, Imp=I_tile),
           P_stc_W=n_tot * P_tile, loss_chain=L, chain_product=math.prod(L.values()),
           sun=res, flight=dict(P_aero=P_aero, eta_drivetrain=eta, P_elec=P_elec, range=(P_elec_lo, P_elec_hi),
                                pack=PACK, E_usable_Wh=E_use, t_flight_min=t_flight,
                                t_flight_range_min=(E_use / P_elec_hi * 60, E_use / P_elec_lo * 60)),
           mass=mass, m_add_g=m_add, mass_penalty_W_elec=dP_mass, net_solar_in_flight_noon_Jun_W=net_fly_noon)
# recharge times (pack 20 % -> 100 %), using the peak-hour power and full-day integrals
for k, r in res.items():
    r["recharge_h_spread_at_peak"] = E_use / r["P_spread_peak"]
    r["recharge_h_fold_at_peak"] = E_use / r["P_fold_peak"]
    r["packs_per_day_spread"] = r["E_spread_Wh"] / E_use
    r["packs_per_day_fold"] = r["E_fold_Wh"] / E_use
json.dump(out, open(OUT + "solar_budget.json", "w"), indent=1)

with open(OUT + "solar_table.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["area", "size_mm", "tiles", "STC_W", "string"])
    w.writerow(["P1 frame (each wing), enlarged", "130x70", 8, round(8 * P_tile, 2), "S1/S2"])
    w.writerow(["P2 inner (each wing)", "70x75", 4, round(4 * P_tile, 2), "S1/S2"])
    w.writerow(["fuselage back deck", ">=35 wide x 130", n_body, round(n_body * P_tile, 2), "S3"])
    w.writerow(["tail (60->150 x 120 trapezoid)", "150x120", n_tail, round(n_tail * P_tile, 2), "S3"])
    w.writerow(["TOTAL", "", n_tot, round(n_tot * P_tile, 2), "3 x 12s"])

# ---------------- drawing ----------------
fig, ax = plt.subplots(figsize=(13, 5.6))
ROOT = 32.0     # wing pivot offset from body centreline (assumed half body width)
xs = np.linspace(40, 590, 200)
for sgn, col in ((1, "#1f77b4"), (-1, "#2ca02c")):
    te = [-ws.chord(x) for x in xs]
    poly = [(sgn * (ROOT + x), 0) for x in xs] + [(sgn * (ROOT + x), t) for x, t in zip(xs[::-1], te[::-1])]
    ax.add_patch(Polygon(poly, closed=True, fc="#f3efe2", ec="k", lw=0.8))
    for p, (a, b) in ws.PANELS.items():
        for xx in (a, b):
            ax.plot([sgn * (ROOT + xx)] * 2, [0, -ws.chord(xx)], "k:", lw=0.5)
        ax.text(sgn * (ROOT + (a + b) / 2), -ws.chord((a + b) / 2) - 12, p, ha="center", fontsize=8)
    for fr, ls, lab in ((P1_FRAME_NOW, "--", "rev C.3 frame 115x70"), (P1_FRAME_NEW, "-", "proposed 130x70")):
        x0, x1, y0, y1 = fr
        xa, xb = sorted((sgn * (ROOT + x0), sgn * (ROOT + x1)))
        ax.add_patch(Rectangle((xa, -y1), xb - xa, y1 - y0, fill=False, ec="#b8860b", ls=ls, lw=1.2))
    x0, x1, y0, y1 = P2_AREA
    xa, xb = sorted((sgn * (ROOT + x0), sgn * (ROOT + x1)))
    ax.add_patch(Rectangle((xa, -y1), xb - xa, y1 - y0, fill=False, ec="#b8860b", ls="-.", lw=1.0))
    for x, y in wing_tiles:
        xa = sgn * (ROOT + x) if sgn > 0 else -(ROOT + x + TILE)
        ax.add_patch(Rectangle((xa, -y - TILE), TILE, TILE, fc=col, ec="w", lw=0.6, alpha=0.9))
# body + tail
body = [(-28, 80), (28, 80), (32, 0), (32, -120), (-32, -120), (-32, 0)]
ax.add_patch(Polygon(body, closed=True, fc="#e6e0cc", ec="k", lw=0.8, zorder=0))
ax.add_patch(Polygon([(-50, 80), (0, 125), (50, 80)], closed=True, fc="#e6e0cc", ec="k", lw=0.8))
tail = [(-TAIL_W0 / 2, TAIL_ROOT_V), (TAIL_W0 / 2, TAIL_ROOT_V), (TAIL_W1 / 2, TAIL_ROOT_V - TAIL_L), (-TAIL_W1 / 2, TAIL_ROOT_V - TAIL_L)]
ax.add_patch(Polygon(tail, closed=True, fc="#f3efe2", ec="k", lw=0.8))
for x, y in body_tiles + tail_tiles:
    ax.add_patch(Rectangle((x, y), TILE, TILE, fc="#d62728", ec="w", lw=0.6, alpha=0.9))
# charger + wiring sketch
ax.add_patch(Rectangle((-12, 40), 24, 16, fc="k")); ax.text(0, 60, "BQ25798\n+2S 650", ha="center", fontsize=7)
for sgn, col in ((1, "#1f77b4"), (-1, "#2ca02c")):
    ax.plot([sgn * (ROOT + 46), sgn * ROOT, sgn * 12], [-8, -4, 48], color=col, lw=1.2)
ax.plot([0, 0], [20, 40], color="#d62728", lw=1.2)
ax.text(0, -258, "S3 body+tail 12s (4+8)", ha="center", color="#d62728", fontsize=9)
ax.text(ROOT + 120, 25, "S2 right wing 12s (P1 8 + P2 4)", color="#1f77b4", fontsize=9, ha="center")
ax.text(-ROOT - 120, 25, "S1 left wing 12s", color="#2ca02c", fontsize=9, ha="center")
ax.text(-640, -295, f"Tiles: C60 1/16 cuts {TILE:.2f} mm, {GAP:.0f} mm flex gaps, {n_tot} tiles, "
        f"{n_tot*P_tile:.1f} W STC, {m_add:.0f} g added incl. charger.\nGold dashed = rev C.3 P1 frame 115x70; "
        f"solid = proposed 130x70; dash-dot = P2 inner 70x75.  Body (200 mm) and tail outline assumed: sibling agents own them.",
        fontsize=7.5)
ax.set_aspect("equal"); ax.set_xlim(-660, 660); ax.set_ylim(-310, 140)
ax.set_title("SOPDU solar layout (top view, mm) - 3 parallel 12-cell strings into one buck-boost MPPT charger")
ax.set_xlabel("span, mm"); ax.set_ylabel("fore-aft, mm")
fig.tight_layout(); fig.savefig(OUT + "layout.png", dpi=150)
print(json.dumps(out, indent=1))
