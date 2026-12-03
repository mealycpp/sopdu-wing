"""
SOPDU bionic-bird wing -- SHARED SPEC (single source of truth).
Every agent imports this. Do NOT redefine these numbers locally.

Units: mm.  Global WING frame (right wing):
  X = spanwise, root -> tip (flapping pivot at X=0)
  Y = chordwise, leading edge -> trailing edge (spar centerline at Y=0)
  Z = up (print bed is Z=0; panels print flat, top surface up)
All part STLs are exported IN THIS GLOBAL FRAME so the assembly is just a union.
Print-plate placement (translate to bed origin) is done separately by the print-prep agent.

Printer: Bambu Lab, 256 x 256 mm bed assumed (X1C / P1S / A1). Keep every part
footprint <= 240 x 240 (8 mm margin each side).
"""
import math
import numpy as np

# ---------------- carbon spar ----------------
SPAR_OD = 4.0            # carbon tube outer diameter
SPAR_ID = 2.5
SPAR_X0 = 8.0            # spar starts inside root fitting
SPAR_X1 = 585.0          # spar ends inside tip panel
SPAR_Z = 3.3             # spar centerline height above bed when panel prints flat

# ---------------- TPU spar sleeve (on every feather panel) ----------------
SLEEVE_BORE = 4.25       # slip fit on 4.0 tube (TPU shrinks/grips)
SLEEVE_WALL = 1.2
SLEEVE_FLAT = True       # D-shaped: flat bottom at Z=0 for bed adhesion
# sleeve outer radius = SLEEVE_BORE/2 + SLEEVE_WALL = 3.325 -> top of sleeve at Z ~ 6.6

# ---------------- membrane / fabric ----------------
FABRIC_Z = 0.4           # PAUSE height: print 2 layers (0.2 mm) of vein base,
                         # pause, tape ripstop to bed-side layers, resume.
LAYER = 0.2
MEMBRANE_Y0 = 3.5        # membrane/veins start just aft of the spar sleeve

# ---------------- panels (spanwise ranges, global X) ----------------
# 5 mm shingle overlap: outboard panel's inboard edge lies UNDER inboard panel's outboard edge.
PANELS = {
    "P1": (40.0, 180.0),   # root panel, carries solar cell frame
    "P2": (175.0, 315.0),
    "P3": (310.0, 450.0),
    "P4": (445.0, 590.0),  # tip panel, slotted primary feathers ("fingers")
}
OVERLAP = 5.0
# sleeves must NOT overlap: each panel's sleeve covers [x0 + OVERLAP/2, x1 - OVERLAP/2]
# except P1 sleeve starts at 40 and P4 sleeve ends at SPAR_X1.

# ---------------- veins (TPU 95A) ----------------
# stiffness tapers root -> tip: this is what produces passive twist (more at tip).
VEIN_SWEEP_DEG = 14.0     # veins sweep aft AND outboard (like feather rachises)
VEIN_PITCH = 22.0         # spanwise spacing of primary veins at the spar
def vein_height(x):       # total vein height above bed (incl. 0.4 base) -- 1.0 at root, 0.6 at tip
    t = np.clip((x - 40.0) / 550.0, 0, 1)
    return 1.0 - 0.4 * t
def vein_width(x):        # 1.8 at root, 1.0 at tip (multiples of ~0.45 nozzle line)
    t = np.clip((x - 40.0) / 550.0, 0, 1)
    return 1.8 - 0.8 * t
RIM_WIDTH = 1.2           # trailing-edge / panel-edge rim
RIM_HEIGHT = 0.6
CROSS_VEIN_EVERY = 45.0   # chordwise spacing of thin cross-veins (secondary, 0.8 wide, 0.4 tall)

# ---------------- planform (bird-like, falcon/gull blend) ----------------
# chord measured from spar centerline (Y=0) to trailing edge, as a function of X.
_PLAN_X = np.array([40, 120, 180, 250, 315, 380, 450, 520, 590], float)
_PLAN_C = np.array([210, 212, 210, 204, 194, 178, 156, 128, 96], float)
def chord(x):
    return float(np.interp(x, _PLAN_X, _PLAN_C))
def trailing_edge_y(x):
    return chord(x)

# P4 tip: 5 slotted primaries ("fingers") beyond X=470 -- separated by ~4 mm slots,
# each finger ~ 22 mm wide, swept back, rounded tips, outermost reaches X=590.
N_PRIMARIES = 5

# ---------------- solar frame on P1 ----------------
SOLAR_FRAME = dict(x0=55.0, x1=170.0, y0=10.0, y1=80.0, rim=2.0, height=1.2)
# flat frame the flexible cell sits in; pocket floor = membrane

# ---------------- root fitting (rigid, PETG-CF or PA6-CF, NOT TPU) ----------------
PIVOT_PIN_D = 3.0         # flapping hinge pin, axis along Y at X=0, Z=SPAR_Z
SPAR_SOCKET_DEPTH = 32.0  # spar inserts from X=8 to X=40
DRIVE_ARM_X = -16.0       # pushrod hole inboard of pivot (crank-rocker link)
PUSHROD_HOLE_D = 2.0
ROOT_RIB_X = 40.0         # rigid root rib along chord, clamps P1 root edge

# ---------------- mass targets (one wing) ----------------
TPU_DENSITY = 1.21e-3     # g/mm^3
FABRIC_GSM = 31.0         # Icarex PC31 / ripstop ~31 g/m^2
TARGET_WING_MASS_G = 40.0 # one half-wing incl. spar, excl. root fitting

OUT = "/home/rscl/sopdu-wing/out"

# =====================================================================
# REV B (overrides rev A above) — from ANALYSIS.md. TPU-only veins were
# ~1000x too soft (wing feathers out, zero lift); 4/2.5 spar overstressed.
# =====================================================================
REV = "B"

# carbon rod bonded into a groove on top of every primary vein / finger rachis
def vein_rod_d(x):
    if x < 250: return 1.0
    if x < 400: return 0.9
    if x < 480: return 0.8
    if x < 540: return 0.7
    return 0.6
def vein_width(x):  return vein_rod_d(x) + 0.8      # 1.8 root -> 1.4 tip
def vein_height(x): return 0.4 + vein_rod_d(x)      # 1.4 root -> 1.0 tip
def groove_width(x): return vein_rod_d(x) + 0.1     # open-top groove, centered on vein
def groove_depth(x): return vein_rod_d(x)           # floor at Z=0.4 (fabric level)
# vein height/width are CONSTANT along each vein (taken at its root X); do not taper
# the width toward the TE any more (rod needs its groove all the way). Rod stops 3 mm
# before the rim; groove ends there too.

# rims and cross-veins: 2 layers above fabric (bond strength)
RIM_HEIGHT = 0.8
CROSS_VEIN_HEIGHT = 0.8
CROSS_VEIN_WIDTH = 0.8

# spar doubler: 6/4 carbon tube epoxied over the 4/2.5, X 8..310
SPAR_DOUBLER_OD = 6.0
SPAR_DOUBLER_ID = 4.0
SPAR_DOUBLER_X0 = 8.0
SPAR_DOUBLER_X1 = 310.0
def spar_od(x): return SPAR_DOUBLER_OD if x <= SPAR_DOUBLER_X1 else SPAR_OD
def sleeve_bore(x): return spar_od(x) + 0.25        # 6.25 inboard of 310, 4.25 outboard
SPAR_Z = 3.3   # unchanged: spar centerline; with 6 mm doubler the boss OD is 6.25+2.4=8.65
               # so boss bottom would sit below Z=0 -> bosses are D-shaped with flat bottom at
               # Z=0 and spar centerline raised for inboard panels:
SPAR_Z_INBOARD = 4.4   # for X <= 310 (6.25 bore + 1.2 wall -> R=4.325, flat base at Z=0)
def spar_z(x): return SPAR_Z_INBOARD if x <= SPAR_DOUBLER_X1 else SPAR_Z

# sleeves: NO continuous sleeve. Short D-shaped bosses only:
BOSS_LEN = 6.0        # one boss centered on each primary-vein root that lies on this panel's spar
END_BOSS_LEN = 4.0    # plus one boss at each end of the panel's spar span (collar seats)
BOSS_WALL = 1.2
# bosses are joined to each other by a 1.6 wide x RIM_HEIGHT leading-edge strip at Y = R_boss-0.8
# so the panel stays one solid. Bosses get CA'd to the spar (anti-rotation).

# root interface (from root agent): rib occupies X 40..43.6, clamp slot bottom at X 41.6
P1_INBOARD_X = 41.6
P1_SPAR_START_X = 43.6
ROOT_CLAMP_HOLES = [(42.8, 30.0), (42.8, 120.0)]   # 2.2 mm holes through P1 inboard rim
ROOT_SOCKET_BORE = 6.1   # root fitting socket now takes the 6 mm doubler

# veins start at Y such that they fuse into the boss / leading strip
VEIN_Y0 = 2.0

# =====================================================================
# REV B.1 — integration corrections (assembly agent). These override the
# rev B block above.
# =====================================================================
# (1) The spar is ONE straight tube: its centerline Z must be identical in the
#     wing frame for every panel. A thicker doubler only needs a bigger bore on
#     the same axis. SPAR_Z_INBOARD/spar_z() split above was inconsistent (1.1 mm
#     kink at X=310) -> replaced by a single centerline.
SPAR_Z = 4.4
SPAR_Z_INBOARD = SPAR_Z
def spar_z(x): return SPAR_Z
# boss outer radius: 4.325 on the doubler (X<=310), 3.325 on the bare 4 mm tube;
# every boss is a D: half-round top + rectangular pedestal down to Z=0.
def boss_r(x): return sleeve_bore(x) / 2 + BOSS_WALL

# (2) collars clamp the bare spar between neighbouring panels' end bosses.
COLLAR_L = 6.0
#   177.5 on the 6 mm doubler; the P2/P3 collar is shifted +0.9 so it sits fully
#   on the 4 mm tube (doubler ends at 310.0); 447.5 on the 4 mm tube.
COLLAR_X = [177.5, 313.4, 447.5]
COLLAR_GAP = 0.2           # axial gap boss <-> collar
# spar span on each panel = where its bosses may sit (end bosses at both ends)
PANEL_SPAR = {
    "P1": (P1_SPAR_START_X, COLLAR_X[0] - COLLAR_L / 2 - COLLAR_GAP),   # 43.6 .. 174.3
    "P2": (COLLAR_X[0] + COLLAR_L / 2 + COLLAR_GAP, 309.8),             # 180.7 .. 309.8 (all on doubler)
    "P3": (COLLAR_X[1] + COLLAR_L / 2 + COLLAR_GAP, COLLAR_X[2] - COLLAR_L / 2 - COLLAR_GAP),  # 316.6 .. 444.3
    "P4": (COLLAR_X[2] + COLLAR_L / 2 + COLLAR_GAP, SPAR_X1 - COLLAR_GAP),                   # 450.7 .. 584.8
}
# P1 inboard edge starts at 41.6 (inside the rib clamp slot); P1 X range becomes 41.6..180
PANELS = dict(PANELS); PANELS["P1"] = (P1_INBOARD_X, PANELS["P1"][1])
P1_ROOT_RIM_X1 = 44.6      # wide inboard rim 41.6..44.6 carries the clamp holes; veins start at 44.6
P1_CLAMP_KEEPOUT_R = 3.4  # no vein within this radius of a clamp hole (rib clamp bosses reach X=45.8)
CLAMP_HOLE_D = 2.2

# (3) leading-edge strip: front edge 0.8 inside the boss footprint (fuses with the
#     pedestals), 2.0 wide so the fabric LE edge gets a 1.2 mm bond aft of the bosses.
LE_STRIP_W = 2.0
def le_strip_y0(x): return boss_r(x) - 0.8
# fabric: one sheet over the whole panel footprint at the Z=0.4 pause; the boss
# pedestals and the LE strip are printed THROUGH it (fabric encapsulated at Z=0.4,
# well below the bores). After printing, trim the fabric along the front of the LE
# strip / bosses. Fabric mass is counted from Y = boss_r aft.
FABRIC_ENCAPSULATED_IN_BOSSES = True

# (4) veins: unified centerline for every panel (global grid X = 40 + 22 k at Y=0)
VEIN_CURVE = 6.0           # extra outboard bow at Y = VEIN_CURVE_REF
VEIN_CURVE_REF = 190.0
ROD_END_CLEAR = 3.0        # groove/rod stops 3 mm before the rim
OVERLAP_VEIN_GAP = 0.2     # outboard panel's veins/strip start 0.2 outboard of the inboard panel's edge
SOLAR_FRAME = dict(SOLAR_FRAME); SOLAR_FRAME["height"] = 1.8   # cell rests on the 1.4 vein tops

# (5) densities for mass reports
PETG_CF_DENSITY = 1.30e-3
CARBON_DENSITY = 1.55e-3

# =====================================================================
# REV B.2 — independent print/fit review (agent 10). Overrides the blocks
# above. No change to rod diameters, spar/doubler sizes or the planform.
# =====================================================================
# (1) Groove side walls were (rod+0.8 - (rod+0.1))/2 = 0.35 mm: below one 0.4-nozzle
#     line, so Arachne either drops them or prints a starved 0.35 bead on fabric.
#     Walls are now one full 0.45 line each side.
VEIN_WALL = 0.45
GROOVE_CLEAR = 0.1                      # groove = rod + 0.1 (unchanged)
def groove_w_d(d): return d + GROOVE_CLEAR
def vein_w_d(d): return d + GROOVE_CLEAR + 2 * VEIN_WALL      # 2.0 / 1.9 / 1.8 for 1.0 / 0.9 / 0.8 rods
def vein_width(x): return vein_w_d(vein_rod_d(x))
# (2) Vein tops on a 0.2 layer boundary. 0.4 + 0.9 = 1.3 (and 1.1 for 0.7) falls on a
#     layer MID-plane, so the slicer may print it 1.2 or 1.4 at random. Groove depth is
#     the rod diameter rounded DOWN to whole layers (never < 0.75 d): the wall top still
#     sits >= 0.25 mm above the rod centre, the rod stands <= 0.1 proud. TPU carries ~0
#     of the vein EI (ANALYSIS.md), so the structural model is unchanged.
def groove_depth_d(d):
    g = math.floor(d / LAYER + 1e-6) * LAYER
    assert g >= 0.75 * d - 1e-9
    return round(g, 3)
def vein_top_d(d): return round(FABRIC_Z + groove_depth_d(d), 3)     # 1.4 / 1.2 / 1.2
def vein_height(x): return vein_top_d(vein_rod_d(x))
def groove_width(x): return groove_w_d(vein_rod_d(x))
def groove_depth(x): return groove_depth_d(vein_rod_d(x))
# (3) Keyhole bosses: the D-pedestal shoulders outside the 45-degree tangents are
#     removed (still support-free). Profile = ring + 45-deg V under it + a full-width
#     foot up to the local vein-top height so the veins and LE strip still fuse over
#     their full height. (4) Bores are truncated teardrops: 45-deg roof flanks, flat
#     0.83 r bridge at the tangent height -> no sagging roof to ream (TPU does not ream).
BOSS_KEYHOLE = True
def boss_foot_h(x): return max(RIM_HEIGHT, vein_top_d(vein_rod_d(x)))
BORE_TEARDROP = True
# (5) Doubler-end tolerance: P2's last end boss (6.25 bore) must sit on the doubler and
#     collar 2 must sit on the bare 4 mm tube, so the glued doubler end had to land in
#     X 309.8..310.4 (0.6 mm window). P2's spar span now ends at 309.3 -> window
#     309.3..310.4 (target 310.0, +-0.5 with a stop block).
PANEL_SPAR = dict(PANEL_SPAR)
PANEL_SPAR["P2"] = (PANEL_SPAR["P2"][0], 309.3)
# (6) Solar frame rim 2.0 -> 1.2 (mass), still 1.8 tall.
SOLAR_FRAME = dict(SOLAR_FRAME); SOLAR_FRAME["rim"] = 1.2
# (7) P4 finger barbs: middle pair dropped (s = 0.25 and 0.65 kept).
P4_BARB_S = (0.25, 0.65)
# (8) Spar tip plug: dome truncated to a 3.0 mm flat so it stands on the bed.
TIP_PLUG_FLAT_D = 3.0

# =====================================================================
# REV C — enclosed rod channels printed in place + less hand assembly
# =====================================================================
REV = "C"
# Each primary vein / finger rachis gets a CLOSED channel:
#   floor at FABRIC_Z (0.4); channel width = rod + 0.10; walls 0.45 each side
#   channel depth rounded UP to whole layers: ceil((rod+0.10)/LAYER)*LAYER
#   rods are dropped in at PAUSE 2 = channel top; then 2 roof layers (0.4) are printed.
# ONE pause-2 height per panel (use the panel's largest rod) so there are only 2 pauses per panel.
ROOF_LAYERS = 2
CHANNEL_CLEAR = 0.10
CHANNEL_WALL = 0.45
def channel_depth(rod):
    import math
    return math.ceil(round((rod + CHANNEL_CLEAR) / LAYER, 6)) * LAYER
def pause2_z(panel_max_rod):        # Z where the printer pauses for rod insertion
    return round(FABRIC_Z + channel_depth(panel_max_rod), 3)
def vein_top_z(panel_max_rod):      # channel top + roof
    return round(pause2_z(panel_max_rod) + ROOF_LAYERS * LAYER, 3)
# Rod must sit at least 0.1 below pause2_z (nozzle clearance) -> guaranteed by CHANNEL_CLEAR rounding.
# Channel runs INTO the root boss (rod root captured by the boss) and stops 3 mm before the rim.

# Skewed panel joints: inboard/outboard panel edges run PARALLEL to the vein direction
# (VEIN_SWEEP_DEG), pivoting at the spar at the PANELS X values, so every primary vein's
# channel is rooted on its own panel's spar boss. Panel footprints become parallelograms
# (~+52 mm in X at the trailing edge); must still fit 240x240. 5 mm shingle overlap kept,
# measured perpendicular... keep it measured along X.

# Root snap (replaces the 2 M2 clamp screws): P1 inboard edge band X 41.6..43.6 is
# 1.0 tall with a ridge 0.8 wide x 0.6 tall on top centered at X=42.6 along the whole chord;
# root_rib slot (open on outboard face, X 41.6..43.6) is 1.05 high from Z=-0.05 and has a
# relief groove 0.9 wide x 0.65 deep upward centered at X=42.6 -> the ridge clicks into it.
ROOT_CLAMP_HOLES = []
ROOT_SNAP_RIDGE = dict(x=42.6, w=0.8, h=0.6, band_h=1.0)
ROOT_SNAP_RELIEF = dict(x=42.6, w=0.9, h=0.65, slot_h=1.05)

# Collar pegs (replace loose pins): panel agent publishes the hole positions here
# (written by gen panels into parts/collar_peg_holes.json), hardware agent reads them.
COLLAR_PEG_D = 1.5        # hole in TPU; collar peg is 1.6 (press/snap)

# ---------------- REV C panel block (panel agent; overrides the panel lines above) ----------------
# largest rod per panel -> pause 2 / vein top (P4 keeps its rev B 0.8 rods: base vein + fingers)
PANEL_MAX_ROD = {"P1": 1.0, "P2": 1.0, "P3": 0.9, "P4": 0.7}
# -> pause2 1.6 / top 2.0 (P1, P2), 1.4 / 1.8 (P3), 1.2 / 1.6 (P4)
# REV C rod override: ALL P4 rods (base vein + 5 finger rachises) are 0.7 (rev B: 0.8).
# Deviation from the analysis schedule: the analysis wanted 0.7 for X 480..540 and 0.6 outboard;
# P4 uses 0.7 throughout (one pause-2 height, simpler cut list). 0.8 gave tip twist ~5 deg, L/W < 1.
P4_ROD_D = 0.7
_vein_rod_d_revB = vein_rod_d
def vein_rod_d(x):
    return P4_ROD_D if x >= 445.0 else _vein_rod_d_revB(x)
P4_BASE_ROOT = 458.0        # P4 base (hand-line) vein = grid vein 458, swept with the joints
def joint_edge_x(x_pivot, y):   # skewed panel edge, parallel to the vein centerlines, pivot at Y=0
    return x_pivot + math.tan(math.radians(VEIN_SWEEP_DEG)) * y + VEIN_CURVE * (y / VEIN_CURVE_REF) ** 2
# load-driven secondary structure (membrane spans <= 30 mm between rod veins everywhere ->
# no chordwise cross-veins; rims are 2 extrusion lines; see out/BUILD_NOTES.md rev C)
RIM_WIDTH_C = 0.9
CROSS_VEINS_C = False       # P1..P3 and P4 bay; the P4 finger barbs are kept
LE_STRIP_W_C = 2.0
# bosses: one per primary-vein root; end bosses only where no collar peg covers the seat:
#   P1 inboard end dropped (the root snap band locates P1), P2/P3/P4 inboard and P3 outboard
#   end bosses dropped (collar pegs locate the panels); P4 tip end boss kept (tip-plug stop);
#   P4: 1 support boss (grid 502) where finger 0 LE is bonded to the LE strip.
P4_SUPPORT_BOSS_ROOTS = (502.0,)   # finger 0 LE lies on the LE strip from X~458 to ~520
PEG_PAD_R = 1.65            # solid TPU pad round each collar-peg hole (2 lines round the 1.5 hole)
PEG_PAD_H = 0.8
PEG_Y = (6.0, 9.5)          # peg rows; x = overlap centre on the skewed joint (parts/collar_peg_holes.json)
SOLAR_FRAME = dict(SOLAR_FRAME); SOLAR_FRAME["height"] = 2.0   # flush with the 2.0 P1 vein tops: frame lip + veins = cell seat
SOLAR_CORNER = dict(leg=6.0, height=2.4)   # 4 L-shaped corner locators 0.4 proud of the seat (was a full 2.4 wall)
SOLAR_FRAME["rim"] = 0.9   # 2 lines: the frame only locates the cell (carries no load)

# =====================================================================
# REV C.1 (owner constraint): the ONLY rod is uxcell solid pultruded carbon 1.0 x 305 mm.
# Every vein / finger rod is 1.0 -> one channel 1.1 x 1.2, pause 2 at Z 1.6, vein top 2.0 on
# every panel. The analysis stiffness schedule (1.0/0.9/0.8/0.7/0.6) is recovered by
#   (a) rod pitch: rods only on these grid veins (22 mm inboard of X 250, alternating
#       22/44 = 33 mm mean for X 250..400, 44 mm for X 400..480; max membrane span 44 mm
#       -> sag <= 1.1 mm at 177 Pa); the other grid veins are removed (no TPU vein, no boss);
#   (c) P4 fingers: rod only over the inboard FINGER_ROD_FRAC (70 %) of each rachis (TPU-only
#       tip); finger tip compliance = 0.64x / 1.31x the 0.7/0.6 schedule at E_TPU 26 / 9.2 MPa.
# (b) partial-chord rods on the main panels were rejected: 2-3x twist scatter over E_TPU 9-60 MPa.
# =====================================================================
ROD_D = 1.0
ROD_BAR_L = 305.0
ROD_KERF = 1.0
PANEL_MAX_ROD = {"P1": 1.0, "P2": 1.0, "P3": 1.0, "P4": 1.0}
P4_ROD_D = 1.0
def vein_rod_d(x):
    return ROD_D
RODDED_ROOTS = (18.0, 40.0, 62.0, 84.0, 106.0, 128.0, 150.0, 172.0,      # P1 (18, 40 rib-rooted)
                194.0, 216.0, 238.0, 260.0, 304.0,                         # P2 (282 dropped)
                326.0, 370.0, 414.0,                                       # P3 (348, 392, 436 dropped)
                458.0)                                                     # P4 base vein
FINGER_ROD_FRAC = 0.70   # robust choice: L/W >= 1.05 at 14 deg for E_TPU 9.2..26 MPa (0.65 fails at 9.2, 0.75 at 26)

# =====================================================================
# REV C.2 (independent maker review). Overrides CHANNEL_CLEAR only.
# uxcell 1.0 rods measure 0.95-1.05, and a 1.1 slot between two single 0.45 TPU lines prints
# ~0.05-0.15 narrow, so a 1.05 rod would ride on the walls at pause 2 and stand proud of the
# nozzle path. Channel width 1.0 + 0.20 = 1.20 (vein 2.1 wide). Depth is unchanged:
# ceil(1.20 / 0.2) * 0.2 = 1.2 -> pause 2 stays at Z 1.6, vein top 2.0; a 1.05 rod on 0.1 fabric
# tops out at Z 1.55, 0.25 below the nozzle on the first roof layer (Z 1.8).
# =====================================================================
CHANNEL_CLEAR = 0.20
assert pause2_z(ROD_D) == 1.6 and vein_top_z(ROD_D) == 2.0

# =====================================================================
# REV C.3 — fabric leading-edge WRAP (sail-luff). Between the spar bosses the membrane was not
# attached to the spar: its leading edge (front of the LE strip, Y = boss_r - 0.8) sat ~1 mm
# below the spar with an open slot 22-44 mm long between bosses (leak + LE flutter).
# The fabric sheet now carries a forward FLAP that is NOT trimmed: it lies flat on the bed in
# front of the panel during the print (nothing is printed there except the notched-out bosses),
# and after the panel is on the spar it wraps forward under the spar, round the leading edge,
# over the top and back down onto the top of the TPU LE strip, where it is bonded.
# Flap width = full wrap path (fold line -> under spar -> round the front -> over the top ->
# front-top edge of the LE strip; computed below, fabric 0.08 thick) + WRAP_BOND_LAND.
# (pi*R + land would only reach the top of the spar; the loop back to the strip is ~2x that.)
# Notched at every boss (boss length + 1 mm each side) and every collar (collar length + 1 mm
# each side) so the flap passes them; under the boss foot the fabric still starts at the fold
# line (sandwiched at Z 0.4 between Y = fold line and the boss flank), as before.
# The TPU LE strip is unchanged (2.0 x 0.8): the bond land is the strip top (2 mm) + 4 mm of
# fabric-on-fabric aft of it.
# =====================================================================
WRAP_BOND_LAND = 6.0
WRAP_NOTCH_CLEAR = 1.0
WRAP_FABRIC_T = 0.08
def wrap_loop_len(spar_od, y_fold, z_a=FABRIC_Z, z_b=RIM_HEIGHT):
    """Fabric path from the fold line (y_fold, Z 0.4) forward under the spar, round the leading
    edge and over the top, down to the strip's front-top edge (y_fold, Z 0.8)."""
    R = spar_od / 2 + WRAP_FABRIC_T / 2
    def tang(py, pz, side):
        dy, dz = py, pz - SPAR_Z
        L = math.hypot(dy, dz)
        return math.atan2(dz, dy) + side * math.acos(R / L), math.sqrt(L * L - R * R)
    ta, la = tang(y_fold, z_a, -1)
    tb, lb = tang(y_fold, z_b, +1)
    arc = (ta - tb) % (2 * math.pi)
    return la + R * arc + lb
def wrap_flap_w(spar_od, y_fold):
    return wrap_loop_len(spar_od, y_fold) + WRAP_BOND_LAND

# =====================================================================
# REV D (wing integrator, improve/MERGE_QUEUE.md lead decisions D1-D5). Overrides everything above.
# Merged: 03 telescoped spar, 14 scarf + fatigue geometry, 15 fabric weight, 02 'rec' rims, 01 saddle
# bosses, 04 PA6-CF root, D2 rod-root BOND WINDOW, D3 gull-tip P4, 18/19 regenerated, 20 docs.
# =====================================================================
REV = "D"

# ---- D1 / 03 spar T1: pultruded 6/4 X 8..310 telescoped over pultruded 4/2.5 X 270..SPAR_X1 (40 mm
# bonded overlap). Outer diameters seen by the panels are unchanged (6.0 to X 310, 4.0 outboard).
SPAR_CORE_X0 = 270.0              # 4/2.5 starts here (inside the 6/4); SPAR_X0 = 8 is the 6/4 / socket start
# ---- D1 / 14: doubler end SCARF: 6/4 OD sanded from 6.0 at X 295 to a 0.2 mm wall (OD 4.4) at X 310,
# small epoxy fillet KEPT (do not wipe). No boss may sit on X 295..310 (see RODDED_ROOTS: 304 -> 282).
SPAR_SCARF_X = (295.0, 310.0)
def spar_od_true(x):              # real OD incl. the scarf (bores use spar_od(), i.e. 6.25 / 4.25)
    if x <= SPAR_SCARF_X[0]: return SPAR_DOUBLER_OD
    if x <= SPAR_SCARF_X[1]: return SPAR_DOUBLER_OD - (SPAR_DOUBLER_OD - 4.4) * (x - SPAR_SCARF_X[0]) / (SPAR_SCARF_X[1] - SPAR_SCARF_X[0])
    return SPAR_OD
# collar 2 moved 1.6 mm outboard, fully off the scarf end (ring X 312.0..318.0 on the bare 4/2.5)
COLLAR_X = [177.5, 315.0, 447.5]
COLLAR_CLAMP = 0.03               # 14: collar radial interference 0.075 -> 0.03 (all three collars)

# ---- D1 / 15 fabric: Icarex PC31 is 31 g/yd^2 = 37 g/m^2
FABRIC_GSM = 37.0

# ---- D1 / 02 'rec' rims
RIM_WIDTH_JOINT = 0.45            # joint edges (in the shingle overlap) + LE side of the outline: 1 line
RIM_WIDTH_FREE = 0.9              # trailing edge, gull-tip edges (free aero edges): 2 lines
LE_STRIP_W_C = 0.9                # P1..P3 (and gull P4) LE strip, narrowed from aft; fold line unchanged
SOLAR_RIM_C = 0.45                # P1 solar frame ring + corner locators, thinned from outside
VEIN_STUB_LOW = True              # vein body beyond channel end + VEIN_STUB_CAP printed at rim height 0.8
VEIN_STUB_CAP = 0.9

# ---- D1 / 01 saddle bosses (rev C.4 block) -- unchanged recipe
BOSS_LEN_DBL = 3.5
BOSS_LEN_TUBE = 4.0
def boss_len(x): return BOSS_LEN_DBL if x <= SPAR_DOUBLER_X1 else BOSS_LEN_TUBE
BOSS_SADDLE = True
def boss_saddle_c(x): return 1.2 if x <= SPAR_DOUBLER_X1 else 1.0
def boss_gusset(x): return 2.0 if x <= SPAR_DOUBLER_X1 else 1.0
BOSS_CENTER_ON_CHANNEL = True
# 14 strain relief (merged as an in-plane taper, compatible with the saddle + gusset): the vein body
# widens from 2.1 to the boss length over ROOT_RAMP_L aft of the gusset end (full vein height).
ROOT_RAMP_L = 6.0

# ---- D2 rod-root BOND WINDOW (analysis/revD/d2_root_fe.py, out/REVD_SUMMARY.md):
# every boss-rooted channel is UNROOFED over Y WINDOW_Y0 .. boss_r + WINDOW_AFT and a 1.2 slot (= channel
# width) is cut from the channel up into the bore, so the spar sits directly above the rod root. After the
# panel is snapped on the spar, thin laminating epoxy is wicked in through the open aft port (Y R..R+0.5):
# rod root bonded to the carbon spar. Root spring (FE, relative to Y0 = 3.5):
#   doubler 6/4: Le 0.18 mm (k ~ 3.2e4 N mm/rad), 4/2.5 tube: Le 1.23 mm (k ~ 4.8e3)   [REC TPU-only: 17.2 / 7.5 mm]
#   G1 (10 g at 100 mm aft of Y0): 5.58 / 5.76 mm  (pass <= 7.0; REC TPU-only 8.41 / 6.81)
# On the doubler the rod front end stops where the 6.0 surface clears a 1.05 rod on 0.1 fabric by 0.1 mm.
# The window spans the whole channel inside the boss (tube: from the channel start under the bore) and runs
# 0.1 beyond the gusset end (R + g), so no sub-line TPU sliver is left across the slot ends.
ROD_WINDOW = True
WINDOW_Y0_DBL = round(math.sqrt((SPAR_DOUBLER_OD / 2) ** 2 - (SPAR_Z - (FABRIC_Z + 1.2)) ** 2) + 0.05, 2)   # 1.13
WINDOW_Y0_TUBE = -(SPAR_OD / 2 + 0.125 + 1.2) - 0.1          # -3.425: through the ring front (no sliver); rod starts at -2.725
WINDOW_AFT = 0.1                                             # beyond the gusset end (R + boss_gusset)
ROOT_K_DBL = 3.2e4                # N mm / rad, twist-model root springs (bond window, epoxy E 3 GPa)
ROOT_K_TUBE = 4.8e3
ROOT_K_TPU_ONLY = (343.0, 782.0)  # dry window / rev C.4 TPU roots (doubler, tube) - failure case for the sim

# ---- C.1 rod layout, rev D: P2 outer rod 304 -> 282 (its boss would sit on the scarf X 295..310)
RODDED_ROOTS = (18.0, 40.0, 62.0, 84.0, 106.0, 128.0, 150.0, 172.0,      # P1 (18, 40 rib-rooted)
                194.0, 216.0, 238.0, 260.0, 282.0,                         # P2 (304 -> 282)
                326.0, 370.0, 414.0,                                       # P3
                458.0)                                                     # P4 first (standard) vein

# ---- D3 GULL-TIP P4: pointed swept tip, every rod rooted in its own spar boss, no fingers.
#   * TE: planform envelope up to GULL_TE_X0, then a cubic Bezier tangent to the envelope arriving at the
#     tip point at 45 deg (TE swept forward); tip rounded R GULL_TIP_R.
#   * outer LE: straight line through the tip point swept GULL_LE_SWEEP (from the span axis) aft of the spar end.
#   * rods: v458 standard (14 deg + curve); 3 fan rods rooted at equal spacing between 458 and the lead rod,
#     each aimed at equal arc-length stations of the TE; LEAD primary parallel to the swept LE, rooted in
#     the tip boss (which is also the axial stop on the tip plug). Spar shortened to end at that boss.
GULL_TIP = (590.0, 40.0)
GULL_TE_X0 = 512.0
GULL_LE_SWEEP = 45.0
GULL_TIP_R = 3.0
GULL_LEAD_OFFSET = 2.0           # lead rod centreline inside the swept LE edge (rim 0.9 + half vein 1.05)
GULL_N_FAN = 3
_ENV_X, _ENV_C = _PLAN_X.copy(), _PLAN_C.copy()        # rev A..C planform = ENVELOPE (never exceeded)
def envelope_te(x): return float(np.interp(x, _ENV_X, _ENV_C))
def _bez(P, t):
    P = np.asarray(P, float); t = np.asarray(t, float)[:, None]
    return (1 - t) ** 3 * P[0] + 3 * (1 - t) ** 2 * t * P[1] + 3 * (1 - t) * t ** 2 * P[2] + t ** 3 * P[3]
def _gull_te_pts(n=400):
    x0 = GULL_TE_X0; y0 = envelope_te(x0)
    s = (envelope_te(x0 + 1) - y0)
    d0 = np.array([1.0, s]) / math.hypot(1.0, s)
    T = np.array(GULL_TIP, float); d3 = np.array([1.0, -1.0]) / math.sqrt(2)
    P = [np.array([x0, y0]), np.array([x0, y0]) + 34.0 * d0, T - 30.0 * d3, T]
    return _bez(P, np.linspace(0, 1, n))
GULL_TE_PTS = _gull_te_pts()
def trailing_edge_y(x):
    if x <= GULL_TE_X0: return envelope_te(x)
    return float(np.interp(x, GULL_TE_PTS[:, 0], GULL_TE_PTS[:, 1]))
_tl = math.tan(math.radians(GULL_LE_SWEEP))
def gull_le_x(y):                  # swept outer LE edge: x as a function of y (passes the tip point)
    return GULL_TIP[0] - (GULL_TIP[1] - y) / _tl
def leading_edge_y(x):             # Y of the leading edge (0 = spar line) -- swept beyond the corner
    return max(0.0, GULL_TIP[1] - (GULL_TIP[0] - x) * _tl) if x > gull_le_x(0.0) else 0.0
def chord(x):                      # local chord (TE - LE) used by the strip / FE twist models
    return trailing_edge_y(x) - leading_edge_y(x)
# lead rod: parallel to the LE edge, GULL_LEAD_OFFSET inside -> root X at Y = 0
GULL_LEAD_ROOT = round(gull_le_x(0.0) - GULL_LEAD_OFFSET / math.sin(math.radians(GULL_LE_SWEEP)), 2)
# fan / lead rods swept > FAN_SWEEP_MIN from the chord line: channel starts FAN_CH_Y0 (still under the spar)
# and the boss is long enough to contain the swept channel from there to the boss aft face (+ 2 walls).
FAN_SWEEP_MIN = 18.0
FAN_CH_Y0 = -1.0
def fan_boss_len(sweep_deg, R=SPAR_OD / 2 + 0.125 + 1.2):
    t = math.radians(sweep_deg)
    return max(BOSS_LEN_TUBE, round((R - FAN_CH_Y0) * math.tan(t) + (ROD_D + CHANNEL_CLEAR) / math.cos(t) + 2 * CHANNEL_WALL, 1))
# tip boss = lead rod boss, centred on the channel at Y (FAN_CH_Y0 + R)/2; spar ends 0.2 beyond it
_R_t = SPAR_OD / 2 + 0.125 + 1.2
LEAD_BOSS_L = fan_boss_len(90.0 - GULL_LE_SWEEP)
_lead_xc = GULL_LEAD_ROOT + 0.5 * (FAN_CH_Y0 + _R_t) / _tl
SPAR_X1 = round(_lead_xc + LEAD_BOSS_L / 2 + COLLAR_GAP, 1)
PANELS = dict(PANELS); PANELS["P4"] = (445.0, GULL_TIP[0])
PANEL_SPAR = dict(PANEL_SPAR)
PANEL_SPAR["P3"] = (COLLAR_X[1] + COLLAR_L / 2 + COLLAR_GAP, COLLAR_X[2] - COLLAR_L / 2 - COLLAR_GAP)
PANEL_SPAR["P4"] = (COLLAR_X[2] + COLLAR_L / 2 + COLLAR_GAP, SPAR_X1 - COLLAR_GAP)
N_PRIMARIES = 0                    # no fingers any more
P4_SUPPORT_BOSS_ROOTS = ()
TIP_PLUG_SHOULDER_D = 5.0          # 01 bug fix: shoulder 5.0 > tip-boss bore 4.25 -> real axial stop

# ---- D1 / 04 root: current root_fitting.stl shape printed in PA6-CF (wet margin), rib PA6-CF, hardened
# 3 mm dowel pivot pin (h6, 60 HRC). Mass reports use PA6-CF.
PA6_CF_DENSITY = 1.09e-3
ROOT_MATERIAL = "PA6-CF (dry 12 h 80 C, store sealed)"

# ---- D9 L/R emboss (20 #12): raised panel tag (e.g. "P2 R") on the membrane, 2 layers on fabric
EMBOSS_H = 0.8                     # top Z (fabric 0.4 + 0.4)
EMBOSS_SIZE = 5.0                  # cap height, mm
# ---- D8 solar (16): P1 frame sized for 8 Maxeon C60 1/16 tiles (31.25 mm, 4 x 2); cells optional
SOLAR_FRAME = dict(SOLAR_FRAME); SOLAR_FRAME.update(x0=45.0, x1=175.0, y0=10.0, y1=80.0)
