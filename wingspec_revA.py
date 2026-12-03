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
