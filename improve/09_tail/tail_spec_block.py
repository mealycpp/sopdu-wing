# Proposed wingspec.py block (NOT merged; copy below the REV C.3 block if accepted).
# =====================================================================
# TAIL rev T.1 (agent 09) -- all-moving V-fan tail, rev C rod/fabric method.
# Body frame: x mm aft of the wing spar (root LE), y right, z up (z 0 = boom axis = CG height).
# =====================================================================
TAIL_GAMMA_DEG = 35.0            # dihedral of each half (V); horizontal share cos^2 = 0.67, vertical sin^2 = 0.33
TAIL_APEX_X = 400.0              # root LE of the tail halves
TAIL_ROOT_Y = 14.0               # half root offset from the boom axis (hub half-width)
TAIL_CR, TAIL_CT, TAIL_SPAN, TAIL_LE_SWEEP = 198.0, 165.0, 154.0, 20.0   # per half; span measured along the dihedral
TAIL_HINGE_FRAC = 0.28           # hinge (4/2.5 tube) at 55.4 mm aft of the root LE, perpendicular to the boom
TAIL_NOTCH = (33.0, 34.0)        # inboard TE fork notch: starts 33 mm aft of the hinge, meets the TE 34 mm out
TAIL_LE_CHAMFER = (13.0, 12.0)   # root-LE corner chamfer (clears the other half at +-25 deg)
TAIL_RAY_FOCUS = (-60.0, -140.0) # panel CAD frame (X span along the hinge, Y aft of the hinge)
TAIL_RAY_SPACING = 40.0          # -> 6 rods of 1.0 per half, max membrane span 30.4 mm
TAIL_HINGE_TUBE = (4.0, 2.5, 160.0)   # wing spar stock, CA'd to all 7 keyhole bosses = drive shaft
TAIL_BOOM = (6.0, 4.0)           # wing doubler stock; x 170 (fuselage socket) .. 450 (hub socket)
TAIL_NEUTRAL_DEG = -2.3          # servo neutral = tail incidence to the boom (TE up) = 12 m/s trim
WING_INCIDENCE_TO_BOOM_DEG = 4.0 # wing root chord to the boom axis (body ~level at 12 m/s)
WING_ABOVE_CG = 40.0             # assumed wing (spar) height above the CG / boom axis
TAIL_THROW_DEG = 25.0            # +-25 deg about neutral, mixed: pitch = (R+L)/2, yaw = (R-L)/2
CG_X_TARGET, CG_X_FWD, CG_X_AFT = 30.0, 20.6, 40.3   # mm aft of the spar (MAC 187.8 mm)
