# =====================================================================
# REV C.4 — lighter spar bosses (improve/01_bosses). Overrides BOSS_LEN only; boss_r, the LE
# strip, the fold line, the channel starts and the rod cut list are unchanged.
#  (1) Boss length per spar: 3.5 on the 6/4 doubler (P1, P2), 4.0 on the 4/2.5 tube (P3, P4),
#      centred on the rod channel inside the boss (X = root + tan14 * (y_ch0 + R) / 2).
#  (2) SADDLE: the ring is cut at Z = SPAR_Z + c (c 1.2 doubler -> Z 5.6, 1.0 tube -> Z 5.4):
#      an open-top C wrapping 225 / 236 deg of the spar, 0.23 / 0.25 mm snap. The ring top carried
#      no rod-root load (2D FE, improve/01_bosses/root_fe.py); the rev C.3 LE fabric wrap now
#      carries the pull-off / hoop load between and over the saddles. No teardrop roof, no bridge.
#  (3) Aft GUSSET: the foot runs at full vein height aft to Y = R + g and a 45-deg ramp rises from
#      it to the ring at the spar axis (g 2.0 doubler, 1.0 tube). Root rotational compliance of
#      the doubler roots drops from 27 to 16 mm equivalent rod length (tube 1.4 -> 1.3).
#  The P4 tip end boss (END_BOSS_LEN 4.0) gets the same saddle profile.
# =====================================================================
BOSS_LEN_DBL = 3.5
BOSS_LEN_TUBE = 4.0
def boss_len(x): return BOSS_LEN_DBL if x <= SPAR_DOUBLER_X1 else BOSS_LEN_TUBE
BOSS_SADDLE = True
def boss_saddle_c(x): return 1.2 if x <= SPAR_DOUBLER_X1 else 1.0
def boss_gusset(x): return 2.0 if x <= SPAR_DOUBLER_X1 else 1.0
BOSS_CENTER_ON_CHANNEL = True
