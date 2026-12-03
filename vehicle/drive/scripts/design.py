"""SOPDU flapping drive rev D1 -- single source of numbers for the drive (frame: drive XZ = front view,
X lateral (+ = right wing), Z up, origin on the body centreline at the wing-pivot height; Y fore-aft (+ = aft,
same as wing Y)."""
import math, itertools, numpy as np
from gears import working_cd, tip_r, root_r
from kin import synth
G0 = synth(20.0, H=50.0)
XC_REL = G0['XC']                 # crank centre X relative to the wing pivot (-15.035)
H = G0['H']                       # crank centre below the pivot (50)
R_CRANK = {k: synth(k, XC=G0['XC'], H=G0['H'])['r'] for k in (20, 25, 30)}   # crank-pin radius per stroke
L_ROD = 50.0
# ---------------- gears (m, z, x, face) ----------------
GEARS = {
 'motor_pinion': dict(m=0.8, z=12, x=0.0, b=6.0, mat='bought: RS PRO 521-7231 POM (or ServoCity 2303-0003-0012 steel), 3 mm bore'),
 'c1_big':       dict(m=0.8, z=56, x=0.0, b=5.0, mat='PAHT-CF'),
 'c1_pin':       dict(m=0.8, z=13, x=0.25, b=10.0, mat='PAHT-CF'),
 'c2_big':       dict(m=0.8, z=53, x=-0.25, b=10.0, mat='PAHT-CF'),
 'c2_pin':       dict(m=1.25, z=16, x=0.2, b=10.0, mat='PAHT-CF'),
 'final':        dict(m=1.25, z=40, x=0.0, b=10.0, bB=6.0, mat='PAHT-CF'),
}
RATIO = (56 / 12) * (53 / 13) * (40 / 16)
CD01 = working_cd(0.8, 12, 56, 0, 0) + 0.10       # +0.10 printed-gear clearance on every printed mesh
CD12 = working_cd(0.8, 13, 53, 0.25, -0.25) + 0.10
CD23 = working_cd(1.25, 16, 40, 0.2, 0.0) + 0.10
CDAB = working_cd(1.25, 40, 40, 0, 0) + 0.10
P_HALF = -XC_REL + CDAB / 2       # wing-pivot half spacing (40.08)
A_C = np.array([CDAB / 2, -H]); B_C = np.array([-CDAB / 2, -H])
# ---------------- Y slabs (fore-aft) ----------------
Y = dict(rod=(-2.0, 2.0), R=(2.5, 14.5), F=(-14.5, -2.5), web=(-5.5, -2.5), FF=(-21.0, -15.0),
         plate_front=(-22.6, -21.0), plate_aft=(17.0, 18.6), knuckle=(-5.0, 5.0), boss_gap=0.2)   # rev D: 1.6 plates, 3.0 webs
WEB_R = R_CRANK[30] + 2.0 + 1.2   # front crank web radius (4 mm pin, 1.2 wall at the +-30 hole)
SHAFT_R = {'c1': 1.5, 'c2': 2.0, 'crank': 2.0}     # steel axles: c1 3 mm, c2 4 mm, crank stubs 4 mm
def tipR(k): g = GEARS[k]; return tip_r(g['m'], g['z'], g['x'])
CLR = 1.0
def layout(beta, gamma, delta):
    """beta: c2 direction from A centre (deg from -Z towards -X); gamma: c1 from c2; delta: motor from c1 (deg, 0 = -Z, + towards -X)"""
    d = lambda a: np.array([-math.sin(math.radians(a)), -math.cos(math.radians(a))])
    c2 = A_C + CD23 * d(beta); c1 = c2 + CD12 * d(gamma); mo = c1 + CD01 * d(delta)
    return c2, c1, mo
def check(c2, c1, mo):
    D = lambda p, q: float(np.hypot(*(p - q)))
    viol = []
    # slab R: final A, B, c2_pin ; axles c1
    if D(c2, B_C) < tipR('final') + tipR('c2_pin') + CLR: viol.append('R c2pin-B')
    for C in (A_C, B_C):
        if D(c1, C) < tipR('final') + SHAFT_R['c1'] + 2.5 + CLR: viol.append('R c1axle-final')
    if D(c1, c2) < tipR('c2_pin') + SHAFT_R['c1'] + 2.5 + CLR: viol.append('R c1axle-c2pin')
    if D(mo, A_C) < tipR('final') + 3 and False: pass
    # slab F: webs, c2_big, c1_pin
    for C in (A_C, B_C):
        if D(c2, C) < tipR('c2_big') + WEB_R + CLR: viol.append('F c2big-web')
        if D(c1, C) < tipR('c1_pin') + WEB_R + CLR: viol.append('F c1pin-web')
        if D(mo, C) < WEB_R + 2.5 + CLR: viol.append('F motorshaft-web')
    if D(mo, c2) < tipR('c2_big') + 2.5 + CLR: viol.append('F motorshaft-c2big')
    # slab FF: c1_big, motor pinion; axles c2 & crank stubs (hub r 4)
    # in FF the c2 axle and the crank stubs are bare 4 mm steel in a 5 mm spacer sleeve (R 2.5), tip clearance 0.5
    if D(c1, c2) < tipR('c1_big') + 2.5 + 0.5: viol.append('FF c1big-c2axle')
    for C in (A_C, B_C):
        if D(c1, C) < tipR('c1_big') + 2.5 + 0.5: viol.append('FF c1big-crankstub')
        if D(mo, C) < tipR('motor_pinion') + 2.5 + 0.5: viol.append('FF pinion-crankstub')
    if D(mo, c2) < tipR('motor_pinion') + 2.5 + 0.5: viol.append('FF pinion-c2axle')
    # motor body (R 14.5) in front of the front plate: nothing else there
    return viol
def extents(c2, c1, mo):
    zs = [A_C[1] - tipR('final'), c2[1] - tipR('c2_big'), c1[1] - tipR('c1_big'), mo[1] - 14.5]
    xs = [abs(A_C[0]) + tipR('final'), abs(c2[0]) + tipR('c2_big'), abs(c1[0]) + tipR('c1_big'), abs(mo[0]) + 14.5]
    return min(zs), max(xs)
def best_layout():
    best = None
    for b in range(-30, 91, 2):
        for g in range(-180, 181, 3):
            for dl in range(-180, 181, 5):
                c2, c1, mo = layout(b, g, dl)
                if check(c2, c1, mo): continue
                zmin, xmax = extents(c2, c1, mo)
                score = -zmin + 0.3 * max(xmax - 52, 0)
                if best is None or score < best[0]: best = (score, b, g, dl, zmin, xmax)
    return best
if __name__ == '__main__':
    print('ratio', RATIO, 'CD01', CD01, 'CD12', CD12, 'CD23', CD23, 'CDAB', CDAB, 'P_HALF', P_HALF)
    print({k: round(tipR(k), 2) for k in GEARS})
    print(best_layout())
