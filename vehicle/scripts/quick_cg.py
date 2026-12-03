import math, numpy as np
I = math.radians(9.0)
def d2b(p):  # drive frame (X lat, Y aft, Z up) -> body (x aft, y right, z up), drive pitched nose-up by I about y
    X, Y, Z = p; return np.array([Y * math.cos(I) + Z * math.sin(I), X, -Y * math.sin(I) + Z * math.cos(I)])
items = [  # name, g, body xyz
 ('wings (2 x 48.9 est.)', 97.8, [46.1, 0, -2]),
 ('drive', 89.67, d2b([0.2, -9.2, -50.4])),
 ('body (target)', 38.0, [-20, 0, -40]),
 ('tail (09) incl boom 280', 34.19, [438.9, 0, -10]),
 ('boom extension 110 mm', 2.7, [115, 0, -10]),
 ('servos 2x ES9051', 8.6, [-60, 0, -40]),
 ('FC+RX', 9.5, [-75, 0, -45]),
 ('wiring+XT30', 5.5, [-60, 0, -50]),
 ('misc', 3.0, [0, 0, -40]),
]
M = sum(i[1] for i in items); mom = sum(i[1] * np.asarray(i[2]) for i in items)
for batt in (45.0, 43.0):
    for xcg in (25, 30, 35):
        xb = (xcg * (M + batt) - mom[0]) / batt
        print(f'batt {batt} AUW {M+batt:.1f} CG {xcg} -> battery x {xb:.0f}')
