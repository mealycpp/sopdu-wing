import numpy as np
from shapely.geometry import box
import fem, materials as MT
# Test A: rod cantilever in a 10 mm wide fabric strip, uniform pressure
L_, B_ = 180.0, 10.0
G = dict(name='T', outline=box(-B_/2, 2.0, B_/2, 2.0 + L_), y_le=2.0, R=3.0, bosses=[(-B_/2, B_/2)], pegs=[],
         lines=[(np.array([[0, 2.0], [0, 3.0], [0, 2.0 + L_]]), 'rod')])
M = fem.mesh_panel(G, h=2.0)
mat = dict(beams=MT.beams(), **MT.fabric(N0=0.001))
Md = fem.Model(G, M, mat); Md.clamp_bosses()
p = 100.0
f = Md.pressure_load(lambda x, y: np.full_like(x, p))
d = Md.solve_linear(f)
wt = Md.w_at(d, [[0, 2.0 + L_ - 0.01]])[0]
EI = mat['beams']['rod']['EI']; Lc = L_ - 1.0
print('A linear: FE tip', wt, ' beam qL^4/8EI', p * 1e-6 * B_ * Lc ** 4 / (8 * EI))
dn = Md.solve_nl(f, steps=4, verbose=True)
print('A nonlinear tip', Md.w_at(dn, [[0, 2.0 + L_ - 0.01]])[0], Md.hist[-1])
# Test B: membrane strip 40 wide between two clamped rods-as-supports (pin long edges), prestress N0
Wd = 40.0
G = dict(name='T', outline=box(0, 0, Wd, 120), y_le=-99, R=-99, bosses=[], pegs=[], lines=[])
M = fem.mesh_panel(G, h=2.0)
for N0 in (0.02, 0.1):
    mat = dict(beams=MT.beams(), **MT.fabric(N0=N0))
    Md = fem.Model(G, M, mat)
    X = M['X']; nodes = np.where((X[:, 0] < 1e-6) | (X[:, 0] > Wd - 1e-6) | (X[:, 1] < 1e-6) | (X[:, 1] > 120 - 1e-6))[0]
    for k in range(6): Md.fixed[6 * nodes + k] = True
    f = Md.pressure_load(lambda x, y: np.full_like(x, p))
    d = Md.solve_linear(f)
    print('B N0', N0, 'FE mid', Md.w_at(d, [[Wd / 2, 60]])[0], ' pb^2/8N0', p * 1e-6 * Wd ** 2 / (8 * N0))
    dn = Md.solve_nl(f, steps=6, verbose=True)
    wn = Md.w_at(dn, [[Wd / 2, 60]])[0]
    # cable with stretch: solve N = N0 + Et*(8/3)(w/b)^2, w = p b^2/(8N)
    from scipy.optimize import brentq
    Et = mat['Et1'] / (1 - 0.2 * 0.2) * 0 + mat['Et1']
    wc = brentq(lambda w: w - p * 1e-6 * Wd ** 2 / (8 * (N0 + Et / (1 - 0.04) * (8 / 3) * (w / Wd) ** 2)), 1e-6, 50)
    print('   NL FE mid', wn, ' cable estimate (plane strain)', wc)
