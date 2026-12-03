"""Rev D / D2: rod-root stiffness options, 2D plane-stress FE in the Y-Z section through a vein root
(solver adapted from improve/01_bosses/root_fe.py: Q4 pixel mesh 0.05 mm, spar rigid, TPU/epoxy nodes on the
bonded bore arc fixed, pure moment M at the rod end Y = 30). Out-of-plane thickness: boss length in the
boss/strip region, 2.1 mm in the vein, rod = equivalent EI of a 1.0 round rod, epoxy = 1.2 mm wide bridge.
Reported: Le = extra equivalent rod length RELATIVE TO Y0 = 3.5 (the strip model's vein root, wingspec
MEMBRANE_Y0), i.e. root spring k = EI_rod / Le in the twist model; and the G1 bench number:
deflection of a 10 g weight hung 100 mm aft of Y0 on the vein = P L^3 / 3EI + P L^2 / k.
Options:
  REC  rev C.4 saddle L3.5 + gusset 2 (01 merge), axis Z 4.4, doubler rod root Y +2.5 (aft of the bore)
  (b)  REC + longer aft gusset 4..10 mm (rod embedded in a full-height TPU block)
  (a)  spar axis raised to Z 5.6 (channel passes under the 6.25 bore) -- also evaluates the tube roots there
  (c)  Kevlar lash + epoxy bridge, rod root where it is (Y 2.5), channel unroofed 6 mm
  (W)  BOND WINDOW: channel unroofed over the whole boss (tube: from -R+0.6 under the bore; doubler: from Y 1.13),
       slot 1.2 wide up into the bore to R+g+0.1 (wick port aft); rod front end bears on the spar (doubler: contact, tube: 0.875 gap);
       thin epoxy wicked in fills the slot between rod and spar.  Doubler and tube.
"""
import sys, math, json
sys.path.insert(0, '/home/rscl/sopdu-wing'); sys.path.insert(0, '/home/rscl/sopdu-wing/parts')
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, shapely
from shapely.geometry import box, Polygon, Point
from shapely.ops import unary_union
import wingspec as W
import panel_lib as PL

H = 0.05
E_TPU, NU_TPU, E_CF, NU_CF, E_EP, NU_EP = 26.0, 0.45, 120e3, 0.3, 3000.0, 0.35
EI = E_CF * math.pi / 64
Y_END, Y0 = 30.0, W.MEMBRANE_Y0
W_YR_DBL = round(math.sqrt(3.0 ** 2 - (4.4 - 1.6) ** 2) + 0.05, 2)   # 1.13
T_ROD = EI * 12 / (E_CF * 1.2 ** 3)


def KE(nu):
    k = np.array([1/2-nu/6, 1/8+nu/8, -1/4-nu/12, -1/8+3*nu/8, -1/4+nu/12, -1/8-nu/8, nu/6, 1/8-3*nu/8])
    idx = [[0,1,2,3,4,5,6,7],[1,0,7,6,5,4,3,2],[2,7,0,5,6,3,4,1],[3,6,5,0,7,2,1,4],[4,5,6,7,0,1,2,3],[5,4,3,2,1,0,7,6],[6,3,4,1,2,7,0,5],[7,2,1,4,3,6,5,0]]
    return 1/(1-nu**2)*k[np.array(idx)]


def section(ZC, dbl, L, gus, c, mode):
    PL.ZC = ZC
    bore_r = (W.SPAR_DOUBLER_OD if dbl else W.SPAR_OD) / 2 + 0.125
    spar_r = bore_r - 0.125
    R = bore_r + 1.2; y_le = R - 0.8; vtop = 2.0
    under = mode in ('under', 'window') or (not dbl)
    if mode == 'window':          # doubler: rod front end where the 6/4 surface clears a 1.05 rod on fabric by 0.1
        yr = W_YR_DBL if dbl else -R + 0.6
    elif under:
        yr = -R + 0.6
    else:
        yr = 2.35
    front = None if (under or mode == 'window') else W.RIM_HEIGHT
    prof = PL.d_profile(R, foot_h=vtop, front_h=front).intersection(box(-20, -1, 20, ZC + c))
    if gus > 0:
        prof = prof.union(Polygon([(0, 0), (R + gus, 0), (R + gus, vtop), (R + gus - (ZC - vtop), ZC), (0, ZC)]))
    tpu = unary_union([prof, box(y_le, 0, y_le + 0.9, 0.8), box(max(y_le, -5), 0, Y_END, vtop)])
    bore = Point(0, ZC).buffer(bore_r, 256)
    spar = Point(0, ZC).buffer(spar_r, 256)
    tpu = tpu.difference(PL.bore_profile(bore_r))
    chan = box(yr, 0.4, Y_END, 1.6)
    rod = box(yr, 0.4, Y_END, 1.6)
    ep = Polygon()
    if mode == 'window':          # slot 1.2 wide (== channel width): no TPU from the rod top up to the spar, Y yr..R+0.5
        slot = box(yr if dbl else -R - 0.1, 1.4, R + gus + 0.1, ZC)          # rev D: slot to 0.1 beyond the gusset end; tube: out through the ring front
        tpu = tpu.difference(slot)
        ep = slot.difference(spar).intersection(box(yr, 1.4, R + 0.5, ZC - 0.3 * spar_r))   # wicked epoxy under the spar (port aft of it stays open)
    if mode == 'lash':            # (c) unroofed 6 mm at the rod root, epoxy from rod top to the doubler surface
        slot = box(yr, 1.4, yr + 6.0, ZC)
        tpu = tpu.difference(slot)
        ep = slot.difference(spar).intersection(box(yr, 1.4, yr + 3.0, ZC))
    tpu = tpu.difference(chan)
    return dict(tpu=tpu, rod=rod, ep=ep, bore_r=bore_r, spar_r=spar_r, R=R, L=L, ZC=ZC, yr=yr, c=c, mode=mode)


def solve(s, M=72.0):
    ZC = s['ZC']; y0g = -6.0
    ny, nz = int(round((Y_END - y0g) / H)), int(round((ZC + 5.0) / H))
    yc = y0g + (np.arange(ny) + 0.5) * H; zc = (np.arange(nz) + 0.5) * H
    YY, ZZ = np.meshgrid(yc, zc, indexing='ij'); P = (YY.ravel(), ZZ.ravel())
    inT = shapely.contains_xy(s['tpu'], *P).reshape(ny, nz)
    inR = shapely.contains_xy(s['rod'], *P).reshape(ny, nz)
    inE = shapely.contains_xy(s['ep'], *P).reshape(ny, nz) if not s['ep'].is_empty else np.zeros((ny, nz), bool)
    inBossReg = (YY < s['R'] + 2.5)          # boss region: thickness = boss length; vein aft of it: 2.1
    t = np.zeros((ny, nz)); E = np.zeros((ny, nz)); nu = np.full((ny, nz), NU_TPU)
    t[inT] = np.where(inBossReg[inT], s['L'], 2.1); E[inT] = E_TPU
    t[inE] = 1.2; E[inE] = E_EP; nu[inE] = NU_EP
    t[inR] = T_ROD; E[inR] = E_CF; nu[inR] = NU_CF
    solid = E > 0
    nid = lambda i, j: i * (nz + 1) + j
    I, J = np.nonzero(solid)
    n1 = nid(I, J); n2 = nid(I + 1, J); n3 = nid(I + 1, J + 1); n4 = nid(I, J + 1)
    edof = np.stack([2*n1, 2*n1+1, 2*n2, 2*n2+1, 2*n3, 2*n3+1, 2*n4, 2*n4+1], 1)
    ndof = 2 * (ny + 1) * (nz + 1)
    rows, cols, vals = [], [], []
    for nuv in np.unique(nu[I, J]):
        sel = nu[I, J] == nuv; ke = KE(nuv); sc = (E[I, J] * t[I, J])[sel]; ed = edof[sel]
        rows.append(np.repeat(ed, 8, 1).ravel()); cols.append(np.tile(ed, (1, 8)).ravel()); vals.append((sc[:, None, None] * ke[None]).ravel())
    K = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(ndof, ndof)).tocsr()
    NY, NZ = np.meshgrid(y0g + np.arange(ny + 1) * H, np.arange(nz + 1) * H, indexing='ij')
    rr = np.hypot(NY, NZ - ZC)
    used = np.zeros((ny + 1, nz + 1), bool)
    for di in (0, 1):
        for dj in (0, 1):
            used[I + di, J + dj] = True
    ztop = min(ZC + s['c'], ZC + s['bore_r'] / math.sqrt(2))
    # bonded contact: TPU on the bore arc (CA) and epoxy / rod on the spar surface
    fixn = used & (rr <= s['bore_r'] + 0.75 * H) & (NZ <= ztop + 1e-9)
    fixed = np.nonzero(fixn.ravel())[0]
    fdof = np.r_[2 * fixed, 2 * fixed + 1]
    inc = inR
    ie = np.max(I[inc[I, J]]) + 1
    jj = np.arange(int(round(0.4 / H)), int(round(1.6 / H)) + 1)
    z = jj * H - 1.0; wgt = np.full(len(jj), H); wgt[[0, -1]] = H / 2
    f = np.zeros(ndof); f[2 * nid(ie, jj)] += M * z * wgt / (wgt * z ** 2).sum()
    active = np.zeros(ndof, bool); active[edof.ravel()] = True
    free = np.setdiff1d(np.arange(ndof), fdof); free = free[active[free]]
    u = np.zeros(ndof); u[free] = sla.spsolve(K[free][:, free].tocsc(), f[free])
    theta = np.polyfit(z, u[2 * nid(ie, jj)], 1)[0]
    C_root = abs(theta) / M - (Y_END - Y0) / EI          # extra compliance relative to a clamp at Y0
    Le = C_root * EI
    k = EI / Le if Le > 0.05 else float('inf')
    P, Lg = 0.0981, 100.0
    g1 = P * Lg ** 3 / (3 * EI) + P * Lg ** 2 * C_root
    return dict(Le_mm=round(Le, 2), k_Nmm_rad=(round(k, 0) if k != float('inf') else 'rigid (>1e5)'), G1_defl_mm=round(g1, 2))


opts = []
for g in (2.0, 4.0, 6.0, 10.0):
    opts.append((f'REC/(b) axis 4.4, doubler, saddle L3.5, gusset {g:.0f}', 4.4, True, 3.5, g, 1.2, 'aft', 0.0))
opts += [('tube root, axis 4.4 (P3/P4 as rev C.4)', 4.4, False, 4.0, 1.0, 1.0, 'under', 0.0),
         ('(a) axis 5.6, doubler, channel under bore', 5.6, True, 3.5, 2.0, 1.2, 'under', 0.0),
         ('(a) axis 5.6, tube root (P3/P4 consequence)', 5.6, False, 4.0, 1.0, 1.0, 'under', 0.0),
         ('(c) axis 4.4, doubler, lash + epoxy bridge (rod root Y 2.35)', 4.4, True, 3.5, 2.0, 1.2, 'lash', 0.0),
         ('(W) BOND WINDOW, doubler (rod front end Y 1.13, epoxy wedge to 6/4)', 4.4, True, 3.5, 2.0, 1.2, 'window', 0.0),
         ('(W) BOND WINDOW, tube (0.875 epoxy gap)', 4.4, False, 4.0, 1.0, 1.0, 'window', 0.0)]
# TPU-only rod-root contribution if the epoxy is omitted (bond window left dry -> process failure case)
res = {}
for lab, ZC, dbl, L, g, c, mode, _ in opts:
    s = section(ZC, dbl, L, g, c, mode)
    r = solve(s)
    res[lab] = r
    print(f'{lab:62s} {r}')
s = section(4.4, True, 3.5, 2.0, 1.2, 'window'); s['ep'] = Polygon(); r = solve(s); res['(W) doubler, window left DRY (no epoxy) - failure case'] = r
print('(W) dry doubler', r)
s = section(4.4, False, 4.0, 1.0, 1.0, 'window'); s['ep'] = Polygon(); r = solve(s); res['(W) tube, window left DRY (no epoxy) - failure case'] = r
print('(W) dry tube', r)
json.dump(dict(note=__doc__, EI_rod_Nmm2=round(EI, 1), G1_pass_mm=7.0, results=res),
          open('/home/rscl/sopdu-wing/analysis/revD/d2_root_fe.json', 'w'), indent=1)
