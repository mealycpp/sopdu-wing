"""2D plane-stress FE (Y-Z section through a vein root) of the rod-root / boss / spar load path.
Pixel Q4 mesh (0.05 mm). Out-of-plane thickness: boss length in the boss region (ring, V, foot,
LE strip; upper bound - assumes the load spreads over the whole boss length), 2.1 mm in the vein
(Y > R). The rod (1.0, E 120 GPa) fills the 1.2 x 1.2 channel with a thickness that gives the true
EI of a 1.0 round rod (bonded to the TPU: optimistic vs the real 0.1 clearance, same for all
candidates). Spar = rigid; TPU nodes on the bonded part of the bore (circular arc: teardrop roof
excluded / saddle cut) are fixed (CA bond). A pure moment M is applied at the rod end (Y = 30).
Outputs: root rotational compliance (beyond the rod's own bending), as extra equivalent rod length,
peak TPU von Mises, peak bore-bond traction."""
import sys, math, json
sys.path.insert(0, '/home/rscl/sopdu-wing'); sys.path.insert(0, '/home/rscl/sopdu-wing/parts')
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
from shapely.geometry import Polygon, box, Point
from shapely.ops import unary_union
import shapely
import wingspec as W
import panel_lib as PL

ZC = W.SPAR_Z
H = 0.05
E_TPU, NU_TPU = 26.0, 0.45
E_CF, NU_CF = 120e3, 0.3
EI = E_CF * math.pi / 64          # 1.0 rod
Y_END = 30.0


def KE(nu):
    k = np.array([1/2-nu/6, 1/8+nu/8, -1/4-nu/12, -1/8+3*nu/8, -1/4+nu/12, -1/8-nu/8, nu/6, 1/8-3*nu/8])
    return 1/(1-nu**2)*np.array([[k[0],k[1],k[2],k[3],k[4],k[5],k[6],k[7]],[k[1],k[0],k[7],k[6],k[5],k[4],k[3],k[2]],
        [k[2],k[7],k[0],k[5],k[6],k[3],k[4],k[1]],[k[3],k[6],k[5],k[0],k[7],k[2],k[1],k[4]],
        [k[4],k[5],k[6],k[7],k[0],k[1],k[2],k[3]],[k[5],k[4],k[3],k[2],k[1],k[0],k[7],k[6]],
        [k[6],k[3],k[4],k[1],k[2],k[7],k[0],k[5]],[k[7],k[2],k[1],k[4],k[3],k[6],k[5],k[0]]])


def section(dbl, L, wall, mode, c=None, gus=0.0):
    bore_r = (W.SPAR_DOUBLER_OD if dbl else W.SPAR_OD) / 2 + 0.125
    R = bore_r + wall
    R0 = bore_r + 1.2
    y_le = R0 - 0.8
    p2, vtop = 1.6, 2.0
    if dbl:
        yr = 2.35 + 0.15        # channel start (y_channel_start) -> rod root (json path[0] y = 2.5)
        front = W.RIM_HEIGHT
    else:
        yr = -R + 0.6 + 0.15
        front = None
    W_saved = W.boss_r
    prof = PL.d_profile(R, foot_h=vtop, front_h=front)
    if mode == 'saddle':
        prof = prof.intersection(box(-20, -1, 20, ZC + c))
    if gus > 0:     # aft gusset: foot to R+gus full height + 45-deg ramp to the spar axis (as bosslib)
        prof = prof.union(Polygon([(0, 0), (R + gus, 0), (R + gus, vtop), (R + gus - (ZC - vtop), ZC), (0, ZC)]))
    bore = PL.bore_profile(bore_r)
    boss = prof.difference(bore)
    strip = box(y_le, 0, y_le + 2.0, 0.8)
    vein = box(max(y_le, -5), 0, Y_END, vtop)
    chan = box(yr - 0.15, 0.4, Y_END, 1.6)
    # contact arc: circular part of the bore (teardrop: below ZC + r/sqrt2; saddle: below the cut)
    ztop = ZC + bore_r / math.sqrt(2) if mode != 'saddle' else min(ZC + c, ZC + bore_r / math.sqrt(2))
    return dict(boss=boss, strip=strip, vein=vein, chan=chan, bore_r=bore_r, R=R, L=L, ztop=ztop, yr=yr - 0.15)


def solve(sec, M=72.0):
    ny, nz = int(round(35 / H)), int(round(9.2 / H))
    y0 = -5.0
    yc = y0 + (np.arange(ny) + 0.5) * H
    zc = (np.arange(nz) + 0.5) * H
    YY, ZZ = np.meshgrid(yc, zc, indexing='ij')
    pts = shapely.points(YY.ravel(), ZZ.ravel())
    inb = shapely.contains_xy(sec['boss'].union(sec['strip']), YY.ravel(), ZZ.ravel()).reshape(ny, nz)
    inv = shapely.contains_xy(sec['vein'], YY.ravel(), ZZ.ravel()).reshape(ny, nz)
    inc = shapely.contains_xy(sec['chan'], YY.ravel(), ZZ.ravel()).reshape(ny, nz)
    t = np.zeros((ny, nz)); E = np.zeros((ny, nz)); nu = np.zeros((ny, nz))
    t[inv] = 2.1; E[inv] = E_TPU
    t[inb] = sec['L']; E[inb] = E_TPU          # boss / strip region: full boss length
    t_rod = EI * 12 / (E_CF * 1.2 ** 3)
    t[inc] = t_rod; E[inc] = E_CF
    nu[:] = NU_TPU; nu[inc] = NU_CF
    solid = E > 0
    # nodes (ny+1) x (nz+1); element e=(i,j) nodes: (i,j),(i+1,j),(i+1,j+1),(i,j+1) ccw
    nid = lambda i, j: i * (nz + 1) + j
    I, J = np.nonzero(solid)
    n1 = nid(I, J); n2 = nid(I + 1, J); n3 = nid(I + 1, J + 1); n4 = nid(I, J + 1)
    edof = np.stack([2*n1, 2*n1+1, 2*n2, 2*n2+1, 2*n3, 2*n3+1, 2*n4, 2*n4+1], 1)
    ndof = 2 * (ny + 1) * (nz + 1)
    rows, cols, vals = [], [], []
    for nuv in (NU_TPU, NU_CF):
        sel = nu[I, J] == nuv
        ke = KE(nuv)
        sc = (E[I, J] * t[I, J])[sel]
        ed = edof[sel]
        rows.append(np.repeat(ed, 8, 1).ravel()); cols.append(np.tile(ed, (1, 8)).ravel())
        vals.append((sc[:, None, None] * ke[None]).ravel())
    K = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(ndof, ndof)).tocsr()
    # fixed: nodes on the bonded bore arc (within half a pixel outside the bore circle, below ztop) that touch TPU
    ny1, nz1 = ny + 1, nz + 1
    NY, NZ = np.meshgrid(y0 + np.arange(ny1) * H, np.arange(nz1) * H, indexing='ij')
    rr = np.hypot(NY, NZ - ZC)
    used = np.zeros((ny1, nz1), bool)
    for di in (0, 1):
        for dj in (0, 1):
            used[I + di, J + dj] = True
    fixn = used & (rr <= sec['bore_r'] + 0.75 * H) & (NZ <= sec['ztop'] + 1e-9)
    fixed = np.nonzero(fixn.ravel())[0]
    fdof = np.r_[2 * fixed, 2 * fixed + 1]
    # load: pure moment at the rod end face (last rod column): linear axial (Y) traction over the rod height
    ie = np.max(I[inc[I, J]]) + 1                       # node column at the rod end
    jj = np.arange(int(round(0.4 / H)), int(round(1.6 / H)) + 1)
    z = jj * H - 1.0
    wgt = np.full(len(jj), H); wgt[[0, -1]] = H / 2
    f = np.zeros(ndof)
    Ii = (wgt * z ** 2).sum()
    Fy = M * z * wgt / Ii                               # sum Fy*z = M, sum Fy = 0
    f[2 * nid(ie, jj)] += Fy
    free = np.setdiff1d(np.arange(ndof), fdof)
    active = np.zeros(ndof, bool); active[edof.ravel()] = True
    free = free[active[free]]
    u = np.zeros(ndof)
    u[free] = sla.spsolve(K[free][:, free].tocsc(), f[free])
    uy = u[2 * nid(ie, jj)]
    theta = np.polyfit(z, uy, 1)[0]                     # end-section rotation (rad)
    L_rod = Y_END - sec['yr']
    C_tot = abs(theta) / M
    C_root = C_tot - L_rod / EI
    # TPU von Mises (element centre strains)
    B = 0.5 / H * np.array([[-1, 0, 1, 0, 1, 0, -1, 0], [0, -1, 0, -1, 0, 1, 0, 1], [-1, -1, -1, 1, 1, 1, 1, -1]])
    ue = u[edof]
    eps = ue @ B.T
    tp = nu[I, J] == NU_TPU
    Dm = E_TPU / (1 - NU_TPU ** 2) * np.array([[1, NU_TPU, 0], [NU_TPU, 1, 0], [0, 0, (1 - NU_TPU) / 2]])
    s = eps[tp] @ Dm.T
    vm = np.sqrt(s[:, 0] ** 2 - s[:, 0] * s[:, 1] + s[:, 1] ** 2 + 3 * s[:, 2] ** 2)
    yz = np.c_[yc[I[tp]], zc[J[tp]]]
    # bore bond traction: reaction at the fixed nodes / (arc area)
    rf = (K @ u - f)
    Rn = np.hypot(rf[2 * fixed], rf[2 * fixed + 1])
    arc_len = H * len(fixed) * 0.75                     # rough; use reaction sum / arc area instead
    # 99th percentile (excludes single re-entrant-corner pixels)
    return dict(theta=theta, C_root=C_root, extra_len_mm=C_root * EI, vm_p99=float(np.percentile(vm, 99.5)),
                vm_max=float(vm.max()), vm_max_at=yz[np.argmax(vm)].round(2).tolist(),
                bond_force_sum=float(Rn.sum()), n_fixed=int(len(fixed)), L=sec['L'])


if __name__ == '__main__':
    cases = {
        'C0 keyhole L6 w1.2 (rev C.3)': dict(L=(6.0, 6.0), wall=1.2, mode='keyhole'),
        'C1 keyhole L3.5/4': dict(L=(3.5, 4.0), wall=1.2, mode='keyhole'),
        'C5 saddle L6': dict(L=(6.0, 6.0), wall=1.2, mode='saddle', c=(1.2, 0.9)),
        'C3 saddle L3.5/4': dict(L=(3.5, 4.0), wall=1.2, mode='saddle', c=(1.2, 0.9)),
        'C4 saddle L3.5/4 w0.9': dict(L=(3.5, 4.0), wall=0.9, mode='saddle', c=(1.2, 0.9)),
        'G1 saddle L3.5/4 gus1/1': dict(L=(3.5, 4.0), wall=1.2, mode='saddle', c=(1.2, 0.9), gus=(1.0, 1.0)),
        'G2 saddle L3.5/4 gus2/1': dict(L=(3.5, 4.0), wall=1.2, mode='saddle', c=(1.2, 0.9), gus=(2.0, 1.0)),
        'G3 saddle L3.5/4 gus3/1': dict(L=(3.5, 4.0), wall=1.2, mode='saddle', c=(1.2, 0.9), gus=(3.0, 1.0)),
        'G4 saddle L3/3.5 gus2/1': dict(L=(3.0, 3.5), wall=1.2, mode='saddle', c=(1.2, 0.9), gus=(2.0, 1.0)),
        'G5 saddle L3.5/4 w0.9 gus2/1': dict(L=(3.5, 4.0), wall=0.9, mode='saddle', c=(1.2, 0.9), gus=(2.0, 1.0)),
    }
    out = {}
    for k, cfg in cases.items():
        for dbl in (True, False):
            sec = section(dbl, cfg['L'][0 if dbl else 1], cfg['wall'], cfg['mode'], (cfg.get('c') or (0, 0))[0 if dbl else 1], cfg.get('gus', (0, 0))[0 if dbl else 1])
            r = solve(sec)
            key = f"{k} | {'doubler 6/4' if dbl else 'tube 4/2.5'}"
            out[key] = {a: (round(b, 4) if isinstance(b, float) else b) for a, b in r.items()}
            print(key, out[key])
    json.dump(out, open('/home/rscl/sopdu-wing/improve/01_bosses/root_fe.json', 'w'), indent=1)
