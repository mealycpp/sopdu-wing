"""Small beam + membrane FE (numpy/scipy) for one SOPDU feather panel.
Node DOFs: u, v (in-plane), w (out-of-plane), sx = dw/dx, sy = dw/dy (slopes = rotations).
Membrane: CST, orthotropic in-plane stiffness (N/mm), prestress N0, von Karman strains
(geometric stiffness + stretching), no bending. Beams: grillage (Hermite bending in w, torsion
about the beam axis via the normal slope) + bar with von Karman axial strain.
Units N, mm, MPa; mass in tonnes (t), so frequencies come out in Hz."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl
import triangle
from shapely.geometry import LineString, Point

ND = 6


# ------------------------------------------------------------------ meshing
def _resample(pts, h, keep=()):
    pts = np.asarray(pts, float)
    seg = np.r_[0, np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))]
    Ltot = seg[-1]
    n = max(1, int(np.ceil(Ltot / h)))
    s = list(np.linspace(0, Ltot, n + 1))
    # keep the original corner vertices (direction change > 15 deg) and requested points
    d = np.diff(pts, axis=0); d /= np.linalg.norm(d, axis=1)[:, None] + 1e-12
    ang = np.degrees(np.arccos(np.clip((d[:-1] * d[1:]).sum(1), -1, 1)))
    forced = [seg[k + 1] for k in np.where(ang > 15)[0]] + list(keep)
    s = sorted(set([round(x, 9) for x in s] + [round(x, 9) for x in forced]))
    out = [s[0]]
    for x in s[1:]:
        if x - out[-1] < 0.3 * h and x not in [round(f, 9) for f in forced] and x != round(Ltot, 9):
            continue
        if x - out[-1] < 1e-6:
            continue
        out.append(x)
    return np.c_[np.interp(out, seg, pts[:, 0]), np.interp(out, seg, pts[:, 1])]


def mesh_panel(G, h=2.5, amax=None):
    outline = G['outline']
    ring = np.asarray(outline.exterior.coords)
    bnd = LineString(ring)
    forced = []                                     # boundary points that must be vertices
    for pts, t in G['lines']:
        for p in (pts[0], pts[-1]):
            if bnd.distance(Point(p)) < 1e-6:
                forced.append(bnd.project(Point(p)))
    for a, b in G['bosses']:
        for x in (a, b):
            q = Point(x, G['y_le'])
            if bnd.distance(q) < 1e-3:
                forced.append(bnd.project(q))
    rs = _resample(ring, h, keep=forced)
    if np.linalg.norm(rs[0] - rs[-1]) < 1e-6:
        rs = rs[:-1]
    verts = []
    snap = 0.12 * h

    def vid(p):
        if verts:
            dd = np.hypot(VA[:len(verts), 0] - p[0], VA[:len(verts), 1] - p[1])
            j = int(np.argmin(dd))
            if dd[j] < snap:
                return j
        VA[len(verts)] = p; verts.append([p[0], p[1]])
        return len(verts) - 1
    VA = np.zeros((200000, 2))
    # snap forced boundary points exactly onto the line endpoints
    seg_list, mark = [], []
    bidx = [vid(p) for p in rs]
    bidx = [i for k, i in enumerate(bidx) if i != bidx[k - 1]]
    for i in range(len(bidx)):
        seg_list.append((bidx[i], bidx[(i + 1) % len(bidx)])); mark.append(1)
    line_types = []
    keep_pts = [np.asarray(p, float) for p in G.get('keep_pts', [])]
    for li, (pts, t) in enumerate(G['lines']):
        ls = LineString(pts); kp = [ls.project(Point(p)) for p in keep_pts if ls.distance(Point(p)) < 1e-6]
        rp = _resample(pts, h, keep=kp)
        for p in (rp[0], rp[-1]):                    # endpoints on the boundary: reuse the boundary vertex
            pass
        ids = [vid(p) for p in rp]
        ids = [i for k, i in enumerate(ids) if k == 0 or i != ids[k - 1]]
        for a, b in zip(ids[:-1], ids[1:]):
            if a != b:
                seg_list.append((a, b)); mark.append(10 + li)
        line_types.append(t)
    for (x, y) in G['pegs']:
        vid((x, y))
    sl = {}
    for (a, b), m in zip(seg_list, mark):
        if a != b:
            sl.setdefault((min(a, b), max(a, b)), m)
    A = dict(vertices=np.asarray(verts), segments=np.asarray(list(sl.keys())), segment_markers=np.asarray(list(sl.values())))
    amax = amax or 0.5 * h * h
    T = triangle.triangulate(A, f'pq28a{amax:.4f}')
    X = T['vertices']; tri = T['triangles']
    S = T['segments']; sm = T['segment_markers'].ravel()
    # drop triangles outside the outline (triangle may fill concavities only if no 'p'; check anyway)
    return dict(X=X, tri=tri, seg=S, segm=sm, line_types=line_types)


# ------------------------------------------------------------------ model
class Model:
    def __init__(self, G, M, mat, junction_note=''):
        self.G, self.M, self.mat = G, M, mat
        X, tri = M['X'], M['tri']
        self.n = len(X)
        # beams: boundary segments (marker 1) -> rim or LE strip; internal -> line type
        be, bt = [], []
        y_le = G['y_le']
        for (a, b), m in zip(M['seg'], M['segm']):
            if m == 1:
                if abs(X[a, 1] - y_le) < 1e-3 and abs(X[b, 1] - y_le) < 1e-3:
                    t = 'le_strip'
                else:
                    t = 'rim'
            elif m >= 10:
                t = M['line_types'][m - 10]
            else:
                continue
            be.append((a, b)); bt.append(t)
        self.be = np.asarray(be); self.bt = np.asarray(bt)
        props = mat['beams']
        self.EI = np.array([props[t]['EI'] for t in bt]); self.GJ = np.array([props[t]['GJ'] for t in bt])
        self.EA = np.array([props[t]['EA'] for t in bt]); self.ml = np.array([props[t]['m'] for t in bt])
        self.EIz = np.array([props[t].get('EIz', props[t]['EI']) for t in bt])
        self.wstate = None
        # CST geometry
        P = X[tri]
        x1, y1 = P[:, 0, 0], P[:, 0, 1]; x2, y2 = P[:, 1, 0], P[:, 1, 1]; x3, y3 = P[:, 2, 0], P[:, 2, 1]
        A2 = (x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1)
        self.A = 0.5 * np.abs(A2)
        sgn = np.sign(A2)
        self.b = np.c_[y2 - y3, y3 - y1, y1 - y2] / A2[:, None]
        self.c = np.c_[x3 - x2, x1 - x3, x2 - x1] / A2[:, None]
        self.cent = P.mean(1)
        Et1, Et2, nu, Gt = mat['Et1'], mat['Et2'], mat['nu'], mat['Gt']
        nu21 = nu * Et2 / Et1; den = 1 - nu * nu21
        self.D = np.array([[Et1 / den, nu21 * Et1 / den, 0], [nu * Et2 / den, Et2 / den, 0], [0, 0, Gt]])
        self.N0 = np.array([mat['N0'], mat['N0'], 0.0])
        # dofs
        self.ndof = ND * self.n
        beam_nodes = np.unique(self.be.ravel())
        free = np.ones(self.ndof, bool)
        noslope = np.setdiff1d(np.arange(self.n), beam_nodes)
        free[ND * noslope + 3] = False; free[ND * noslope + 4] = False; free[ND * noslope + 5] = False
        self.free0 = free
        self.fixed = np.zeros(self.ndof, bool)

    def set_prestress(self, Nperp, Npar, dirs):
        """anisotropic membrane prestress per element: Nperp across the local vein direction, Npar along it.
        dirs: (ne,2) unit vein directions at the element centroids."""
        dd = dirs / np.linalg.norm(dirs, axis=1)[:, None]
        p = np.c_[dd[:, 1], -dd[:, 0]]
        Nperp = np.broadcast_to(Nperp, (len(dd),)); Npar = np.broadcast_to(Npar, (len(dd),))
        self.Nel = np.c_[Nperp * p[:, 0] ** 2 + Npar * dd[:, 0] ** 2, Nperp * p[:, 1] ** 2 + Npar * dd[:, 1] ** 2,
                         Nperp * p[:, 0] * p[:, 1] + Npar * dd[:, 0] * dd[:, 1]]

    def factor(self):
        fr = self.fdofs()
        K, _ = self.assemble(np.zeros(self.ndof), nonlinear=False)
        if getattr(self, 'penalties', None):
            for a, kp in self.penalties:            # kp * (a . d)^2 constraints (dense vector a, sparse use)
                idx = np.nonzero(a)[0]
                K = K + sp.csr_matrix((kp * np.outer(a[idx], a[idx]).ravel(), (np.repeat(idx, len(idx)), np.tile(idx, len(idx)))), shape=K.shape)
        Kf = K[fr][:, fr].tocsc()
        s_ = 1.0 / np.sqrt(np.abs(Kf.diagonal()) + 1e-30)     # symmetric Jacobi scaling (slopes vs translations)
        Sd = sp.diags(s_)
        self._fr = fr; self._K = Kf; self._s = s_; self._lu = spl.splu((Sd @ Kf @ Sd).tocsc(), diag_pivot_thresh=1.0)

    def solve_fact(self, fext, refine=6):
        b = fext[self._fr]; sv = self._s
        sol = lambda r: sv * self._lu.solve(sv * r)
        x = sol(b)
        for _ in range(refine):                       # iterative refinement (near-mechanisms on P4)
            r = b - self._K @ x
            if np.linalg.norm(r) < 1e-10 * np.linalg.norm(b):
                break
            x = x + sol(r)
        self.rel_res = float(np.linalg.norm(b - self._K @ x) / np.linalg.norm(b))
        d = np.zeros(self.ndof); d[self._fr] = x; return d

    # --- boundary conditions
    def clamp_bosses(self, tol=1e-3):
        X, G = self.M['X'], self.G
        nodes = []
        for a, b in G['bosses']:
            m = (X[:, 0] >= a - tol) & (X[:, 0] <= b + tol) & (X[:, 1] <= G['R'] + tol)
            nodes += list(np.where(m)[0])
        nodes = np.unique(nodes)
        for k in range(ND):
            self.fixed[ND * nodes + k] = True
        self.clamped = nodes
        return nodes

    def pin_pegs(self):
        X = self.M['X']; nodes = []
        for (x, y) in self.G['pegs']:
            j = int(np.argmin(np.hypot(X[:, 0] - x, X[:, 1] - y)))
            nodes.append(j)
            for k in range(3):
                self.fixed[ND * j + k] = True
        self.pegs = nodes
        return nodes

    def pin_le(self, tol=1e-3):
        X = self.M['X']
        nodes = np.where(np.abs(X[:, 1] - self.G['y_le']) < tol)[0]
        for k in range(3):
            self.fixed[ND * nodes + k] = True
        self.le_nodes = nodes
        return nodes

    def add_springs(self, nodes, kw):
        self.springs = (np.asarray(nodes), kw)

    # --- loads
    def pressure_load(self, pfun):
        """pfun(x, y) -> Pa (+ = pushes the membrane up). consistent CST lumping (A/3)."""
        p = pfun(self.cent[:, 0], self.cent[:, 1]) * 1e-6
        f = np.zeros(self.ndof)
        for k in range(3):
            np.add.at(f, ND * self.M['tri'][:, k] + 2, p * self.A / 3)
        return f

    # --- assembly
    def assemble(self, d, nonlinear=True):
        tri = self.M['tri']; X = self.M['X']
        ne = len(tri)
        u = d[0::ND]; v = d[1::ND]; w = d[2::ND]
        b, c, A = self.b, self.c, self.A
        we = w[tri]; ue = u[tri]; ve = v[tri]
        wx = (b * we).sum(1); wy = (c * we).sum(1)
        if not nonlinear:
            wx = wx * 0; wy = wy * 0
        # B_L (ne,3,6) on (u1,v1,u2,v2,u3,v3)
        BL = np.zeros((ne, 3, 6))
        BL[:, 0, 0::2] = b; BL[:, 1, 1::2] = c; BL[:, 2, 0::2] = c; BL[:, 2, 1::2] = b
        BN = np.zeros((ne, 3, 3))
        BN[:, 0, :] = wx[:, None] * b; BN[:, 1, :] = wy[:, None] * c
        BN[:, 2, :] = wy[:, None] * b + wx[:, None] * c
        eps = np.einsum('eij,ej->ei', BL, np.stack([ue, ve], 2).reshape(ne, 6)) + \
            np.c_[0.5 * wx ** 2, 0.5 * wy ** 2, wx * wy]
        N = self.N0[None, :] + eps @ self.D.T
        if not nonlinear:
            N = self.Nel if getattr(self, 'Nel', None) is not None else np.repeat(self.N0[None, :], ne, 0)
        Dt = np.repeat(self.D[None], ne, 0)
        if nonlinear and self.mat.get('wrinkle', True) and self.wstate is not None:
            # tension-field membrane, wrinkle state frozen for this Newton loop (classified outside):
            # 0 taut (full law), 1 wrinkled -> uniaxial along the fixed direction t1, 2 slack -> no stress
            st, t1 = self.wstate
            tv = np.c_[t1[:, 0] ** 2, t1[:, 1] ** 2, t1[:, 0] * t1[:, 1]]          # t1 t1 in Voigt (stress)
            te = np.c_[t1[:, 0] ** 2, t1[:, 1] ** 2, t1[:, 0] * t1[:, 1]]          # strain along t1 = te . (ex, ey, gxy)
            one = st == 1; none = st == 2
            Eu = self.D[0, 0]
            e1 = (eps[one] * te[one]).sum(1) + self.N0[0] / Eu
            N[one] = (Eu * e1)[:, None] * np.c_[tv[one, 0], tv[one, 1], tv[one, 2]]
            Dt[one] = Eu * np.einsum('ei,ej->eij', tv[one], te[one])
            N[none] = 0.0; Dt[none] = 0.0
            Dt = Dt + self.mat.get('Dreg', 1e-4) * self.D[None]
        self.Nlast = N
        # element dofs: (u,v) pairs and w
        duv = np.zeros((ne, 6), int); duv[:, 0::2] = ND * tri; duv[:, 1::2] = ND * tri + 1
        dw = ND * tri + 2
        D = Dt
        Kuu = np.einsum('e,eki,ekl,elj->eij', A, BL, D, BL)
        Kuw = np.einsum('e,eki,ekl,elj->eij', A, BL, D, BN)
        Gm = np.stack([b, c], 1)                     # (ne,2,3)
        Nm = np.zeros((ne, 2, 2)); Nm[:, 0, 0] = N[:, 0]; Nm[:, 1, 1] = N[:, 1]; Nm[:, 0, 1] = Nm[:, 1, 0] = N[:, 2]
        if nonlinear:
            Nm = Nm + self.mat.get('Nreg', 1e-4) * np.eye(2)[None]     # tangent-only regularisation (slack fabric)
        Kww = np.einsum('e,eki,ekl,elj->eij', A, BN, D, BN) + np.einsum('e,eki,ekl,elj->eij', A, Gm, Nm, Gm)
        fuv = np.einsum('e,eki,ek->ei', A, BL, N - (0 if nonlinear else 0))
        fw = np.einsum('e,eki,ek->ei', A, BN, N)
        if not nonlinear:                            # linear: internal force from the stiffness (prestress only acts on w)
            fuv = np.einsum('eij,ej->ei', Kuu, np.stack([ue, ve], 2).reshape(ne, 6))
            fw = np.einsum('eij,ej->ei', Kww, we)
        rows, cols, vals = [], [], []

        def put(r, c_, k):
            rows.append(np.repeat(r, c_.shape[1], 1).ravel()); cols.append(np.tile(c_, (1, r.shape[1])).ravel()); vals.append(k.reshape(len(k), -1).ravel())
        put(duv, duv, Kuu); put(duv, dw, Kuw); put(dw, duv, np.transpose(Kuw, (0, 2, 1))); put(dw, dw, Kww)
        f = np.zeros(self.ndof)
        np.add.at(f, duv, fuv); np.add.at(f, dw, fw)
        # ---- beams
        a_, b_ = self.be[:, 0], self.be[:, 1]
        dxy = X[b_] - X[a_]; Lb = np.linalg.norm(dxy, axis=1); e = dxy / Lb[:, None]; nvec = np.c_[-e[:, 1], e[:, 0]]
        nb = len(Lb)
        # bending/torsion in (w1, sx1, sy1, w2, sx2, sy2)
        T = np.zeros((nb, 4, 6)); T[:, 0, 0] = 1; T[:, 1, 1:3] = e; T[:, 2, 3] = 1; T[:, 3, 4:6] = e
        L1 = Lb
        kb = np.zeros((nb, 4, 4))
        kb[:, 0] = np.c_[12 + 0 * L1, 6 * L1, -12 + 0 * L1, 6 * L1]
        kb[:, 1] = np.c_[6 * L1, 4 * L1 ** 2, -6 * L1, 2 * L1 ** 2]
        kb[:, 2] = np.c_[-12 + 0 * L1, -6 * L1, 12 + 0 * L1, -6 * L1]
        kb[:, 3] = np.c_[6 * L1, 2 * L1 ** 2, -6 * L1, 4 * L1 ** 2]
        kb *= (self.EI / L1 ** 3)[:, None, None]
        Kb = np.einsum('eki,ekl,elj->eij', T, kb, T)
        Tt = np.zeros((nb, 2, 6)); Tt[:, 0, 1:3] = nvec; Tt[:, 1, 4:6] = nvec
        kt = (self.GJ / L1)[:, None, None] * np.array([[1, -1], [-1, 1]])[None]
        Kb += np.einsum('eki,ekl,elj->eij', Tt, kt, Tt)
        dof6 = np.c_[ND * a_ + 2, ND * a_ + 3, ND * a_ + 4, ND * b_ + 2, ND * b_ + 3, ND * b_ + 4]
        put(dof6, dof6, Kb)
        np.add.at(f, dof6, np.einsum('eij,ej->ei', Kb, d[dof6]))
        # in-plane bending (linear) on (u1, v1, rz1, u2, v2, rz2): lateral displacement along nvec
        Ti = np.zeros((nb, 4, 6)); Ti[:, 0, 0:2] = nvec; Ti[:, 1, 2] = 1; Ti[:, 2, 3:5] = nvec; Ti[:, 3, 5] = 1
        ki = kb / self.EI[:, None, None] * self.EIz[:, None, None]
        Ki = np.einsum('eki,ekl,elj->eij', Ti, ki, Ti)
        dofi = np.c_[ND * a_, ND * a_ + 1, ND * a_ + 5, ND * b_, ND * b_ + 1, ND * b_ + 5]
        put(dofi, dofi, Ki)
        np.add.at(f, dofi, np.einsum('eij,ej->ei', Ki, d[dofi]))
        # bar with von Karman axial strain on (u1,v1,u2,v2,w1,w2)
        du = np.c_[d[ND * b_] - d[ND * a_], d[ND * b_ + 1] - d[ND * a_ + 1]]
        beta = (d[ND * b_ + 2] - d[ND * a_ + 2]) / L1
        if not nonlinear:
            beta = beta * 0
        epsb = (du * e).sum(1) / L1 + 0.5 * beta ** 2
        Nb = self.EA * epsb
        Bu = np.c_[-e, e] / L1[:, None]                       # (nb,4)
        Bw = beta[:, None] * np.c_[-np.ones(nb), np.ones(nb)] / L1[:, None]
        Bfull = np.c_[Bu, Bw]                                   # (nb,6)
        Kbar = (self.EA * L1)[:, None, None] * np.einsum('ei,ej->eij', Bfull, Bfull)
        Kbar[:, 4:, 4:] += (Nb / L1)[:, None, None] * np.array([[1, -1], [-1, 1]])[None] if nonlinear else 0
        dofb = np.c_[ND * a_, ND * a_ + 1, ND * b_, ND * b_ + 1, ND * a_ + 2, ND * b_ + 2]
        put(dofb, dofb, Kbar)
        if nonlinear:
            np.add.at(f, dofb, (Nb * L1)[:, None] * Bfull)
        else:
            np.add.at(f, dofb, np.einsum('eij,ej->ei', Kbar, d[dofb]))
        K = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(self.ndof, self.ndof))
        if hasattr(self, 'springs'):
            nodes, kw = self.springs
            Ks = sp.csr_matrix((np.full(len(nodes), kw), (ND * nodes + 2, ND * nodes + 2)), shape=K.shape)
            K = K + Ks; f[ND * nodes + 2] += kw * d[ND * nodes + 2]
        return K, f

    def fdofs(self):
        return np.where(self.free0 & ~self.fixed)[0]

    def solve_linear(self, fext):
        d = np.zeros(self.ndof); fr = self.fdofs()
        K, _ = self.assemble(d, nonlinear=False)
        d[fr] = spl.spsolve(K[fr][:, fr].tocsc(), fext[fr])
        return d

    def classify(self, d):
        """wrinkle state from the current strains (full law, no clip)."""
        tri = self.M['tri']; u = d[0::ND]; v = d[1::ND]; w = d[2::ND]
        b, c = self.b, self.c
        we, ue, ve = w[tri], u[tri], v[tri]
        wx = (b * we).sum(1); wy = (c * we).sum(1)
        ex = (b * ue).sum(1) + 0.5 * wx ** 2; ey = (c * ve).sum(1) + 0.5 * wy ** 2
        gxy = (c * ue).sum(1) + (b * ve).sum(1) + wx * wy
        N = self.N0[None, :] + np.c_[ex, ey, gxy] @ self.D.T
        Nt = np.zeros((len(tri), 2, 2)); Nt[:, 0, 0] = N[:, 0]; Nt[:, 1, 1] = N[:, 1]; Nt[:, 0, 1] = Nt[:, 1, 0] = N[:, 2]
        lam, vec = np.linalg.eigh(Nt)
        # principal strains decide slack vs wrinkled (Roddeman): use the stress test with a small threshold
        st = np.zeros(len(tri), int)
        st[(lam[:, 0] < 0) & (lam[:, 1] > 0)] = 1
        st[lam[:, 1] <= 0] = 2
        return st, vec[:, :, 1]

    def _newton(self, fext, d, fr, tol, maxit):
        for it in range(maxit):
            K, fi = self.assemble(d)
            r = (fi - fext)[fr]
            nr = np.linalg.norm(r) / max(1e-12, np.linalg.norm(fext[fr]))
            if nr < tol:
                return d, it, nr
            dd = spl.spsolve(K[fr][:, fr].tocsc(), -r)
            a = 1.0; n0 = np.linalg.norm(r)
            for _ in range(10):
                dt = d.copy(); dt[fr] += a * dd
                _, f2 = self.assemble(dt)
                if np.linalg.norm((f2 - fext)[fr]) < n0 or a < 1e-3:
                    break
                a *= 0.5
            d = dt
        return d, maxit, nr

    def solve_nl(self, fext, steps=8, tol=1e-6, maxit=30, outer=12, d0=None, verbose=False):
        d = np.zeros(self.ndof) if d0 is None else d0.copy(); fr = self.fdofs()
        hist = []
        self.wstate = (np.zeros(len(self.M['tri']), int), np.tile([1.0, 0.0], (len(self.M['tri']), 1)))
        for s_ in range(1, steps + 1):
            lam = s_ / steps
            for o in range(outer):
                d, it, nr = self._newton(lam * fext, d, fr, tol, maxit)
                st, t1 = self.classify(d)
                ch = int(np.sum(st != self.wstate[0]))
                # keep the wrinkle direction of elements whose state did not change only if it barely moved
                self.wstate = (st, t1)
                if verbose:
                    print(f'  step {s_}/{steps} outer {o} it {it} res {nr:.1e} state changes {ch} (wrinkled {np.sum(st==1)}, slack {np.sum(st==2)})')
                if ch <= max(2, int(2e-3 * len(st))) and nr < 10 * tol:
                    break
            hist.append((lam, o, it, nr, ch))
        d, it, nr = self._newton(fext, d, fr, tol, maxit)
        hist.append((1.0, 'final', it, nr, 0))
        self.hist = hist
        return d

    # --- mass and modes (linearised about the prestress)
    def mass(self, areal_t_mm2, extra_areal=0.0):
        M = np.zeros(self.ndof); tri = self.M['tri']
        for k in range(3):
            np.add.at(M, ND * tri[:, k] + 2, (areal_t_mm2 + extra_areal) * self.A / 3)
        Lb = np.linalg.norm(self.M['X'][self.be[:, 1]] - self.M['X'][self.be[:, 0]], axis=1)
        for k in range(2):
            np.add.at(M, ND * self.be[:, k] + 2, self.ml * Lb / 2)
        M[0::ND] = M[2::ND]; M[1::ND] = M[2::ND]
        M[3::ND] = M[2::ND] * 1e-2; M[4::ND] = M[2::ND] * 1e-2; M[5::ND] = M[2::ND] * 1e-2     # small rotary inertia (keeps M definite)
        return M

    def modes(self, Mdiag, k=6):
        fr = self.fdofs()
        K, _ = self.assemble(np.zeros(self.ndof), nonlinear=False)
        Kf = K[fr][:, fr].tocsc(); Mf = sp.diags(Mdiag[fr] + 1e-30)
        vals, vecs = spl.eigsh(Kf, k=k, M=Mf, sigma=0, which='LM')
        f = np.sqrt(np.abs(vals)) / (2 * np.pi)
        o = np.argsort(f)
        full = np.zeros((self.ndof, k)); full[fr] = vecs[:, o]
        return f[o], full

    # --- interpolation of w at points
    def w_at(self, d, pts):
        X = self.M['X']; tri = self.M['tri']; w = d[2::ND]
        out = []
        for p in np.atleast_2d(pts):
            P = X[tri]
            v0 = P[:, 1] - P[:, 0]; v1 = P[:, 2] - P[:, 0]; v2 = p - P[:, 0]
            den = v0[:, 0] * v1[:, 1] - v1[:, 0] * v0[:, 1]
            l1 = (v2[:, 0] * v1[:, 1] - v1[:, 0] * v2[:, 1]) / den
            l2 = (v0[:, 0] * v2[:, 1] - v2[:, 0] * v0[:, 1]) / den
            l0 = 1 - l1 - l2
            m = np.minimum(np.minimum(l0, l1), l2)
            j = int(np.argmax(m))
            out.append(l0[j] * w[tri[j, 0]] + l1[j] * w[tri[j, 1]] + l2[j] * w[tri[j, 2]])
        return np.array(out)
