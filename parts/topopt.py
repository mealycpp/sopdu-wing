"""
topopt.py -- reusable 2D / 2.5D SIMP topology optimisation (SOPDU rev C rigid parts).

Density method (SIMP, modified: E(x) = Emin + x^p (E0 - Emin)), p = 3, linear density
filter (radius rmin, mm), Optimality-Criteria update with move limit, multi-load
(sum of compliances), passive solid / void elements, design-dependent body forces
(inertia), per-element out-of-plane thickness (the 2.5D part), Q4 bilinear plane-stress
elements on a regular grid of square elements (side h, mm).

Units: mm, N, MPa (N/mm^2).  Body force in N/mm^3.

Grid / numbering
  element (i, j): i = 0..nx-1 along the 1st profile axis ("u"), j = 0..ny-1 along the 2nd ("v")
  e = j*nx + i ;  node (i, j): n = j*(nx+1) + i ; dofs 2n (u), 2n+1 (v)
  element nodes CCW: (i,j), (i+1,j), (i+1,j+1), (i,j+1)

Also provides: centroid von Mises stress, rasterisation of shapely geometry onto the
grid, marching-squares contour extraction + Chaikin smoothing -> shapely polygons.
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

# ------------------------------------------------------------------ element
GP = np.array([-1.0, 1.0]) / np.sqrt(3.0)


def D_matrix(E, nu):
    return E / (1 - nu ** 2) * np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]])


def B_matrix(xi, eta, h):
    dN_dxi = np.array([-(1 - eta), (1 - eta), (1 + eta), -(1 + eta)]) / 4.0
    dN_deta = np.array([-(1 - xi), -(1 + xi), (1 + xi), (1 - xi)]) / 4.0
    dNx, dNy = dN_dxi * 2.0 / h, dN_deta * 2.0 / h
    B = np.zeros((3, 8))
    B[0, 0::2] = dNx
    B[1, 1::2] = dNy
    B[2, 0::2] = dNy
    B[2, 1::2] = dNx
    return B


def KE_unit(nu):
    """Q4 stiffness for E=1, t=1 (independent of h for a square element)."""
    D = D_matrix(1.0, nu)
    K = np.zeros((8, 8))
    for xi in GP:
        for eta in GP:
            B = B_matrix(xi, eta, 1.0)
            K += B.T @ D @ B * 0.25          # detJ = (h/2)^2 = 0.25 for h=1, weights 1
    return K


# ------------------------------------------------------------------ mesh
class Grid:
    def __init__(self, u0, v0, h, nx, ny, E=3500.0, nu=0.35):
        self.u0, self.v0, self.h, self.nx, self.ny = u0, v0, h, nx, ny
        self.E, self.nu = E, nu
        self.ne = nx * ny
        self.nn = (nx + 1) * (ny + 1)
        self.ndof = 2 * self.nn
        i, j = np.meshgrid(np.arange(nx), np.arange(ny))
        i, j = i.ravel(), j.ravel()
        n1 = j * (nx + 1) + i
        nodes = np.stack([n1, n1 + 1, n1 + nx + 2, n1 + nx + 1], 1)
        self.edof = np.repeat(nodes, 2, axis=1) * 2 + np.tile([0, 1], 4)[None, :]
        self.iK = np.kron(self.edof, np.ones((8, 1), int)).ravel()
        self.jK = np.kron(self.edof, np.ones((1, 8), int)).ravel()
        self.KE = KE_unit(nu)
        self.ec = np.stack([u0 + (i + 0.5) * h, v0 + (j + 0.5) * h], 1)     # element centres
        ii, jj = np.meshgrid(np.arange(nx + 1), np.arange(ny + 1))
        self.nc = np.stack([u0 + ii.ravel() * h, v0 + jj.ravel() * h], 1)  # node coords
        self.t = np.ones(self.ne)

    def grid(self, a):
        return np.asarray(a).reshape(self.ny, self.nx)

    def nodes_where(self, mask_fn):
        return np.nonzero(mask_fn(self.nc[:, 0], self.nc[:, 1]))[0]

    def assemble(self, Ee):
        sK = (self.KE.ravel()[None, :] * (Ee * self.t)[:, None]).ravel()
        K = sp.coo_matrix((sK, (self.iK, self.jK)), shape=(self.ndof, self.ndof)).tocsc()
        return K

    def body_load(self, xPhys, g):
        """consistent-ish lumped body force: each element puts x*g*t*h^2/4 on its 4 nodes."""
        F = np.zeros(self.ndof)
        w = xPhys * self.t * self.h ** 2 / 4.0
        for k in range(4):
            np.add.at(F, self.edof[:, 2 * k], w * g[0])
            np.add.at(F, self.edof[:, 2 * k + 1], w * g[1])
        return F


def density_filter(grid, rmin):
    nx, ny, h = grid.nx, grid.ny, grid.h
    r = int(np.ceil(rmin / h))
    rows, cols, vals = [], [], []
    i, j = np.meshgrid(np.arange(nx), np.arange(ny))
    i, j = i.ravel(), j.ravel()
    e = j * nx + i
    for di in range(-r, r + 1):
        for dj in range(-r, r + 1):
            w = rmin - h * np.hypot(di, dj)
            if w <= 0:
                continue
            i2, j2 = i + di, j + dj
            ok = (i2 >= 0) & (i2 < nx) & (j2 >= 0) & (j2 < ny)
            rows.append(e[ok]); cols.append((j2 * nx + i2)[ok]); vals.append(np.full(ok.sum(), w))
    H = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(grid.ne, grid.ne)).tocsr()
    Hs = np.asarray(H.sum(1)).ravel()
    return H, Hs


def solve(grid, Ee, loads, fixed):
    """loads: list of full load vectors. Returns list of displacement vectors."""
    free = np.setdiff1d(np.arange(grid.ndof), fixed)
    K = grid.assemble(Ee)[free][:, free]
    lu = splu(K.tocsc())
    out = []
    for F in loads:
        U = np.zeros(grid.ndof)
        U[free] = lu.solve(F[free])
        out.append(U)
    return out


def von_mises(grid, U, solid_E=None):
    """centroid von Mises of each element using the solid modulus (stress in material)."""
    E = grid.E if solid_E is None else solid_E
    D = D_matrix(E, grid.nu)
    B0 = B_matrix(0.0, 0.0, grid.h)
    s = (U[grid.edof] @ B0.T) @ D.T
    return np.sqrt(s[:, 0] ** 2 + s[:, 1] ** 2 - s[:, 0] * s[:, 1] + 3 * s[:, 2] ** 2), s


def simp(grid, loads, fixed, design, solid, void, volfrac, rmin, penal=3.0, maxit=200,
         tol=0.01, move=0.2, body=None, Emin_ratio=1e-9, x0=None, verbose=True, min_it=30,
         Efix=None):
    """
    loads : list of fixed load vectors (one per load case)
    body  : list (per load case) of (gu, gv) body force per unit volume of SOLID material
            [N/mm^3], applied in proportion to xPhys (design-dependent), or None
    design/solid/void : boolean masks over elements (design = not solid and not void)
    volfrac : target mean density over DESIGN elements
    Objective: sum of compliances over load cases.
    Efix  : optional per-element modulus array (NaN = not fixed): inserts such as steel pins,
            which must also be in `void` (no volume, no design variable).
    """
    E0 = grid.E
    Emin = E0 * Emin_ratio
    H, Hs = density_filter(grid, rmin)
    x = np.full(grid.ne, volfrac) if x0 is None else x0.copy()
    x[solid], x[void] = 1.0, 0.0
    nd = design.sum()
    hist = dict(c=[], vol=[], change=[])
    if body is None:
        body = [None] * len(loads)

    def phys(xv):
        xp = (H @ xv) / Hs
        xp[solid], xp[void] = 1.0, 0.0
        return xp

    xPhys = phys(x)
    for it in range(maxit):
        Ee = Emin + xPhys ** penal * (E0 - Emin)
        if Efix is not None:
            Ee = np.where(np.isfinite(Efix), Efix, Ee)
        Fs = [F + (grid.body_load(xPhys, g) if g is not None else 0) for F, g in zip(loads, body)]
        Us = solve(grid, Ee, Fs, fixed)
        c = 0.0
        dc = np.zeros(grid.ne)
        for F, U, g in zip(Fs, Us, body):
            ue = U[grid.edof]
            ce = np.einsum("ij,jk,ik->i", ue, grid.KE, ue) * grid.t
            c += F @ U
            dc += -penal * xPhys ** (penal - 1) * (E0 - Emin) * ce
            if g is not None:
                w = grid.t * grid.h ** 2 / 4.0
                dc += 2 * w * (ue[:, 0::2].sum(1) * g[0] + ue[:, 1::2].sum(1) * g[1])
        dc[~design] = 0.0
        dv = np.zeros(grid.ne); dv[design] = 1.0 / nd
        # chain rule through the density filter
        dc = H.T @ (dc / Hs)
        dv = H.T @ (dv / Hs)
        dc = np.minimum(dc, -1e-12 * np.abs(dc).max())     # OC needs dc <= 0
        # OC bisection
        l1, l2 = 0.0, 1e12
        xd = x[design]; dcd = dc[design]; dvd = np.maximum(dv[design], 1e-30)
        while (l2 - l1) / (l1 + l2 + 1e-30) > 1e-4:
            lm = 0.5 * (l1 + l2)
            xn = np.clip(xd * np.sqrt(-dcd / (dvd * lm)), np.maximum(0, xd - move), np.minimum(1, xd + move))
            xt = x.copy(); xt[design] = xn
            if phys(xt)[design].mean() > volfrac:
                l1 = lm
            else:
                l2 = lm
        change = np.abs(xn - xd).max()
        x[design] = xn
        xPhys = phys(x)
        vol = xPhys[design].mean()
        hist["c"].append(c); hist["vol"].append(vol); hist["change"].append(change)
        if verbose and (it % 10 == 0 or change < tol):
            print(f"  it {it:3d}  c={c:.4e}  vol={vol:.3f}  change={change:.3f}  "
                  f"grey={np.mean((xPhys[design] > 0.1) & (xPhys[design] < 0.9)):.3f}", flush=True)
        if change < tol and it >= min_it:
            break
    return xPhys, hist


# ------------------------------------------------------------------ geometry helpers
def rasterize(grid, geom):
    """element mask: centroid inside the shapely geometry."""
    import shapely
    return shapely.contains_xy(geom, grid.ec[:, 0], grid.ec[:, 1])


def chaikin(pts, n=3):
    p = np.asarray(pts)
    if np.allclose(p[0], p[-1]):
        p = p[:-1]
    for _ in range(n):
        q = 0.75 * p + 0.25 * np.roll(p, -1, 0)
        r = 0.25 * p + 0.75 * np.roll(p, -1, 0)
        p = np.empty((2 * len(q), 2)); p[0::2] = q; p[1::2] = r
    return np.vstack([p, p[:1]])


def density_to_geometry(grid, xPhys, level=0.5, smooth=3, simplify=0.02):
    """marching squares on the element-centre density field + Chaikin smoothing -> shapely."""
    from skimage import measure
    from shapely.geometry import Polygon
    from shapely.ops import unary_union
    g = np.pad(grid.grid(xPhys), 1, constant_values=0.0)
    polys = []
    for c in measure.find_contours(g, level):
        if len(c) < 4:
            continue
        uv = np.stack([grid.u0 + (c[:, 1] - 0.5) * grid.h, grid.v0 + (c[:, 0] - 0.5) * grid.h], 1)
        uv = chaikin(uv, smooth)
        P = Polygon(uv).buffer(0)
        if P.area > 1e-3:
            polys.append(P)
    polys.sort(key=lambda P: -P.area)
    geom = Polygon()
    for k, P in enumerate(polys):
        rp = P.representative_point()
        depth = sum(1 for Q in polys[:k] if Q.contains(rp))
        geom = geom.union(P) if depth % 2 == 0 else geom.difference(P)
    return geom.simplify(simplify).buffer(0)


def plot_result(path, grid, xPhys, hist, title, geom=None, vm=None, vm_mask=None, extra=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ext = [grid.u0, grid.u0 + grid.nx * grid.h, grid.v0, grid.v0 + grid.ny * grid.h]
    aspect = (ext[1] - ext[0]) / (ext[3] - ext[2])
    wide = aspect > 6
    if wide:
        fig = plt.figure(figsize=(18, 11))
        axs = [fig.add_subplot(4, 1, 1), fig.add_subplot(4, 1, 2), fig.add_subplot(4, 1, 3),
               fig.add_subplot(4, 2, 7), fig.add_subplot(4, 2, 8)]
    else:
        fig = plt.figure(figsize=(16, 10))
        axs = [fig.add_subplot(2, 2, 1), fig.add_subplot(2, 2, 2), fig.add_subplot(2, 2, 3),
               fig.add_subplot(4, 2, 6), fig.add_subplot(4, 2, 8)]
    a = axs[0]
    a.imshow(grid.grid(xPhys), origin="lower", extent=ext, cmap="gray_r", vmin=0, vmax=1)
    a.set_title(f"{title}: SIMP density (p=3, filtered)"); a.set_aspect("equal")
    a = axs[1]
    if geom is not None:
        gs = getattr(geom, "geoms", [geom])
        for G in gs:
            a.fill(*G.exterior.xy, color="#c9a227", ec="k", lw=0.5)
            for I in G.interiors:
                a.fill(*I.xy, color="w", ec="k", lw=0.5)
        if extra:
            for f in extra:
                f(a)
    a.set_xlim(ext[0], ext[1]); a.set_ylim(ext[2], ext[3]); a.set_aspect("equal")
    a.set_title("thresholded + smoothed profile (with non-design regions, holes)")
    a = axs[2]
    if vm is not None:
        v = np.where(vm_mask, vm, np.nan)
        im = a.imshow(grid.grid(v), origin="lower", extent=ext, cmap="turbo")
        plt.colorbar(im, ax=a, fraction=0.025, label="von Mises MPa")
        a.set_title("re-analysis of final geometry: von Mises (envelope of load cases)")
        a.set_aspect("equal")
    else:
        a.axis("off")
    axs[3].semilogy(hist["c"]); axs[3].set_ylabel("sum compliance N·mm"); axs[3].grid(alpha=.3)
    axs[3].set_title("convergence")
    axs[4].plot(hist["vol"], label="vol frac (design)"); axs[4].plot(hist["change"], label="max change")
    axs[4].legend(); axs[4].grid(alpha=.3); axs[4].set_xlabel("iteration")
    plt.tight_layout()
    plt.savefig(path, dpi=110)
    plt.close(fig)
