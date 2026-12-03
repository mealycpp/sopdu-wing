"""Minimal horseshoe vortex-lattice (Bertin & Cummings form) for the tail alone.
Body axes: x aft (m), y right, z up. Freestream flows toward +x.
Surfaces: list of dicts with 4 corners (LEroot, LEtip, TEtip, TEroot), nc, ns, and an
optional 'hinge' (point, unit axis) + 'delta' (rad) deflection (all-moving surface: normals rotated)."""
import numpy as np

def _seg(P, A, B, core=1e-6):
    r1 = P - A; r2 = P - B; r0 = B - A
    c = np.cross(r1, r2); c2 = np.einsum('...i,...i', c, c)
    n1 = np.linalg.norm(r1, axis=-1); n2 = np.linalg.norm(r2, axis=-1)
    ok = (c2 > core ** 2)
    k = np.where(ok, (np.einsum('...i,...i', r0, r1) / np.where(n1 > 0, n1, 1) - np.einsum('...i,...i', r0, r2) / np.where(n2 > 0, n2, 1)) / (4 * np.pi * np.where(ok, c2, 1)), 0.0)
    return c * k[..., None]

def rotate(v, axis, ang):
    axis = axis / np.linalg.norm(axis)
    return v * np.cos(ang) + np.cross(axis, v) * np.sin(ang) + axis * np.dot(axis, v) * (1 - np.cos(ang))

def lattice(surfs):
    A, B, C, N, S, own, Q = [], [], [], [], [], [], []
    for si, s in enumerate(surfs):
        P = np.asarray(s['corners'], float); nc, ns = s['nc'], s['ns']
        for i in range(ns):
            u0, u1 = i / ns, (i + 1) / ns
            for j in range(nc):
                v0, v1 = j / nc, (j + 1) / nc
                def pt(u, v):
                    le = P[0] + (P[1] - P[0]) * u; te = P[3] + (P[2] - P[3]) * u
                    return le + (te - le) * v
                a = pt(u0, v0 + 0.25 * (v1 - v0)); b = pt(u1, v0 + 0.25 * (v1 - v0))
                cp = pt(0.5 * (u0 + u1), v0 + 0.75 * (v1 - v0))
                n = np.cross(pt(u1, v0) - pt(u0, v1), pt(u1, v1) - pt(u0, v0)); n /= np.linalg.norm(n)
                if n[2] < 0 or (abs(n[2]) < 1e-9 and n[1] < 0): n = -n
                d = s.get('delta', 0.0)
                if d:
                    n = rotate(n, np.asarray(s['hinge'][1], float), d)
                area = 0.5 * np.linalg.norm(np.cross(pt(u1, v1) - pt(u0, v0), pt(u0, v1) - pt(u1, v0)))
                A.append(a); B.append(b); C.append(cp); N.append(n); S.append(area); own.append(si)
                Q.append(pt(0.5 * (u0 + u1), v0 + 0.25 * (v1 - v0)))
    return dict(A=np.array(A), B=np.array(B), C=np.array(C), N=np.array(N), S=np.array(S), own=np.array(own), Q=np.array(Q))

def solve(L, Vinf, rho=1.225):
    A, B, C, N = L['A'], L['B'], L['C'], L['N']
    far = np.array([50.0, 0, 0])
    Cp = C[:, None, :]
    w = _seg(Cp, A[None], B[None]) + _seg(Cp, B[None], (B + far)[None]) + _seg(Cp, (A + far)[None], A[None])
    AIC = np.einsum('ijk,ik->ij', w, N)
    G = np.linalg.solve(AIC, -N @ Vinf)
    dl = B - A
    F = rho * G[:, None] * np.cross(np.broadcast_to(Vinf, dl.shape), dl)   # N per panel (Kutta-Joukowski)
    return G, F
