"""Crank-rocker kinematics for the SOPDU flapping drive (right wing, XZ plane, origin = wing pivot).
Horn: eye at R_H = 16 mm inboard of the pivot (X = -16 at phi = 0); wing tip up (+phi) moves the eye DOWN.
Crank centre O2 = (XC, -H); crank pin radius r; pushrod length L."""
import numpy as np
from scipy.optimize import brentq, fsolve
R_H = 16.0

def eye(phi):
    return np.array([-R_H * np.cos(phi), -R_H * np.sin(phi)])

def phi_of_theta(theta, XC, H, r, L):
    """wing angle for crank angle theta (theta measured from +Z (up) towards +X, rotating so that
    the pin goes up -> wing goes down).  Two assembly branches: choose the one with the rod above the pin."""
    P = np.array([XC + r * np.sin(theta), -H + r * np.cos(theta)])
    f = lambda ph: np.hypot(*(eye(ph) - P)) - L
    # eye is above the pin: solve on the branch where eye Z > pin Z, phi in (-80, 80) deg
    grid = np.linspace(-1.4, 1.4, 281); v = np.array([f(g) for g in grid])
    roots = [brentq(f, grid[i], grid[i + 1]) for i in range(len(grid) - 1) if v[i] * v[i + 1] < 0]
    roots = [ro for ro in roots if eye(ro)[1] > P[1]]
    return min(roots, key=abs)

def synth(A_deg, XC=None, H=45.0):
    """time-ratio-1 synthesis: O2 on the chord B1B2 (x = -16 cos A), r = 16 sin A, L = H. If XC is given
    (crank centre fixed by the cruise design) solve r, L so the stroke is exactly +-A about horizontal."""
    A = np.radians(A_deg)
    if XC is None:
        return dict(XC=-R_H * np.cos(A), H=H, r=R_H * np.sin(A), L=H)
    O2 = np.array([XC, -H])
    B1, B2 = eye(A), eye(-A)            # wing up (eye low) / wing down (eye high)
    d1, d2 = np.hypot(*(B1 - O2)), np.hypot(*(B2 - O2))   # = L - r , L + r  (extreme = collinear)
    return dict(XC=XC, H=H, r=(d2 - d1) / 2, L=(d1 + d2) / 2)

def sweep(g, n=720):
    th = np.linspace(0, 2 * np.pi, n, endpoint=False)
    ph = np.array([phi_of_theta(t, g['XC'], g['H'], g['r'], g['L']) for t in th])
    return th, ph
