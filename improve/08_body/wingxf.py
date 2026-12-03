"""wing frame -> body frame (right wing; mirror y for left)."""
import numpy as np, math
import gen_body as G
ci, si = G.ci, G.si
U = np.array([ci, 0, -si]); WV = np.array([si, 0, ci]); EY = np.array([0, 1.0, 0])
ZP = 4.4  # pivot height in wing frame

def rot(axis, th):
    a = axis / np.linalg.norm(axis); K = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    return np.eye(3) + math.sin(th) * K + (1 - math.cos(th)) * K @ K

def wing_to_body(P, flap_deg=0.0, side=+1):
    """P (N,3) wing frame (X span, Y chord aft, Z up). flap +ve = wing tip up."""
    P = np.asarray(P, float)
    B = P[:, 0:1] * EY + P[:, 1:2] * U + (P[:, 2:3] - ZP) * WV      # right wing at pivot origin
    # tip up for right wing = rotation about +U? check: point (X>0) should get +z
    ax = U if (rot(U, 0.1) @ EY)[2] > 0 else -U
    R = rot(ax, math.radians(flap_deg))
    B = B @ R.T + np.array([0, G.YP, 0])
    if side < 0:
        B[:, 1] *= -1
    return B

def faces(F, side):
    """wing->body map is a reflection for the right wing (det -1); the left wing mirrors back."""
    return F[:, ::-1] if side > 0 else F
