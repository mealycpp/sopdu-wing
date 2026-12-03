"""Section / material properties (N, mm, MPa; line mass t/mm)."""
import math
E_CF, G_CF, RHO_CF = 120e3, 4.5e3, 1.55e-9        # pultruded CF rod (E as the strip model; G typical in-plane shear)
RHO_TPU = 1.21e-9
D_ROD = 1.0
I_ROD = math.pi * D_ROD ** 4 / 64; A_ROD = math.pi * D_ROD ** 2 / 4; J_ROD = math.pi * D_ROD ** 4 / 32
# rev C.2 vein: 2.1 wide x 2.0 tall, closed channel 1.2 x 1.2 (Z 0.4..1.6)
VW, VH, CW, CH = 2.1, 2.0, 1.2, 1.2
I_BOX = (VW * VH ** 3 - CW * CH ** 3) / 12          # same as analysis/revC_twist.py
I_SOL = VW * VH ** 3 / 12
A_BOX = VW * VH - CW * CH
J_BOX = 4 * ((VW - 0.45) * (VH - 0.4)) ** 2 / (2 * (VW - 0.45) / 0.4 + 2 * (VH - 0.4) / 0.45)   # thin-wall Bredt (walls 0.45, roof/floor 0.4)
def J_rect(b, h):
    a, c = max(b, h), min(b, h)
    return a * c ** 3 * (1 / 3 - 0.21 * c / a * (1 - c ** 4 / (12 * a ** 4)))


def beams(E_tpu=26.0, rod_torsion=False):
    G_tpu = E_tpu / 3.0
    rod = dict(EI=E_CF * I_ROD + E_tpu * I_BOX, GJ=G_tpu * J_BOX + (G_CF * J_ROD if rod_torsion else 0.0),
               EA=E_CF * A_ROD + E_tpu * A_BOX, m=RHO_CF * A_ROD + RHO_TPU * A_BOX)
    tpu = dict(EI=E_tpu * I_SOL, GJ=G_tpu * J_rect(VW, VH), EA=E_tpu * VW * VH, m=RHO_TPU * VW * VH)
    rod['EIz'] = rod['EI']; tpu['EIz'] = E_tpu * VH * VW ** 3 / 12
    rim = dict(EIz=E_tpu * 0.8 * 0.9 ** 3 / 12, EI=E_tpu * 0.9 * 0.8 ** 3 / 12, GJ=G_tpu * J_rect(0.9, 0.8), EA=E_tpu * 0.72, m=RHO_TPU * 0.72)
    le = dict(EIz=E_tpu * 0.8 * 2.0 ** 3 / 12, EI=E_tpu * 2.0 * 0.8 ** 3 / 12, GJ=G_tpu * J_rect(2.0, 0.8), EA=E_tpu * 1.6, m=RHO_TPU * 1.6)
    barb = dict(EI=E_tpu * 0.8 ** 4 / 12, GJ=G_tpu * J_rect(0.8, 0.8), EA=E_tpu * 0.64, m=RHO_TPU * 0.64)
    # what-if: base vein as a bonded CF tube (od/id mm), torsion carried
    def tube(od, idd):
        I = math.pi * (od ** 4 - idd ** 4) / 64
        return dict(EI=E_CF * I + E_tpu * I_BOX, EIz=E_CF * I, GJ=G_CF * 2 * I, EA=E_CF * math.pi * (od ** 2 - idd ** 2) / 4,
                    m=RHO_CF * math.pi * (od ** 2 - idd ** 2) / 4 + RHO_TPU * A_BOX)
    return dict(rod=rod, tpu_vein=tpu, rim=rim, le_strip=le, barb=barb, tube2x1=tube(2.0, 1.0), tube3x2=tube(3.0, 2.0),
                rod_bonded=dict(rod, GJ=G_tpu * J_BOX + G_CF * J_ROD))


def fabric(Et=20.0, Gt=2.0, N0=0.02, nu=0.2):
    """Et, Gt, N0 in N/mm (20 N/mm = 20 kN/m, the strip model's sag value). Icarex-class ripstop."""
    return dict(Et1=Et, Et2=Et, nu=nu, Gt=Gt, N0=N0)


FABRIC_AREAL = 31e-6 * 1e-3 * 1e-3     # 31 g/m^2 -> t/mm^2  (3.1e-11)
