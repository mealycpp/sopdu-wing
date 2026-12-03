# SOPDU wing: rev D summary (changes against rev C.3)

Rev D brings the half-wing to **38.1 g without root parts, under the 40.0 g target** (C.3 was 45.05 g). With PA6-CF root parts it is 47.0 g (C.3: 55.65 g). Both wings with root parts weigh 94.0 g. The main structural changes:
- every rod root is now bonded to the spar (D2);
- P4 is a gull tip with a first mode of 30 Hz, against the 2-5 Hz of the C.3 fingers (D3);
- the spar is lighter, telescoped and scarfed.

## What changed, with numbers

| Area | Rev C.3 | Rev D | Source |
|---|---|---|---|
| Spar | 4/2.5 roll-wrapped X 8-585 + 6/4 doubler X 8-310 (14.2 g) | Pultruded 6/4 X 8-310 telescoped over pultruded 4/2.5 X 270-552, 40 mm overlap (10.5 g) | 03, D3 |
| Doubler end | plain step; fillet was to be wiped | scarf X 295-310 to a 0.2 mm wall, fillet kept (peak bond shear 22-49 -> 4.8 MPa, model) | 14 |
| Collar 2 | X 313.4, 0.4 mm from the step | X 315.0 on the bare 4/2.5; clamp 0.075 -> 0.03 on all collars | 14, 20 |
| P2 outer rod | v304 | v282 (a boss may not sit on the scarf) | integration |
| Bosses | keyhole, 6 mm, teardrop bore | open-top saddle 3.5/4.0 mm with aft gusset, centred on the channel; 6 mm root ramp | 01, 14 |
| **Rod roots, P1/P2** | TPU-only roots aft of the bore (Le 27 mm; a hinge) | **bond window**: channel unroofed over the boss, slot up into the bore, epoxy wicked in; rod bonded to the 6/4 | D2 |
| Rims, LE strip | 0.9 everywhere, strip 2.0 | joint/LE edges 0.45, free edges 0.9, strip 0.9, lowered vein stubs | 02 rec |
| **P4** | 5 slotted fingers on a base vein; modes 2.2/3.5/4.9 Hz | **gull tip**: TE swept forward from X 512 to a tip at (590, 40), LE swept 45° from the spar end, 5 rods each in its own boss, no fingers or barbs; first mode **32.9 Hz** (29.9 with air) | 13, D3 |
| Rods per wing | 22 (473 mm on P4) | 21 (490 mm on P4), 15 bars | |
| Fabric | counted at 31 g/m² | 37 g/m² (PC31 = 31 g/yd²); 240 °C first layer over fabric | 15 |
| Root fitting / rib | PETG-CF 6.19 / 4.41 g (fails the new loads) | same shape in PA6-CF 5.19 / 3.70 g; hardened 3 mm dowel | 04 |
| Tip plug | collar 4.0 mm, did not stop the boss | 5.0 mm shoulder against the tip boss (0.22 mm gap) | 01 |
| L/R | flip the template over | explicit LEFT templates; raised "Pn L/R" tag on every panel | 20 #12 |
| Print files | STL plus manual pauses | 3MFs with custom pauses (park at the chute, 170 °C standby, net-zero Z/E), 240/228 °C | 19, 20 #7, 15 |
| Coupons | C1-C5 | regenerated for rev D, plus **C6 G1 root-stiffness coupon** and the C7 bench card | 18, 20 |
| Simulator | v1 only | v2 default + v1 toggle, washout option, root springs, gull strips, thrust correction, telescoped line mass, root stress Z(6,4) | 11, 05, 12, 20 |

### Half-wing mass (g), rev D (C.3)

| Item | Rev D | C.3 |
|---|---|---|
| P1 / P2 / P3 / P4 | 7.54 / 4.29 / 2.41 / 2.65 | 8.92 / 5.27 / 3.02 / 4.19 |
| Spar 6/4 / 4/2.5 | 7.19 / 3.35 | 7.35 / 6.85 |
| Rods | 4.35 | 4.31 |
| Fabric incl. wrap | 3.91 | 3.20 |
| Collars + tip plug | 0.93 | 0.94 |
| Adhesive | 1.48 | 1.00 |
| **Without root parts** | **38.10** | 45.05 |
| Root fitting + rib | 8.89 | 10.60 |
| **Half-wing** | **46.99** | 55.65 |

The CG is at (211.3, 52.6, 2.3) mm. Flap inertia is 3.19e-3 kg·m² per wing.

## D2: rod-root fix (`analysis/revD/d2_root_fe.py`, 2D plane-stress FE adapted from 01's `root_fe.py`)

Le is the extra equivalent rod length relative to Y0 = 3.5 (the strip model's vein root). G1 is the deflection under 10 g at 100 mm; pass is ≤ 7.0 mm.

| Option | Le mm (k N·mm/rad) | G1 mm | Mass per wing | Verdict |
|---|---|---|---|---|
| REC (01 saddle + gusset 2), TPU only | 17.2 (343) | 8.41 | 0 | fails |
| (b) gusset 4 / 6 / 10 | 12.4 / 11.3 / 10.4 | 7.62 / 7.44 / 7.28 | +0.1 to 0.4 g | fails (saturates) |
| (a) spar axis raised to Z 5.6 | doubler 4.6 (1276) | 6.32 | about +0.5 g, re-topopt the rib | **breaks P3/P4**: tube roots go to 19.0 mm / 8.71 mm |
| (c) Kevlar lash + epoxy bridge, root at Y 2.35 | 0.73 | 5.67 | about +0.25 g | passes; hand lashing on 11 roots |
| **(W) bond window (chosen)** | **6/4: 0.18 (3.2e4); 4/2.5: 1.23 (4.8e3)** | **5.58 / 5.76** | **about +0.2 g** (epoxy plus about 4 mm more rod on P1/P2, less TPU) | lightest that passes; one procedure for all 19 roots, including P3/P4 (whose TPU-only roots read 6.81 mm, too close to 7.0 with E_TPU scatter) |

A dry window (epoxy forgotten) reads 6.98 mm on the 6/4 and is a free hinge on the 4/2.5, so G1 on coupon C6 and on the wing (v84, v370) catches it.

In the twist model, the bond window against TPU-only roots changes L/W at the old 12/±20/3.5/6 point from 1.317 to 1.165 (v1). The fix is worth about +13 % lift there.

## D3: gull-tip P4 (`parts/gen_P4.py`, FE `analysis/revD/p4_fea.py` with the 13_fea solver)

- **Geometry.** The tip is at (590, 40), the LE is swept 45°, the TE departs the envelope at X 512, and the tip radius is 3 mm.
  - Rods: v458 (141 mm), fan g1/g2/g3 (127/103/77 mm, swept 21-33°), lead primary (44 mm along the swept LE). Each sits in its own saddle boss with a bond window.
  - Membrane spans at the TE are 34-35 mm.
  - The outline stays inside the planform envelope (0.0 mm violation).
- **TPU.** P4 is 2.65 g (C.3: 4.19 g).
- **Modes.** Bosses clamped, LE pinned along the spar: 32.9 / 74.0 / 99.9 Hz, and 29.9 / 67.7 / 92.5 Hz with air added mass. That is 7.5x the 4 Hz flap frequency, against the required 3x. With E_TPU 9.2 / 60 MPa the first mode is 29.7 / 30.2 Hz.
- **Twist at cruise** (12 m/s, ±20°, 3.5 Hz, 6°, mid-downstroke).
  - FE: 4.9-5.0° over X 460-510, 4.3-4.5° over X 520-540, 3.2-6.3° over X 550-570.
  - Strip model (updated for the gull: chord = TE − LE, and strips beyond the spar end are cantilevers from the spar loaded on [LE, TE]): 8.2 to 3.0°, then 2.4 and 1.8° at X 560/580.
  - The strip model is about 35 % high over X 460-520 and low at the tip. `out/twist_vs_span.png` shows both.
- **Aero consequence (open).** The gull tip twists much less than the C.3 fingers did in the strip model (C.3 tip 8.9°). That finger twist came from a structure that hinges and flutters, so it was never buildable.
  - At the old cruise point the outer-wing α_eff max rises from 17.8 to 24.5° (v1), and the cycle above 18° goes from 0 to 28 %. Under v2: 22.6 to 25.7°, and 22 to 29 %.
  - Washout helps (10° linear, re-trimmed: v1 19.1°, v2 19.9°) but does not remove it.
  - **The operating point must be re-swept with the rev D wing** (D6, vehicle). The washout jig shims for 5° and 10° are in BUILD_NOTES step 11.

## D5: simulator status

- **`sim/model.js`.** All options are off by default, so the v1 path is bit-identical to the rev C port. The options:
  - `p.aero = {model: 'v2'}` (11);
  - `p.washout` / `washoutShape` (05: linear, outer, elliptic, hand);
  - `p.kRoot` (D2 springs);
  - gull-strip treatment through `geo.leX` / `leY`;
  - `lineMass` with `coreX0` / `sparX1`.
- **`sim/index.html`** (rebuilt with `sim/build.py`): v2 is the default, with a v1 toggle. It also has a rod-root selector (bond window / TPU only / clamped), washout amount and shape, and a thrust correction of 1.0 / 0.95 / 0.75 with the unsteady caveat text. The root spar stress uses Z(6,4). RSCL branding, the "Dr. Mohamed El-Hadedy" credit and the Bird vs SOPDU mode are kept; Bird vs SOPDU uses the same aero model for both sides.
- **`sim/validate.py` passes.** The v1 path matches the frozen rev C Python reference to 1.1e-15 (the reference runs against the rev C.3 wingspec snapshot, `sim/ref/wingspec_revC3.py`). The rev D page derivation matches `analysis/revD_twist.py` to 1e-4 over 12 cases x 4 quantities.
- **`sim/revd_eval.js`** is the sweep helper for the vehicle agent. `out/revD_wing_interface.json` has `sim.sim_ready = true`.

## Verification (`analysis/revD/verify_revD.py`, independent of the generators): all 14 checks pass

The 14 checks are:
1. all 50 STLs are watertight;
2. L files equal mirror(R) except the tags;
3. everything fits the bed, including the fabric sheets (P1 uses 246 of 256 mm);
4. layer faces exist at Z 0.4, 0.8, 1.6 and 2.0, and the 8 3MFs validate (pauses after Z 0.4 and 1.6, 240/228 °C, net-zero custom G-code);
5. channels: void at Z 1.0, floor solid, roof closed except the 19 declared windows, which are open; every rod root sits in a boss;
6. interferences: only the expected shingle pads and collar pegs;
7. masses recomputed from scratch agree with the interface file within 0.1 g;
8. sub-line islands on the panels are ≤ 0.30 mm²;
9. the emboss tags are clear of the veins;
10. gull tip: inside the envelope, mode ≥ 12 Hz, 0.22 mm tip-plug stop;
11. the rod cut plan covers all 21 rods, with cut = channel − 0.5;
12. no boss on the scarf; collar 2 fully on the 4/2.5; bores within 0.16 mm of the spar axis;
13. sim validation;
14. coupons: 10 plates, watertight, on the bed, about 86 min.

## Open risks and limits

1. **Operating point (D6, vehicle).** The rev D wing, v2 model and real AUW need a re-sweep; the stiffer gull tip increases outer-wing α. The FE suggests the strip model under-predicts tip twist, so the real tip is somewhat better than the strip model says. Thrust is unproven until G2.
2. **Bond windows depend on workmanship.** The epoxy must fill the slot. G1 on coupon C6 and on every wing is mandatory. Kevlar lash is the fallback. The FE is 2D plane stress (upper-bound stiffness for the TPU parts; the epoxy is assumed fully bonded to the carbon).
3. **The saddle boss is split by the 1.2 mm window slot.** It keeps two lands of 1.15 mm (6/4) or 1.4 mm (4/2.5) under the bore. The epoxy refills the slot, but snap retention before bonding is reduced. C3/C6 coupons decide.
4. **Root fitting ±20° stroke limit** (04) against the vehicle's ±25-30° candidates. PA6-CF is assumed to beat PETG-CF in fatigue but this is not measured. Replace the fitting every 25 flights.
5. **Gull-tip twist model.** The strip model is approximate beyond the spar end, and the FE used strip-model loads (not coupled). The 66 mm pitch-window artifact (13) is still in the strip model; the P3 station swing is visible in the plot.
6. **3MFs have not been opened in real Bambu Studio.** They were validated against its v02.08.02.61 source. The park position X 60 Y 265 is taken from the P1S start G-code's purge chute; check it on the first coupon.
7. **Not implemented in geometry:**
   - the TE Dyneema leech line (documented as an option);
   - the solar cells (the P1 frame is sized for them; P2 frame skipped, D8);
   - the 06 feathering yoke (not cleared);
   - test-stand parameters (10) belong to the vehicle (body pivot ±22 vs drive ±40.09).
8. **The scarf is hand-sanded.** Its benefit (4.8 MPa) is a model figure. The C7 cycle test decides.
