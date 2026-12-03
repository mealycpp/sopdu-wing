# 13_fea — FE check of the strip model's passive twist (panels P3, P4)

## Summary
**Recommendation.** P3: the strip model holds. FE twist at mid-downstroke is within about 1° (10 %) of the strip model; P3 needs no change. P4: **not ready.** As built, fingers 1–4 have almost no static restraint, so their twist cannot be predicted and the strip model's finger treatment is invalid. P4 needs a structural change and a re-check before its twist numbers are used.

| | strip model (sim/model.js) | FE, same pressure | FE + aero coupled |
|---|---|---|---|
| P3 cruise (12 m/s, ±20°, 3.5 Hz, 6°), X 320–440 | 8.5–12.6°, mean 10.5° | 8.0–10.2°, mean 9.1° | 8.7–10.9°, mean 9.9° |
| P3 old point (6 m/s, ±30°, 4.5 Hz, 14°) | 10.0–22.1°, mean 15.9° | 11.7–14.7° | 12.1–15.1°, mean 13.6° |
| P3 rod TE deflection, cruise (326/370/414) | 31.3/26.7/27.6 mm (strip formula at the real rods) | 27.7/28.3/29.2 mm | 30.2/30.8/31.3 mm |
| P4 as built, cruise | 8.9–11.8° | finger tips 0.5–1.6 m (linear), i.e. no stiffness | — |
| P4, base-vein torsion locked (the strip model's assumption) | 8.9–11.8° | 9.3–14.3° | 9.3–13.6° |

- **P3.** The strip model's station-to-station swing (9 ↔ 12.5°, and 10 ↔ 22° at the old point) is an artifact of its 66 mm rod-pitch window. The real 44 mm rod pitch gives a smooth twist that rises outboard. The fabric couples the rods so that their TE deflections spread over only 1.5 mm, against 4.6 mm in the strip model. The rev C.3 LE wrap matters only at the LE: without it, the LE lifts up to 4.2 mm between bosses (5.5 mm at the old point, 7.1 mm if the LE strip is ignored), while the TE barely changes.
- **P4 (main finding).** Fingers 1–4 are attached only along the base vein. Their root bending moment therefore becomes torque in the base vein. The base vein's torsional stiffness is TPU only (GJ ≈ 16 N·mm², because the 1.0 mm rod sits loose in its channel), so the fingers act as near-free hinges.
  - First modes are 2.2 / 3.5 / 4.9 Hz, inside the 3.5–4.5 Hz flapping band.
  - Bonding the rods and making the finger junctions rigid (V0b) still leaves finger tips at 130–210 mm and f1 = 5.9 Hz.
  - With base-vein torsion locked (V1), the strip model's tip twist is reproduced to within about 2–3°. But the base vein's TE deflects 28 mm, not 17.6 mm, because all finger load passes through that one rod.
  - A butt (hinge-like) finger-rod junction alone, even with torsion locked, puts finger 1's tip at 80 mm instead of 21 mm. The junction must carry moment too.
- **Simple fixes do not work.** Making the base vein a bonded CF tube cures the torsion but is 15× (2/1 tube) to 65× (3/2 tube) stiffer in bending:
  - The inner-P4 twist collapses to 1–4°.
  - The P3/P4 shingle opens by about 25–29 mm at the TE (P3's edge rises 31 mm while P4's stays at 2 mm).
  - What is needed is torsional or moment restraint at the finger roots *without* stiffening the base vein in bending. One option is to root each finger rod in its own spar boss (a fan layout); another is a moment-carrying "hand" joint into a torque clip on the spar. Either is a P4 redesign: roughly 1–2 days of generator and FE work, with high risk to the slot aerodynamics and to the build.
- **Coupling effects, all small on P3:**
  - Fabric tension across the rods (5–100 N/m): rods ±0.5 mm, outboard edge bay 9.8–11.2°.
  - E_TPU 9.2/60 MPa: +0.7° / −0.3°.
  - Bonded rods: −0.4°.
  - Rims ×0.01: +0.3°.
  - P4 barbs (cross-veins): <0.2°.
  - Mesh 2.5 → 1.8 mm: <0.05°.
  - Shingle: with V1 the P4 edge tracks P3 to about 1 mm (good). As built, the P4 edge rises 62 mm and presses up into P3.
- **Dynamics.** P3 f1 = 17.3 Hz (15.3 Hz with about 0.05 kg/m² of air added mass), so quasi-static is acceptable. The dynamic amplification at stroke reversal is about 5–10 %.

**Merge.** No shared-file change is needed for P3. Two changes to make:
- In sim/model.js, replace the 66 mm pitch window with the real per-rod tributary width, to remove the ±2° (cruise) and ±10° (old point) artifact.
- P4: flag the finger root as an open structural issue. Do not merge the strip-model P4 twist or L/W as validated.

## Method (honest limits)
- **Geometry.** Panels are rebuilt read-only from parts/panel_lib.py, gen_P4.py and P*_rods.json: real rod paths, the TPU vein tails beyond each rod end, rims (0.9×0.8), the LE strip (2.0×0.8), and the P4 barbs. The mesh is Shewchuk Triangle with h = 2.5 mm (P3: 5.8k nodes; P4: 3.7k nodes).
- **Beams.** Hermite bending, torsion, a bar, and in-plane bending (`fem.py`). Rod section EI = rod + TPU box, the same as the strip model. Torsion is from the TPU only, unless the rods are bonded.
- **Fabric.** A CST membrane with a load-induced tension field: N⊥ = 25 N/m across the veins (cable estimate, swept 5–100 N/m) and N∥ ≈ 0.1 N/m along them. A free TE cannot hold chordwise pretension (a balanced pretension reacted by the rods adds no net stiffness), and an unbalanced one would stiffen spuriously, by 13 % at 2 N/m. Because the analysis is linear, the fabric's in-plane shear modulus enters only at second order. A full nonlinear tension-field (wrinkling) solver was tried; it did not converge robustly, so it was not used.
- **Supports.**
  - (A) Bosses clamped, plus collar pegs pinned.
  - (B) As A, plus the LE pinned along the spar (the rev C.3 wrap).
  - The TPU boss compliance is estimated at <5 % (beam-on-foundation) and is ignored.
- **Loads.**
  - Fixed load: the strip model's own pressure at mid-downstroke, q·CN·√((1−ξ)/ξ) mapped along the vein lines. Inertia is zero at this phase.
  - Coupled: the FE twist is fed back into CN through a fixed-point iteration.
- **What is not modelled.**
  - Linear analysis: P3 slopes reach about 0.2; the old-point values are rougher.
  - Neighbouring panels and contact.
  - Follower pressure.
  - Dynamics, beyond the modal estimate.
- **Verification** (`test_fem.py`).
  - Cantilever under uniform load: 21.2 vs 21.7 mm from beam theory.
  - Prestressed membrane strip: 0.799 vs 0.800 mm.
  - Tangent checked by finite differences.

## Files
- `REPORT.md`
- `results.json` (all cases), `extras.json` (P4/P3 extra checks)
- `strip_ref.json` / `strip_ref.js` (strip-model reference at mid-downstroke)
- `fem.py`, `geom.py`, `materials.py`, `run.py`, `extras.py`, `plots.py`, `test_fem.py`
- `figures/P3_twist_vs_strip.png`, `figures/P3_w_cruise.png`, `figures/P4_w_cruise.png`, `figures/P4_twist_variants.png`, `figures/shingle_P3_P4.png`
- `d_*.npy` (displacement fields)
- Reproduce: `node strip_ref.js && python3 run.py && python3 extras.py && python3 plots.py` (about 3 min)
