# SOPDU half-wing: rev D build sheet

This is the only build sheet for rev D. It replaces the rev B/C/C.3 notes, which are kept in `out/archive_revC3/` for history only. Every number comes from `wingspec.py`; the REV D block at the end of that file overrides the earlier blocks. Printing is covered in `PRINT_GUIDE.md`, inspection in `INSPECTION_CHECKLIST.md`, and the changes against C.3 in `REVD_SUMMARY.md`.

Frame: right wing, X along the span from the flap pivot, Y along the chord, aft from the spar line, Z up, with the panel bed face at Z 0. The left wing is the mirror image in X.

## 1. What the wing is (rev D)

- **Spar.** Telescoped pultruded carbon:
  - 6/4 tube from X 8 to X 310 (in the root socket at X 8 to 40).
  - 4/2.5 tube from X 270 to X 552.
  - 40 mm bonded overlap. The 6/4 end is scarfed over X 295 to 310 down to a 0.2 mm wall, and the epoxy fillet at the scarf end is kept.
  - The spar now ends at X 552, at the gull-tip boss.
- **Panels.** Four TPU 95A feather panels, P1 to P4, printed onto Icarex PC31 (37 g/m², i.e. 31 g/yd²).
  - Pause 1 at Z 0.4 is for the fabric. Pause 2 at Z 1.6 is for the rods.
  - **21 rods** per wing, all uxcell 1.0 mm solid carbon, captured in closed channels.
  - Every rod is rooted in its own **open-top saddle boss** (3.5 mm long on the 6/4, 4.0 mm on the 4/2.5, with an aft gusset).
  - Over each boss the channel is **unroofed (bond window)**. After assembly, thin epoxy wicked into the window bonds the rod root directly to the carbon spar. This is the D2 fix for the P1/P2 rod roots, which acted as hinges in C.3.
- **P4 is a gull tip** (D3): a pointed tip swept 45° at the leading edge, inside the old planform envelope.
  - It has 5 rods: v458 plus 3 fan rods plus a lead primary along the swept LE. Each is rooted in its own boss.
  - The rev C fingers are gone. They had modes at 2.2, 3.5 and 4.9 Hz, inside the flapping band.
  - The gull P4's first mode is 32.9 Hz (29.9 Hz with air added mass) against the ≥ 12 Hz requirement.
- **Root parts.** The root fitting and root rib keep their rev C shapes and are printed in **PA6-CF** (dried) instead of PETG-CF. The pivot pin is a **hardened 3 mm dowel**.
- **Collars and tip plug.** Three PETG-CF snap collars with integrated pegs; clamp interference is 0.03 mm (was 0.075). Collar 2 moved to X 315.0, off the scarf end. A PETG-CF tip plug has a 5.0 mm shoulder that actually stops the P4 tip boss.
- **LE wrap.** A fabric leading-edge wrap flap (the C.3 sail-luff) is on every panel. It is notched at each boss and collar and bonded after assembly.
- **L/R tags.** Every print file carries a raised tag reading "P1 R", "P3 L" and so on. The fabric templates come as explicit RIGHT and LEFT sets.

## 2. Mass, one half-wing (pipeline: `out/validation_revD.json`, `out/revD_wing_interface.json`)

| Item | Material | rev D g | rev C.3 g |
|---|---|---|---|
| P1 / P2 / P3 / P4 | TPU 95A | 7.54 / 4.29 / 2.41 / 2.65 | 8.92 / 5.27 / 3.02 / 4.19 |
| TPU panels total | | **16.89** | 21.40 |
| Spar 6/4 X 8-310 (incl. scarf) | pultruded CF | 7.18 | 7.35 (doubler) |
| Spar 4/2.5 X 270-552 | pultruded CF | 3.35 | 6.85 (X 8-585) |
| Rods, 21 x 1.0 (3563 mm cut) | CF | 4.35 | 4.31 (22 rods) |
| Fabric incl. LE wrap flaps | Icarex PC31, 37 g/m² | 3.91 | 3.20 (at 31 g/m², under-counted) |
| Collars 1/2/3 + tip plug | PETG-CF | 0.93 | 0.94 |
| Adhesives (CA, epoxy, 19 bond windows) | | 1.48 | 1.00 |
| **Half-wing without root fitting and rib** | | **38.09** (target 40.0) | 45.05 |
| Root fitting / root rib | PA6-CF | 5.19 / 3.70 | 6.19 / 4.41 (PETG-CF) |
| **Half-wing with root parts** | | **46.98** | 55.65 |

- Both wings with their root parts weigh 93.96 g.
- The half-wing CG is at (211.3, 52.6, 2.3) mm in the wing frame.
- Flap inertia about the pivot is 3.19e-3 kg·m² per wing.

## 3. Coupons first, then the gates

Print and test the coupons before any panel. Files, cards and fabric templates are in `out/coupons/` (`TEST_CARDS.pdf`, 10 pages). Total print time is about 86 min, plus the time you spend at the pauses.

| Coupon | Checks | Pass |
|---|---|---|
| C1 channels | rod drop-in at pause 2, roof bridging, bond windows open | card C1 |
| C2 peel, on **both** candidate fabrics | TPU-on-fabric bond | ≥ 0.4 N/mm per fabric lot (target 0.5) |
| C3 boss/bore 4 and 6 mm | saddle snap fit; CA torque on the 4 mm tube | ≤ 5 N push; 0.22 N·m with no slip |
| C4 LE wrap 4 and 6 mm | flap length, seal, durability | card C4 |
| C5a/b collars + peg pads | clamp ladder 0 / 0.03 / 0.075, peg stack, hot-needle piercing | card C5 |
| **C6 G1 root, 6/4 and 4/2.5** | rod root bonded through the window | **10 g at 100 mm aft of Y0 deflects ≤ 7.0 mm** (model 5.58 / 5.76 mm) |
| C7 bench (no print) | tube E, rod strength, scarf fatigue, wrap creep, dowel fit | card C7 |

**Gates. Do not fly until all three pass.**

- **G1, root stiffness.**
  - Both C6 coupons must pass.
  - On every built wing, hang 10 g 100 mm aft of Y0 (Y0 = 3.5 mm behind the spar axis) on veins v84 (P1) and v370 (P3). Each must deflect ≤ 7.0 mm.
  - A dry (unbonded) window gives 7.0 mm on the 6/4 and a free hinge on the 4/2.5, so the test catches it.
- **G2, thrust.** Use the test stand (`improve/10_stand`, released with the vehicle). Measure net thrust at 6, 8, 10 and 12 m/s at ±20° and ±30° stroke. It must be ≥ 1.2 × drag at the chosen first-flight speed. The model's thrust depends on the leading-edge-suction estimate, and the unsteady correction is ×0.75 to 0.95. Measure before committing to an operating point.
- **G3, membrane and fatigue.** C2 must pass for the fabric lot in use. Then run the wing on the drive for 20 000 flap cycles: no delamination, no rod or bond-window crack, no crack at the scarf.

## 4. Bill of materials, one bird (two wings)

| Item | Qty | Notes |
|---|---|---|
| Pultruded carbon tube 6 x 4 mm | 2 pcs ≥ 302 mm (one 1 m tube) | **Pultruded only**, not roll-wrapped. ID ≥ 4.05 (the 4/2.5 must slide in; never sand the 4 mm tube). Lot test: C7. |
| Pultruded carbon tube 4 x 2.5 mm | 2 pcs ≥ 282 mm (one 1 m tube) | Lot test: C7 (200 g at mid-span of 300 mm deflects ≤ 1.04 mm). |
| uxcell solid carbon rod 1.0 x 305 mm | 32 bars | 15 per wing plus 2 spare (section 8). |
| Bambu TPU 95A HF | 1 kg spool | About 34 g of panels for 2 wings, plus coupons and waste. Dry 6-8 h at 55-65 °C. |
| Bambu PA6-CF | 1 spool | Root fitting and rib: 17.8 g for 2 wings. Dry 12 h at 80 °C and store sealed. Hardened nozzle. |
| PETG-CF | small amount | Collars and tip plug (about 2 g). |
| Icarex PC31 (37 g/m², ≤ 0.10 mm thick) | 1 m x 1.5 m | 0.25 m² for 2 wings including the wrap flaps, plus coupons. Budget alternative: Polymax 42-Z (not a Porus lot); C2 decides. |
| Hardened steel dowel pin, 3 mm h6 (about 60 HRC) | 2 + 2 spare | Flap pivot through the fitting knuckle (bore 3.2). Length set by the body clevis (vehicle). |
| Pushrod end bearing MR52ZZ (2 x 5 x 2.5) or a bronze/PTFE bushing | 2 + spare | In the vehicle's pushrod end at the fitting eye (2.0 mm hole, hardened 2 mm pin). 20 #5 / 14. |
| Pivot bushing (vehicle clevis side), bronze or PTFE-lined, 3 mm bore | 4 | Clevis side only. The fitting knuckle wall is too thin to bush (1.6 mm). |
| Low-viscosity laminating epoxy (≥ 30 min pot life) | 50 g | Bond windows (19 per wing), wicked. |
| Structural epoxy (e.g. Araldite 2011 / JB Weld) | 20 g | Spar overlap, socket, scarf fillet. |
| CA: thin, gel, flexible (e.g. Loctite 4902) | 1 each | Saddle bosses (gel), collars, optional flexible drop at the rod channel. |
| 3M 77 spray, Fabri-Tac, IPA | 1 each | Fabric base mist, LE-wrap bond land, wipe. |
| Kevlar thread 0.2 mm | optional | G1 fallback lash only. |
| Dyneema 0.3 mm line | optional | TE leech line if the TE flutters (20 #8); bond it along the TE rim top. |
| Maxeon C60 tiles 1/16 (31.25 mm) | optional, 8 per P1 | The P1 frame is sized for them (X 45-175, Y 10-80). Cells are not part of rev D. |

## 5. Spar (step 1-3)

1. **Cut.**
   - 6/4 to **302.0 mm**, which spans X 8 to 310.
   - 4/2.5 to **282.0 mm**, which spans X 270 to 552.
   - Check the fit: the 4/2.5 slides into the 6/4 by hand. If it does not, reject the 6/4. Never sand the 4/2.5.
2. **Scarf the 6/4 end.** Sand the OD from 6.0 at 15 mm from the end down to 4.4 at the end (a 0.2 mm wall). Use a sanding block and a V-jig, and check with calipers every 5 mm: 6.0, 5.47, 4.93, 4.4. No boss sits on X 295 to 310; the last P2 boss ends at X 284.4.
3. **Bond the overlap.** Structural epoxy over the 40 mm overlap; the 4/2.5 end goes to X 270 inside the 6/4. **Leave a small fillet** at the scarf end (X 310). Do not wipe it; the C.3 note that said to wipe it was wrong (14). Keep the assembly straight in a V-block and cure 24 h.
4. **Mark the stations** with a fine pen. Mark the 6/4 at the socket start X 8 and the rib X 40. Mark the collars at X 177.5, 315.0 and 447.5. Mark the spar end X 552.0. The panels locate themselves on the collars and the tip plug.

## 6. Root parts (step 4-5)

5. **Print.** Print the root fitting and root rib in PA6-CF, the collars and tip plug in PETG-CF (`PRINT_GUIDE.md` part B).
   - Chase the socket and rib bore with a 6.1 mm drill by hand.
   - Ream the pivot to 3.0 H7 if the dowel does not slide in by hand. Never press the dowel; it splits the knuckle.
6. **Fit the spar.** Slide the root rib onto the 6/4 to X 40 (inboard face at X 40). Epoxy the 6/4 into the fitting socket, X 8 to 40, against the socket floor. The rib is CA'd to the spar after P1 is in its slot (step 9).

## 7. Panels on the spar (step 6-13)

7. **Print the panels** (`PRINT_GUIDE.md` part A). For each wing, print the files with its own suffix (`_R` or `_L`). Each panel shows its tag on the top surface near the root, e.g. "P2 L". Every panel must leave the printer with:
   - its rods captured;
   - every bond window open, with the rod root visible from above;
   - the LE wrap flap **untrimmed**.
8. **Pierce the peg holes.** Pierce each collar-peg hole (2 per joint per panel) from the top with a hot needle of ≤ 1.2 mm. The fabric spans the holes (18).
9. **Lay the panels from the tip inward: P4, P3, P2, P1.** The outboard panel's overlap pad goes under the inboard panel's pad at every joint.
   - Snap collar 1 at X 177.5, collar 2 at X 315.0 and collar 3 at X 447.5 onto the spar. The tab goes under the joint, aft.
   - Press each panel's saddle bosses down over the spar from above; they snap on.
   - At each joint, push the outboard panel's pad down over both collar pegs first, then the inboard panel's pad. The peg barbs click over the top pad.
   - Slide P1 inboard so its root band enters the rib slot; the ridge clicks into the relief. Then CA the rib to the 6/4.
10. **Fit the tip plug.** Push it into the 4/2.5 end until its 5.0 mm shoulder seats on the P4 tip-boss face (0.2 mm gap). Put a drop of CA on the shank.
11. **Washout (D4, optional; decided by the operating point).** The default is no washout: lay the wing top up, bed face down, on a flat board.
    - For washout, raise the TE end of each rod by the shim height below and hold it there through steps 12 and 13.
    - The values give a linear washout from collar 1 (X 177.5, 0°) to the tip (X 590, full value). Each value is the rod's TE-end Y times the tangent of the local washout at its root.
    - Left and right wings must agree within 1°, i.e. within 1 mm of shim on P4.

   | Rod (root X) | v194 | v216 | v238 | v260 | v282 | v326 | v370 | v414 | v458 | g1 480 | g2 503 | g3 525 | lead 547 |
   |---|---|---|---|---|---|---|---|---|---|---|---|---|---|
   | shim mm, 5° | 0.7 | 1.6 | 2.5 | 3.3 | 4.1 | 5.5 | 6.6 | 7.5 | 8.0 | 7.6 | 6.3 | 4.7 | 2.4 |
   | shim mm, 10° | 1.4 | 3.2 | 5.0 | 6.7 | 8.2 | 11.0 | 13.3 | 15.0 | 16.0 | 15.2 | 12.8 | 9.5 | 4.9 |

   P1 rods (v18 to v172) need no shim.
12. **Bond the bosses and the windows.**
    - Put a bead of gel CA along both lips of every saddle boss. On the 4/2.5, if C3's torque row failed, use flexible epoxy instead.
    - Then, with a syringe and a 20 G blunt needle, **wick laminating epoxy into each bond window** from its open aft port (just behind the spar). Keep going until it shows at the front of the slot: 19 windows per wing (P1 6, P2 5, P3 3, P4 5). Wipe off the excess; nothing may sit on the fabric of the LE wrap flap.
    - Cure 24 h at room temperature. Warming to 35 °C helps wicking.
    - If G1 fails later: re-wick, or add a 3-turn Kevlar lash round rod and spar at the port.
13. **LE wrap.** After the cure, wrap each flap tongue forward under the spar, round the leading edge, over the top and back down onto the LE strip. The bond land is 6 mm: the strip top plus fabric-on-fabric aft of it, glued with Fabri-Tac or 3M 77, with a CA tack at the tongue ends.
    - The notches pass every boss and collar.
    - Loop lengths: 21.6 mm on the 6/4 (flap 27.6) and 16.4 mm on the 4/2.5 (flap 22.4).
    - The swept outer LE of P4 beyond the spar end has no flap. Trim its fabric 1 mm outside the rim.
14. **Final checks.**
    - Weigh the half-wing without the root parts: 38.1 g ± 1.5.
    - Run the on-wing G1 check on v84 and v370 (section 3).
    - Check that the collars do not turn on the spar and that the panels' shingle joints lie flat.

**Optional after the wing is complete:** a Dyneema leech line on the TE rim (only if the TE flutters), solar cells in the P1 frame.

**Mounting (vehicle integration).** Fit the dowel pivot through the knuckle (X 0, Z 4.4) and the pushrod at the eye (X −16, Z 4.4).
- **Root incidence** is the angle between the root chord (the P1 bed-face plane) and the fuselage datum. It is set by the body clevis, which belongs to the vehicle. The C.3 values (14° at 6 m/s, 6° at 12 m/s) are superseded by the vehicle's rev D operating-point re-sweep (D6).
- **The root fitting is sized for a ±20° stroke** at gust load (04). Re-check it before running ±25° or ±30°.

## 8. Rods: cut plan (15 bars per wing, 30 per bird, buy 32)

uxcell 1.0 x 305 mm, 1.0 mm kerf, cut lengths are channel length minus 0.5 mm, ± 0.3 mm. Label each rod with its vein. Both wings use the same list. Measure the bars first. Bars 14 and 15 leave only 5.4 and 4.8 mm, so use the longest bars for them.

| Bar | Pieces (cut mm) | Offcut |
|---|---|---|
| 1 | P1-v62 214.0 | 90.0 |
| 2 | P1-v84 213.3 | 90.7 |
| 3 | P1-v106 212.5 | 91.5 |
| 4 | P1-v128 211.5 | 92.5 |
| 5 | P1-v150 209.5 | 94.5 |
| 6 | P1-v172 207.6 | 96.4 |
| 7 | P2-v194 205.7 | 98.3 |
| 8 | P2-v216 202.3 | 101.7 |
| 9 | P2-v238 199.0 | 105.0 |
| 10 | P2-v260 195.6 + P4-lead 43.8 | 63.6 |
| 11 | P1-v40 191.8 + P4-g3 76.6 | 34.6 |
| 12 | P2-v282 190.5 + P4-g2 102.7 | 9.8 |
| 13 | P3-v326 184.0 + P1-v18 106.9 | 12.1 |
| 14 | P3-v370 171.1 + P4-g1 126.5 | 5.4 |
| 15 | P3-v414 157.3 + P4-v458 140.9 | 4.8 |

## 9. Left and right

- **Print files.** `out/print/Pn_R.stl` and `Pn_L.stl` are true mirror images, with a raised tag ("Pn R" or "Pn L") readable from the top. The Bambu projects are `out/3mf/Pn_{R,L}_P1S_TPU95A_2pause_revD.3mf`.
- **Fabric templates.** In `out/fabric_templates.pdf` (A4) and `_letter.pdf`, the first half is the RIGHT set (root on the left of the page). The second half is the LEFT set (red titles, root on the right, pink watermark). Do not flip templates over.
- **Matching parts.** Rods, collars, tip plug and dowel are the same for both wings. The root fitting and rib have `_L` files; use them.

## 10. Validation (rev D pipeline, `run_revD_pipeline.sh`)

- **Panels.**
  - All four are watertight single solids.
  - Footprints are ≤ 196 x 216 mm (limit 240), and every fabric sheet fits the 256 mm bed (P1 uses 246 mm).
  - The channel floor is solid, the channels are open below pause 2 and the roof is closed above it everywhere except the declared bond windows. All 19 windows are open (`parts/revC_panels.json`).
  - Interferences: zero spar or rod clashes on any printed part. The only collar-to-spar contact is the clamp interference, and the pegs go through the pad holes. The P1/P3 and P2/P4 overlap is empty. Shingle joints have nothing above the 0.8 rim height. The tip plug does not touch P4.
  - All bore axes are within 0.16 mm of the spar axis.
- **Bosses.**
  - Collar gaps are clear.
  - The last P2 boss ends at X 284.4, before the scarf at 295.
  - The P4 tip boss ends at 551.8, so the spar end at 552.0 leaves a 0.2 mm stop gap.
- **Print files.** The L files are watertight with the correct volume. The 3MFs validate (`out/3mf/validation.json`):
  - pauses snap to layers 3 and 9, stopping after Z 0.4 and 1.6;
  - 240 °C after pause 1, 228 °C from Z 1.0;
  - every custom pause is net-zero in Z and E.
- **Simulator.** `sim/validate.py` passes. The v1 path is bit-identical to the rev C port (1e-15), and the rev D page derivation matches `analysis/revD_twist.py` to 1e-4.

## 11. Pipeline

Run `bash run_revD_pipeline.sh`. It runs:
1. the panel generators (`parts/gen_P1..P4.py`, P4 = gull tip) and `gen_hardware.py`;
2. `check_revC_panels.py`, `rod_cut_plan.py`, `le_wrap_section.py`;
3. `analysis/revD_twist.py`;
4. `assemble_revB.py` (writes `out/validation_revD.json`, the print files and the L/R tags);
5. `render_revB.py` and `make_print_prep.py` (R and L templates);
6. `sim/build.py` and `sim/validate.py`;
7. `analysis/revD/wing_mass_props.py`, which writes `out/revD_wing_interface.json`;
8. the coupons (`coupons/gen_coupons.py`, `make_templates.py`, `make_cards.py`).

The 3MFs are built separately: `python3 print3mf/make_3mf.py /tmp/bs/repo`, then `validate_3mf.py`. Without the BambuStudio checkout, `make_3mf.py` falls back to the saved resolved settings.
