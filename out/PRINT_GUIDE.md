# SOPDU half-wing: print guide (rev D)

This guide covers a Bambu Lab P1S (or X1C) with a 0.4 nozzle, a 256 x 256 mm bed and Bambu Studio 02.08. Every number comes from `wingspec.py` (REV D block). The build steps are in `BUILD_NOTES.md`.

**Print the coupons first** (`out/coupons/`, cards in `TEST_CARDS.pdf`). Print a panel only after C1, C2, C3, C4 and C6 pass for that panel's tube size.

## Files

| File | Material | Notes |
|---|---|---|
| `out/3mf/Pn_R_P1S_TPU95A_2pause_revD.3mf`, `Pn_L_...` | TPU 95A | Bambu Studio projects with the settings, both custom pauses and the 240/228 °C items already in. Open one and do the 3-step check below. |
| `out/print/P1_R.stl` … `P4_R.stl`, `P1_L.stl` … `P4_L.stl` | TPU 95A | The same panels as plain STLs, laid out and centred so the fabric sheet sits on the bed. Import as-is; never rotate or mirror. The `_L` files are true mirrors with their own "Pn L" tag. |
| `out/print/root_fitting_R/L.stl`, `root_rib_R/L.stl` | **PA6-CF** | Rev D root parts (04). |
| `out/print/collar_1/2/3_R/L.stl`, `spar_tip_plug_R/L.stl` | PETG-CF | Collar 1 fits the 6 mm tube, collars 2 and 3 the 4 mm tube. Do not mix them up. |
| `out/fabric_templates.pdf` (A4), `fabric_templates_letter.pdf` | | RIGHT set first, then the explicit LEFT set (red titles). Print at 100 % / Actual size and check the 100 mm bar. P1 and P2 span 2 sheets (A4) or 4 (Letter) with registration crosses. |
| `out/fabric_templates.svg` | | All 8 outlines at 1:1 mm (right row, left row) for a laser or Cricut. |
| `out/coupons/stl/*.stl`, `TEST_CARDS.pdf` | TPU / PETG-CF | Coupons C1-C6 plus the C7 bench card. |

Each template is drawn as the part sits on the bed, seen from the front of the printer: leading edge (spar) at the bottom, root on the left (RIGHT wing) or on the right (LEFT wing). The template lines are:
- **solid**: the cut line;
- **dashed**: the TPU footprint;
- **blue dash-dot**: the fold line at the front of the LE strip;
- **red dotted**: start of the 6 mm wrap bond land.

The comb of tongues in front of the fold line is the **LE wrap flap. Never trim it.** It is 27.6 mm deep on P1/P2 and 22.4 mm on P3/P4, notched at every boss and collar.

## A. TPU feather panels

### A.1 Using the 3MF (recommended)
Open `Pn_X_P1S_TPU95A_2pause_revD.3mf`. Then do the **3-step check**:
1. The Printer is P1S 0.4, the plate is Textured PEI and the filament is TPU 95A HF.
2. Slice. In Preview the layer slider shows three custom G-code marks:
   - **0.60**: pause 1 (fabric), stops after Z 0.4;
   - **1.00**: back to 228 °C;
   - **1.80**: pause 2 (rods), stops after Z 1.6.
3. Look at layers 8 and 9. Every channel shows as an open slot just below 1.6, and the roof closes over it at 1.8, **except over the bond windows**: a 1.2 mm slot over each boss that stays open up to the spar.

Two settings are judgement calls; confirm them once: no brim, and top shell thickness 0.

The 3MFs have not yet been opened in a real Bambu Studio (they were validated against its source code). If the 3-step check fails, use A.2.

### A.2 Settings, if you slice the STL yourself
1. **Filament.** Bambu TPU 95A HF from the **external spool**, not the AMS. Dry 6-8 h at 55-65 °C. Print with the **door open** (heat creep).
2. **Process.** Start from 0.20 mm Standard and set:
   - layer 0.20, first layer 0.20;
   - line width 0.45, Arachne;
   - 2 walls, 2/2 shells, top shell thickness 0, infill 100 %;
   - outer wall 30 mm/s, inner and infill 40, first layer 20, travel 150;
   - max volumetric speed 3.5 mm³/s;
   - retraction 0.8 mm at 25 mm/s, Z-hop 0.4, avoid crossing walls ON;
   - nozzle 228-230 °C, bed 40 °C on textured PEI (washed, no glue);
   - fan off for the first 3 layers, then 40-60 %;
   - no supports, no brim.
3. **Custom G-code** (Preview, right-click the slider handle, Add custom G-code). Paste the blocks from `out/3mf/build_manifest.json` (`custom_gcode_items`):
   - **at 0.60:** the custom pause (retract, lift 30 mm, park at X 60 Y 265 over the purge chute behind the bed, aux and part fans off, 170 °C standby, `M400 U1`, reheat to **240 °C**, prime and wipe, back down). This pause is followed by `M106 S0`.
   - **at 1.00:** `M104 S228`.
   - **at 1.80:** the same custom pause, reheating to 228 °C.

   A plain "Add Pause" at 0.60 and 1.80 also works, but you then lose the standby and 240 °C steps.

### A.3 Fabric (15)
4. **Measure the fabric** with calipers: it must be ≤ 0.10 mm thick, and the lot must have passed C2. Keep the **Z offset at 0**; do not compensate for the fabric.
5. **Cut** on the solid line of the template **for that wing (RIGHT or LEFT)**, including the notches in the front comb. Mark the LE and the root on the fabric.
6. **Glue sheet outside the printer.** Wipe the side that will face the print with IPA. If C2 says so, mist it **lightly** with 3M 77 from 30 cm, away from the printer, and let it flash off for about 30 s.

### A.4 Printing
7. Start the print. Layers 1-2 lay the 0.4 mm base of the veins, rims, LE strip and boss feet. **Pause 1** parks the head behind the bed, 30 mm up, at 170 °C.
8. **Lay the sheet.** Put the dashed line over the print, the **blue fold line on the front edge of the LE strip**, and each boss foot in its notch.
   - The flap tongues lie flat on the bed in front of the panel. Tape the outer 3-4 mm of each tongue with low-tack tape, at least 15 mm in front of the fold line, never on a boss foot.
   - Pull the fabric gently aft and outboard, then tape the 10 mm margin all round. It should be drum-flat with no tape inside the dashed line.
   - Keep the aux fan off; it is already off in the custom pause.
9. **Resume.** The first two layers over the fabric print at **240 °C, 20 mm/s, fan off**. Watch the first pass. If the nozzle drags the fabric, pause, re-tape and resume. The printer drops back to 228 °C at Z 1.0.
10. **Pause 2 (Z 1.6): rods.** Every channel is open from the top.
    - Lay each rod (cut list in BUILD_NOTES section 8) root end first into its slot inside the boss, then press it flat along its length.
    - Nothing may stand above the slot top: a 1.05 mm rod on 0.1 mm fabric tops out at Z 1.55, below the 1.8 roof layer.
    - **Keep the bond windows clean.** No glue goes in or on them; the epoxy goes in after assembly.
    - Optional (14): one small drop of flexible CA in the channel just aft of each window, wiped flush below the wall tops.
    - Resume.
11. **When the bed is cold**, peel the tape (slowly on the tongues), flex the plate off and trim the fabric 1 mm outside the rim at the root, TE and tip. On P4 also trim the swept outer LE. **Do not trim the LE flap**; fold it forward and keep it clean.
12. **Peg holes.** Pierce every collar-peg hole from the top with a hot needle ≤ 1.2 mm (18).
13. **Check before assembly.**
    - Every bond window is open, with the rod root visible.
    - Each saddle snaps onto a tube offcut.
    - The "Pn R" or "Pn L" tag matches the wing you are building.

## B. Rigid parts

14. **Nozzle.** Use a hardened-steel 0.4 nozzle and set the nozzle type in Bambu Studio.
15. **Root fitting and root rib in PA6-CF** (04, rev D).
    - Dry 12 h at 80 °C and print straight from the dryer.
    - Nozzle 280-290 °C, bed 100 °C with glue stick, door closed, fan 0-20 %.
    - Walls 4, top/bottom 5, **infill 100 %**, no supports.
    - Store the finished parts sealed (PA6 absorbs water; the wet strength margin is 0.83).
    - After printing: chase the socket and rib bore with a 6.1 mm drill by hand. Ream the pivot 3.0 H7 if the hardened dowel does not slide in by hand.
16. **Collars and tip plug in PETG-CF.**
    - Nozzle 250-260 °C, bed 70 °C, walls 4, 100 %.
    - Collars stand on their inboard face with the pegs horizontal.
    - The tip plug stands on its 3 mm flat; print 3-4 together with a 3 mm brim.
    - The collar clamp is 0.03 mm (bore 5.94 / 3.94). Confirm it with C5a first.

## Troubleshooting

- **Fabric lifts from the veins:** re-run C2. Use the 240 °C first layer (default here) and the light 3M 77 mist, or try the other fabric (C7).
- **Rod won't seat at pause 2:** run it once along the slot with light pressure, or trim 0.5 mm. Never widen the slot with heat.
- **Roof sags:** fan 60 % and bridge speed 20 mm/s for the 2 roof layers.
- **Strings across a bond window:** pick them out with a needle before the epoxy step.
- **Saddle too tight on the tube:** see C3. The bore offset is wingspec `sleeve_bore()`: tube + 0.25.
