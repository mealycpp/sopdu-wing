# SOPDU rev D: vehicle integration summary (wing + drive + body + V-tail)

**Bottom line.**
- **AUW 338 g** (target ≤ 340) with a 3S 450 pack and no GPS.
- **CG 25.0 mm aft of the spar with no ballast.** The allowed band is 19.3–30.8 mm.
- **Static margin 18.6 % nominal / 13.4 % pessimistic at 11 m/s**, and 13.5 / 8.1 % at 7 m/s.
- **Drive 89.7 g** (07: 138 g).
- Recommended operating points (`OPERATING_POINT.md`), all on the ±20° throw at 4.0 Hz with 10° washout:
  - **first flight 10 m/s**, root incidence 11°: (T+LES)/D 1.35, L/W 1.16.
  - **cruise 11 m/s**, root incidence 10°: (T+LES)/D 1.21, L/W 1.22, 11.8 min on 3S 450.
  - **Both depend on leading-edge suction (LES)**: normal-force thrust is ≤ 0.

Frames: the BODY frame is x aft of the spar/pivot line, y right, z up from the pivot height. Same as 08.

The drive is pitched nose-up by the wing incidence **i_w = 9°**. The pivots sit at ±40.09 mm (drive geometry), and the pivot axis is the wing root chord line.

## 1. Mass and CG (real parts; `mass_cg_table.csv`, `mass_cg_3S450_gps0.json`)

| group | item | g | x mm | z mm | basis |
|---|---|---|---|---|---|
| wing ×2 | half-wing 38.09 + PA6-CF root fitting 5.19 + rib 3.70 (rev D interface 23:59) | 2 × 46.98 | 52 | −10 | out/revD_wing_interface.json, wing CG (211.3, 52.6, 2.3) in the wing frame |
| drive | gearbox + motor + bearings/pins (ESC listed below) | 86.67 | −16 | −47 | STL volumes + hardware list (`drive/mass_revD.json`) |
| drive | ESC 12 A BLHeli_S (on the neck shelf) | 3.00 | −115 | −17 | 17_power source |
| body | chassis (PETG-CF 0.42 lattice) | 25.05 | −42 | −36 | STL |
| body | canopy / head / tail cone (PETG) | 3.71 / 2.55 / 3.52 | | | STL |
| body | drive-mount frames i09, front and aft (PETG-CF) | 2.84 + 2.75 | | | STL |
| body | Oralight film 0.057 m² + mount bonding | 2.44 + 1.00 | | | 43 g/m² |
| tail | 09 V-fan (TPU halves, ripstop, rods, hinge tubes, hub, horns, glue) | 26.15 | 443–515 | +6 | 09 tail_masses.json |
| tail | boom 6/4 pultruded, 424 mm (socket x 28 → hub 452) | 10.34 | 240 | −12 | computed |
| tail | pushrods 2 × 1.0 CF × 540 | 1.61 | 190 | −12 | computed |
| avionics | 2 × ES9051 (servo deck) / Matek F411-WSE (neck shelf) / ELRS EP2 | 8.6 / 8.5 / 1.0 | −75 / −135 / −120 | | 09 / 17 vendor |
| power | XT30 + leads | 5.50 | −100 | −40 | 17 |
| solar | P1 harness (cells optional, D8) | 1.00 | −20 | −30 | estimate |
| misc | Dual Lock, ties, glue, strap | 3.00 | −60 | −50 | 17 estimate |
| power | **LiPo 3S 450 (Tattu long, 45 g)**, on the neck tray at **x −132** | 45.00 | −132 | −37 | solved for CG 25; tray range x −150…−124 moves the CG 22.6…26.1 |
| **total** | | **338.2** | **CG 25.0** | **−27.5** | Iyy ≈ 0.0081 kg m² (point masses) |

| group | wing | drive | body | tail | avionics | power | solar | misc |
|---|---|---|---|---|---|---|---|---|
| g | 94.0 | 89.7 | 43.9 | 38.1 | 18.1 | 50.5 | 1.0 | 3.0 |

**Options.**
- **GPS (M10Q-5883, 7.5 g).** AUW 345.7 g. Fit it on the canopy (x ≈ −10) for sky view and CG; in the head the CG moves to 21 mm.
- **2S 650.** AUW 336.2 g with the pack at x −140, but the drive tops out at 3.6 Hz on 2S (see §5).
- **Feathering option.** About +10 g (06), at x ≈ 0–20, so the CG moves about −0.5 mm.
- **Solar cells (16).** P1 tiles + MPPT, about +12–15 g.

**No ballast is needed.** The CG comes from three choices: the battery goes forward in a deepened neck/crop (tray x −166…−88, the pack may overhang into the head to x −186); the FC, RX and ESC sit on a shelf above the pack; the servos sit on the deck just ahead of the drive.

## 2. Drive (vehicle/drive, from 07; pivots ±40.09, phase-locked twin cranks kept)

**Mass 89.7 g** (printed PAHT-CF 48.7 + hardware 41.0). 07 was 138 g. Changes:

- **Gears**, re-sized to the rev D loads (25.4 g, was 35.7). Faces 12 → 10 on the c2-pinion/A and c1-pinion/c2 meshes. Final B face 6, c1 big face 5. 6-spoke webs 2.0–2.4 thick, rims 1.6 under the root, hub r 11.6 with 3 pockets, c2 bore relief.
- **Plates** 2.0 → 1.6 mm with larger truss pockets and 10 mm pivot bosses (14.8 g, was 23.3).
- **Crank webs** 3.0 thick with pockets. **Pushrods** 8 wide with a 2.5 slot (2.2 g each, was 3.1).
- **Motor plate** is now a 3-arm spider. Printed standoffs replaced by 4/2 CF tubes.
- **ESC** Skywalker 15 g → 12 A BLHeli_S 3 g (17's source; the ±30 peak is 8.1 A).
- **Pins and stubs.** Crank pins and stubs are 7075. Pivot pins are 3 × 26 hardened (boss to boss, was 3 × 42). The compound-2 bearings become PTFE/bronze bushings (525 rpm).
- **Scope.** XT30 and battery lead (~2 g) are counted in the power group.
- **Motor** AS2303 KV1500 is unchanged.
- **Not done: 2-stage + smaller motor.** The 50 mm A–B centre distance (fixed by ±40.09 pivots) caps a 2-stage train near 33:1. That needs a KV ≤ 1000 motor on 3S, and none was qualified without vendor data. The RS1306 class (10 g) would need about 86:1 and has no thermal margin in a closed body.

**Crank throws ±20/25/30 = 5.47/6.76/8.00 mm.** Pin holes sit at 90/210/330° on gear A, mirrored on gear B.

**Checks** (`drive/loads.json`; model v2 hinge moments at the rev D points; Lewis fatigue allowable 0.35 UTS PAHT-CF; static 0.5 UTS):
- **Gear fatigue SF**: 2.45 at first flight, 2.21 at cruise, 2.13 at ±25/3 Hz, 1.62 at ±25/3.5 Hz/12 m/s, 2.17 at feathering. ±30 excursion (11 m/s, 4 Hz): static SF 1.78 (fatigue 1.24, short excursions only).
- **Pushrod**: 121–138 N sustained, 173 N at ±30. Buckling SF 2.6–3.7. 684 L10 ≥ 3500 h.
- **Pivots**: boss 5–7.5 MPa; 3 mm hardened pin bending 72–103 MPa.
- **Motor** (3S, 47.6:1): reaches 4.0–4.5 Hz at duty 0.73–0.83. 2S saturates at 3.6 Hz.
- **Crank speed ripple** is 14–15 % at first flight and cruise, 22–27 % at ±25/30. **No flywheel**: 07's 30 g flywheel would buy 10 % ripple for 9 % of AUW. The stand's crank encoder measures the real waveform.
- **Clash (`drive/clash_report.json`): 0 mm³** at strokes 20/25/30 over a full crank turn, drive self-interference including the root fittings.

**Feathering interface (06 option).**
- Aft crank stubs 4 × 18 with a D-flat, extending 8 mm past the aft plate, carry the 06 eccentric (bore 4.0, not 3.0).
- The aft mount frames clear r 13 around both crank centres.
- The horn ball has to sit on the flap axis **aft of the aft plate, at wing Y ≈ +24 (RB 24, not 15)**. Eccentric radii scale to about 5.3/6.9/8.5 mm for 15/20/25°.
- **Not regenerated here**: the 06 horn/yoke for RB 24, the 06 linkage_kin re-run, and the canopy slot extension aft (u up to +28 mm). The model rows use θ0 15°, ψ 90.

## 3. Body (vehicle/body/gen_body_d.py; 08 primitives, new shape around the rev D drive)

**Shape and print.** 117 mm wide × 131 mm deep at the shoulder; nose x −215, tail cone end x 190; boom exits at z −12. Five printed shells, every one ≤ 240 mm and printed upright like 08, totalling 34.8 g (chassis 25.1, canopy 3.7, head 2.6, tail cone 3.5) + film 2.4 g.

**Drive bay.** The bay is open above z −25 between x −58 and 30. The drive drops in from the top, and the canopy covers it with the wing-fitting slots: pin frame |u| ≤ 6.8, |w| ≤ 16.5.

**Incidence "clevis".** Two PETG-CF U-cradle frames, `drive_mount_front/aft_iNN`, 2.8 g each. They take three frame bolts each just outside the drive plates and carry the wing incidence. Bond them to the chassis lattice.
- Printed for **i_w 7, 9 (recommended) and 11°**.
- i_w 9 puts the body at +2° at first flight and +1° at cruise.

**Layout.**
- Neck battery tray, x −166…−88 at z −46, with strap slots.
- Avionics shelf above it, x −152…−104 at z −22.
- Servo deck, x −86…−58 at z −56.
- Boom socket, x 26–60.

**Clash (`clash_vehicle.json`).** Drive, pushrods and root fittings over a full crank turn at ±20/25/30, against all shells and mounts: **0 mm³**.

**Drag.** Frontal area 0.0136 m², 2.3× the 08 body: the ±40 pivots and the 104 mm-deep gearbox set it. This is the main reason thrust margins are lower than in rev C.

**P1 solar path.** The P1 frame harness runs along the spar to the root, through the canopy fitting slot with a flex loop at the pivot (16 risk: hinge wire fatigue), to an MPPT on the shelf. Cells are optional per D8.

## 4. Tail (09 adopted as is; vehicle/tail/np_revD.py)

**V-fan unchanged.** 35° dihedral, 0.0522 m², apex x 0.40 m, ES9051 servos.

**Changes:**
- The **boom runs from the chassis socket (x 28) to the hub**: 424 mm, +3.5 g vs 09's 280 mm.
- **Servos move forward** to the servo deck, x −75. That needs 540 mm 1.0 CF pushrods: **add 3 guide tubes along the boom**.

**Neutral point and CG band, re-computed.** Real AUW 338 g, i_w 9°, and the rev D fuselage in the Munk term (W 0.117, L 0.40, Kf 0.025).
- The wide body moves the NP about 13 mm forward of 09's.
- NP nominal 61.8 / 60.1 / 57.4 / 50.5 mm at 12 / 11 / 10 / 7 m/s; pessimistic 51.3 / 50.3 / 47.5 / 40.3.
- **CG band 19.3–30.8 mm.** CG 25.0 gives **SM 19.5 % (pessimistic 14.4) at 12 m/s, 18.6/13.4 at 11, 17.2/11.9 at 10, 13.5/8.1 at 7 m/s**.
- Vh_eff 0.38, Vv_eff 0.028 (unchanged; red-team asked for 0.4–0.6 / 0.04).

**Tail neutral trim** at i_w 9 is about +1.6° at 11 m/s (09 model with v1 polars and no washout; 09 had −2.3° at i_w 4). Zero it on the stand with the measured Cm0.

## 5. Battery and endurance (`endurance.json`; 07 motor model, +1.2 W avionics, 80 % of pack)

| | first flight | cruise | ±25/3 Hz | ±25/12 m/s | ±30 excursion |
|---|---|---|---|---|---|
| 3S 450 (45 g), battery W | 17.0 | 19.1 | 15.9 | 24.6 | 34.3 |
| 3S 450 endurance | 13.2 min | 11.8 min | 14.0 min | 9.3 min | 6.8 min |
| 2S 650 (43 g) | cannot reach 4 Hz (3.6 Hz max) | no | 13.5 min | no | no |

**Build with 3S 450.** 2S needs about a 36:1 gearbox.

## 6. Test stand (vehicle/stand; copy of improve/10_stand)

**Parameters.** YP 22 → **40.085**; ARM 16 is unchanged. Crank throws are now **±20/25/30** (r 5.47/6.76/8.00).

**Changes:**
- Hinge rails extended to ±49 as cantilevers off the original posts.
- Pushrods now run inclined from the crank balls (y ±6) to the horn eyes (y ±24.1). Their swept envelope is cut through the lug, drop and posts.

**`check_stand.py` re-run** (`vehicle/stand/stand_check.json`): **every interference is 0 mm³.**
- Covered: wing vs frame/motor at ±32°, left vs right wing, pushrods vs frame, disk vs frame, frame vs cradle at incidence −4…16°, the load-cell chain.
- Kinematics ±20.0 / ±25.0 / ±30.0° with a 2nd harmonic of 1.5–2.1 %.

**Open:** the 18 mm lateral pushrod offset is not in the stand's own kinematic formula (effect < 1 % on stroke). The goBILDA/encoder parts are unchanged.

## 7. Files

| what | where |
|---|---|
| print-ready STLs (P1S bed, centred, Z0) + report | `vehicle/stl/print/{drive,body,stand}/*.stl`, `vehicle/stl/print_report.json` (all fit 256; all watertight) |
| model-frame STLs | `vehicle/drive/stl/`, `vehicle/body/stl/`, `vehicle/stand/stl/` |
| full-bird preview mesh (body frame) | `vehicle/stl/bird_assembly_preview_body_frame.stl` |
| renders | `vehicle/render/bird_iso.png`, `bird_top.png`, `bird_side.png`, `bird_front_strokes.png`, `bird_cutaway.png`, `operating_map.png`; `vehicle/drive/drive_views.png`, `drive_iso.png` |
| generators / checks | `vehicle/drive/scripts/` (design, cad, cad_gears, loads, motor, mass_revD, assemble), `vehicle/body/gen_body_d.py`, `place.py`, `vehicle/scripts/{mass_cg,clash_vehicle,print_prep,render_bird}.py`, `vehicle/tail/np_revD.py`, `vehicle/stand/code/` |
| sweep | `vehicle/sim/{vcommon,vsweep,points}.js`, `analyze.py`, `final_ops.py`, `vsweep_raw.json`, `final_ops.json`; appended section in `sim/SWEEP.md` |

## 8. Open issues (honest)

1. **Thrust is LES-dependent at every point.** Under the unsteady factors, cruise sits at 0.91–1.15 × drag. **G2 thrust rig before any flight.** Backup: 4.5 Hz (1.41×) or the ±25 throw.
2. **Root fitting is sized for ±20 only.** ±25/30 operation needs the 04 re-check (`revD_wing_interface.json` stroke_limit_deg 20).
3. **The gull-tip strips separate in v2 at every point.** The X ≥ 400 stall metric is not meaningful for rev D. The swept LE probably holds a LEV, but no model here has one.
4. **AUW margin is 1.8 g; drive margin 0.3 g.** Several hardware masses are estimates: 684ZZ, ESC with leads, the 3S 450 at 45 g. **Weigh the parts before printing the second set.**
5. **The body drag guess is Cd 0.25 on 0.0136 m².** The body is 2.3× the 08 frontal area. A ±0.1 change in Cd moves cruise thrust margin by about ±7 %.
6. **Feathering hardware is not regenerated for the rev D drive**: horn RB 24, canopy slot extension aft, linkage re-run. 06 is still a bench option.
7. **Bonded mounts.** The incidence frames bond to a 0.42 mm lattice. Do a pull test (drive mass × 10 g) before flight; screws through the skin are drilled at assembly.
8. **540 mm tail pushrods** need guides. **Servo-deck access** is from below (belly windows); the film needs a zip opening.
9. **Tail trim and body pitch numbers** come from 09's v1 polars (no washout). Re-trim on the stand once Cm0 is measured.
10. **Stall-free flight is not available** to the passive wing at any thrust-feasible point in v2. Feathering (θ0 15°) gets to 3–6 % sepA, but it is not flight-cleared.
