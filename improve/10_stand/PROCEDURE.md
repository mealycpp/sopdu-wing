# SOPDU stand: build, calibration and test procedure

Frame: x forward (thrust +), y span (right wing +y), z up. Origin on the crank axis. Run IDs refer to `test_matrix.csv`.

## 1. Print and build (about 1.5 days)
1. **Print** `stl/*.stl` in PETG-CF at 100 % infill, 0.2 mm layers, 5 walls. Part masses at 100 %: hinge_frame 105 g, cradle_saddle 132 g, mast_cap 59 g, bracket_lift_thrust 28 g, crank_disk 8 g, and 2 × dummy_mass_clamp 6.6 g. Suggested orientations:
   - hinge_frame: right-lug face (+y) down, tree supports under the ring.
   - cradle_saddle: deck down.
   - mast_cap: socket up.
   - bracket: plate down.
   - crank_disk: flat.

   Chase the 2.95 mm hinge-pin bores to a light press fit on 3 mm dowels. Tap the M3 holes (2.5 mm pilot): crank pins, overload stops and hinge-clamp. Tap the M4 holes (3.3 mm): incidence lock. Tap M5 (4.2 mm): trunnion.
2. **Balance stack.** Work from the bottom up:
   - 2020 mast: 300 mm on the bench. On the car, use 500 mm plus two 45° braces.
   - mast_cap: center M5 plus side M5s into T-nuts.
   - Lift cell (TAL220 10 kg). Fixed end on the cap pad at x +30..+45, arrow pointing the way the datasheet says, bolts through the slot.
   - Bracket on the lift cell's free end (x −35..−20).
   - Thrust cell (TAL220B 5 kg), vertical: lower end on the bracket's −x pad, upper end on the cradle's +x pad.

   Only the 15 mm end pads may touch each cell. Slide a 0.2 mm feeler through every gap to check.
3. **Flapping module.**
   - Clamp the gearbox (goBILDA 5203 19.2:1) in the hinge-frame ring with the shaft face at y ≈ −14.
   - Put the Sonic hub on the shaft, then the crank disk.
   - Glue the 6 × 2 mm magnet into the disk pocket and the hall sensor on the tab, with a 1.5 mm gap.
   - Fit the M3 ball stud in the **r 5.47 hole (±20°)**.
   - Make up the M2 pushrods to 85.0 mm center-to-center.
   - Fit the root fittings into the clevises (10.4 mm gap, no shims) with the 3 mm dowels.
   - Fit the pushrods to the horns (2.0 mm hole, M2).
4. **Mount the module.**
   - Put the journal ring into the cradle's left split ring.
   - Fit the M5 trunnion through the right cheek into the lug.
   - Fit the M4 incidence lock through the arc slot.
   - Set the incidence with a digital angle gauge on the root rib or spar line: 6.0° nose-up. Tighten both clamps.
5. **Overload stops.**
   - Lift (down): M3 set screw up through the mast cap at (−10, 16), into the bracket tab.
   - Thrust: two M3 set screws through the cradle prongs, against the bracket post.
   - Set every gap to **2× the deflection measured at the largest calibration load**. As a start, use 0.3 mm on the thrust axis and 0.5 mm on lift. Back them off and re-zero if any of them touch during a run: the analysis cannot see a stop that touches.
6. **Wiring** (pins are in the sketch header).
   - HX711 thrust: GP2/GP3. HX711 lift: GP4/GP5. Both RATE switches to **H (80 SPS)**.
   - Encoder: GP10/GP11, 3.3 V. Hall: GP12.
   - MD10C: PWM GP14, DIR GP15.
   - INA260 and pitot (through the BSS138 shifter): I2C on GP0/GP1.
   - 6S LiPo → 15 A fuse → INA260 (VIN+→VIN−) → MD10C. Use a battery, not a bench supply: the driver regenerates on the upstroke.
7. **Flash** `firmware/sopdu_stand_logger` with the Arduino-Pico core (earlephilhower, board "Raspberry Pi Pico"). Open a terminal at 921600 baud, send `Q`, and check that `INA=1` (and `pitot=1` when the pitot is fitted).

## 2. Bench checks (wings off unless stated)
1. **Direction and phase.**
   - `D 0`, `F 1`: the crank must turn the way that makes the wing tip rise while the crank pin is behind the axis. If it does not, use `D 1`.
   - Stop. Turn the crank by hand until the wing is at the **top of its stroke**. Note the encoder count after the last `X` row. The top offset is that count minus the index count.
   - Write the offset into `stand_config.json` as `top_offset_counts`, together with `rho` and `Kt`.
2. **Loop tuning.** Run `F 3.5` with the dummies fitted (M3). Raise `G kp kd ki` from the defaults (44 0.94 415) until the `ripple_pct` that analyze.py reports stops falling, or the motor starts to buzz. The target is ≤ 8 %. `code/drive_sim.py` predicts 10–17 % with the defaults at the cruise point; see REPORT.
3. **Tap test.** Tap the cradle in x and in z while logging. Take an FFT of the T and L rows. The first mode must be **≥ 25 Hz**: 3.5 Hz × 5 harmonics, with margin. A 300 mm 2020 mast gives about 38 Hz. A bare 500 mm mast gives about 18 Hz and must be braced.
4. **Kt check (optional).** Lock the crank with the pin and hang m on a 100 mm lever. Ramp the duty slowly and read the current at breakaway. Kt = m g 0.1 / (I − I0). The spec gives 0.259 N·m/A.

## 3. Calibration (half a day; repeat after any re-assembly)
Motor off, wings on, crank locked at mid-stroke. Log 10 s per load with `R cal_xxx` and list each file in `cal_points.csv` (`file,Fx_N,Fz_N`).
- **Fz:** hang 0, 100, 200 and 500 g from a hook on a string tied around both hinge pins (at the force center). Fz = −m g.
- **Fx:** run a thread from the same point horizontally over a low-friction pulley, with 100 and 300 g in each direction (fore and aft). Fx = ±m g. Check that the thread is level (±1°) with the angle gauge.
- Add 2 combined points: Fx and Fz together.
- `analyze.py` fits [Fx, Fz] = C·[rawT, rawL] + b. The fit must show RMS residual < 0.01 N and cross-talk < 5 %. If it does not, check that only the pads touch the cells.

## 4. Test sequence

**Bench, still air (about 1 h).** Run `Z0`, then:
- `D1–D5`: bare drive, pushrods off.
- `M1–M5`: dummies on. Each dummy is a 400 mm 6/4 tube in the root socket, with the clamp plus slug totalling 29.5 g at r 377.5 mm. This matches the model wing's S1 = 0.0131 kg·m and I = 0.00473 kg·m².
- `B1–B4`: wings on.

Re-zero (`Z0`) before every group.

**Box fan (optional shakedown).** Run `K0`, then `K1`. A 20 in box fan moves about 2000–2500 CFM through 0.26 m², a mean of 3.9–4.6 m/s in a jet about 0.5 m wide. That covers 40 % of the span, so these runs check the rig and test nothing else.

**12 m/s tests: car-top (recommended) or tunnel (see REPORT).**
- **Site and conditions.** A closed lot or a closed road, with a driver plus an operator. Wind under 1.5 m/s. The pitot sits 0.3 m outboard of the hinge at wing height, ahead of the wing, and the balance shroud is non-metric.
- **Per speed block:**
  - `Z0` with the car stopped and the engine running.
  - Tare runs `T1–T4`: wings off, root fittings on.
  - Locked runs: `S` polar, then `C*L`.
  - Flapping runs. Each C/F/A/I run goes **A-B-A**: locked, flapping, locked, in one pass.
  - Drive each block in **both directions** and average them. That cancels ambient wind, slope and the run-to-run drift of the zero.
  - Let the speed settle 5 s before `R`. The logger handles the dwell time.
- **Order.** Run S1–S15 first: they set the CD0 and the car upwash; their α0 shift shows the local flow angle. Then C1–C5, F1–F4, A1–A2 (move the ball stud) and I1–I2. Wing-on time is about 31 min of dwell in total.
- **Abort** if the thrust or lift stop touches (the logged force flat-tops), the ripple exceeds 20 %, or the wing hits anything.

## 5. Analysis
`node code/predict.js` (only needed after a model change), then `python3 code/analyze.py data/<session>` → `results/results.md`, `results.json` and `comparison.png`. Read three numbers:
1. **s, the leading-edge-suction recovery.** It is fitted to ΔX = X(flap) − X(locked) over all pairs. s = 0 means the model's normal-force thrust; s = 1 means the full LE-suction estimate. The cruise point needs **s ≥ 0.79**.
2. **Cruise check (model-free).** Wing X at 12 m/s flapping, minus the tare, minus 0.21 N of body and tail drag, must be > 0, with L/W ≥ 1.
3. **s from the static polar** (`s_static_modelfit`). This is a steady-flow cross-check: induced drag biases it low.

Distrust any run whose `ripple_pct` is above 8 % or whose `dX_time_minus_angle` is large. The model assumes sinusoidal flapping in time.
