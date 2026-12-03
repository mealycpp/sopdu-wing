# SOPDU rev D: operating points (vehicle integration, 2026-12-03)

**Recommendation.** Run both first flights and cruise on the **±20° crank throw** (r 5.47 mm), at **4.0 Hz**, **10° linear washout** and **9° wing incidence to the boom** (the drive-mount frames `drive_mount_*_i09`):

- **Hand launch / first flight: 10 m/s.** Root incidence 11° to the flight path, so the body flies 2° nose-up.
- **Cruise: 11 m/s.** Root incidence 10°, body 1° nose-up, trimmed with the elevator.

The crank does not change between the two points. Speed comes from trim and throttle.

**Every point here depends on leading-edge suction (LES).** Normal-force thrust is at or below zero at all of them. The thrust rig (gate G2) has to confirm thrust before the first flight.

Model: `sim/model.js` rev D (sim_ready: v2 section aero, gull tip, rod-root spring "window", washout linear X 177.5 → 590), on `sim/build_data.json` rev D (built 2026-12-03 00:06). Real AUW **338 g** (`vehicle/mass_cg_3S450_gps0.json`). Drag: body frontal area 0.0136 m² × 0.25, plus V-tail 0.0522 m² × 0.02, plus wing 0.214 m² × 0.03, so **SCD = 0.0109 m²**. That is 23 % above the rev C SWEEP.md 0.00882, because the rev D drive needs a 117 × 131 mm body. Sweep: 45 900 points. V 6–14 m/s, stroke ±20/25/30 (the crank throws), f 3–5 Hz, incidence 0–16°, washout 0/10°, feathering off or eccentric θ0 15/20/25° at ψ 30/60/90°. Constraints are as in SWEEP.md: L/W, rod ≤ 700 MPa, spar ≤ 300 MPa, plus a steady hinge moment ≤ 2.5 N·m. That last limit keeps the PA6-CF root fitting inside its 4.13 N·m gust design (04).

| point | V m/s | stroke | f Hz | incid. ° | washout | L/W | T normal N | T+LES N | drag N | (T+LES)/D | unsteady ×0.75–0.95 | outer sep. chord (sepA) | sep X400–520 | power W (aero+inertia) | rod MPa | hinge M pk N·m |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **first flight (rec.)** | 10 | ±20 | 4.0 | 11 | 10° | 1.16 | −0.19 | 0.90 | 0.67 | **1.35** | 1.02–1.29 | 29 % | 42 % | 13.2 | 372 | 1.84 |
| first flight alt. | 10 | ±25 | 3.0 | 11 | 10° | 1.18 | −0.18 | 0.84 | 0.67 | 1.26 | 0.95–1.20 | 23 % | 36 % | 11.5 | 347 | 1.69 |
| **cruise (rec.)** | 11 | ±20 | 4.0 | 10 | 10° | 1.22 | −0.08 | 0.97 | 0.81 | **1.21** | 0.91–1.15 | 17 % | 32 % | 14.7 | 363 | 1.94 |
| cruise eco | 11 | ±20 | 3.5 | 10 | 10° | 1.25 | −0.11 | 0.80 | 0.81 | 1.00 | 0.75–0.95 | 9 % | 14 % | 11.6 | 323 | 1.79 |
| cruise fast | 12 | ±25 | 3.5 | 9 | 10° | 1.17 | +0.11 | 1.15 | 0.96 | 1.20 | 0.90–1.14 | 13 % | 28 % | 18.1 | 373 | 2.07 |
| feathering (option) | 10 | ±25 | 4.5 | 11 | 10° | 1.23 | −0.09 | 0.85 | 0.67 | 1.27 | 0.95–1.21 | 6 % | 14 % | 15.5* | 312 | 1.69 |
| feathering fast | 12 | ±30 | 4.5 | 9 | 10° | 1.16 | +0.21 | 1.18 | 0.96 | 1.23 | 0.93–1.17 | 3 % | 0 % | 24.2* | 304 | 1.79 |
| same as cruise, no washout | 11 | ±20 | 4.0 | 10 | 0° | 1.59 | −0.36 | 0.70 | 0.81 | 0.86 | — | 30 % | 36 % | 12.9 | 445 | 2.00 |

\* Excludes the work the eccentric does on feathering. The feathering rows use the 06 eccentric at θ0 15° and ψ 90°, which puts nose-down peak at mid-downstroke.

## Notes on the numbers

- **Washout 10° is required.** Without it the cruise point falls to (T+LES)/D 0.86, sepA rises from 17 % to 30 %, and the rod root goes up to 445 MPa.
- **The outer-stall metric used here.** The SWEEP.md metric (min f below 0.5 anywhere at X ≥ 400) reads 50–57 % at every point. The rev D gull-tip strips at X > 540, where chord drops below 110 mm, separate in v2 whatever the kinematics. So the table ranks points by the chord-weighted separated fraction of the outer wing (sepA) and also reports sep X 400–520. The SWEEP.md metric is in `vehicle/sim/final_ops.json`.
- **The 45° swept gull LE will probably hold a stable LEV.** v2 has no LEV and no overshoot, so the tip numbers are probably pessimistic.
- **No point meets thrust ≥ drag on normal force alone.** Of 45 900 points, 0 do. With LES, 951 meet thrust ≥ drag, and 439 also meet T+LES ≥ 1.2 D with L/W ≥ 1.10. There is no stall-free passive point with thrust at any speed.
- **Unsteady correction (12).** Thrust ×0.75–0.95 puts the recommended cruise at 0.91–1.15 × drag. Under 2D theory it may not hold level.
  - Backup at the same throw: 4.5 Hz, (T+LES)/D 1.41 at 11 m/s, 18 W, sepA 26 %.
  - Or the ±25 throw (cruise fast row).
- **The ±25 and ±30 throws need the 04 root-fitting re-check first.** The fitting is sized for ±20 at the gust load (`revD_wing_interface.json` stroke_limit_deg 20).
  - Gear stress at these strokes is fine: the drive fatigue SF is ≥ 1.62 at every sustained row above.
  - The ±30 short-excursion case (11 m/s, 4 Hz) has a pushrod load of 173 N and a gear static SF of 1.78.
- **First flight at 10 m/s needs a firm overhand throw** (36 km/h). There is no feasible point at 8 m/s or below: the slowest passive point is 9 m/s at ±25/3 Hz with 34 % sepA. Hand-glide trials (red-team 11) are still the first step.
- **Feathering is the only option that keeps the outer wing attached at these thrust margins.** It is not flight-cleared (06: bench prototype). The vehicle has the interface for it (see `VEHICLE_SUMMARY.md`).

## Throttle and battery (3S 450, 07 motor model, ratio 47.6:1)

| point | f | battery W (+1.2 W avionics) | endurance 3S 450 (80 %) | motor I peak | crank speed ripple |
|---|---|---|---|---|---|
| first flight | 4.0 | 17.0 | 13.2 min | 4.3 A | 14 % |
| cruise | 4.0 | 19.1 | 11.8 min | 4.7 A | 15 % |
| cruise fast ±25 | 3.5 | 24.6 | 9.3 min | 6.5 A | 23 % |
| ±30 excursion | 4.0 | 34.3 | 6.8 min | 8.1 A | 27 % |

**2S does not work at this ratio.** On 2S the drive cannot reach 4 Hz: it saturates at 3.6 Hz. Only the ±25 / 3 Hz point is reachable on 2S 650, at 13.5 min. Running 2S needs about a 36:1 ratio (not drawn). **3S 450 is the build battery.**

Files: `vehicle/sim/vsweep_raw.json` (all points), `vehicle/sim/final_ops.json`, `vehicle/render/operating_map.png`, `vehicle/drive/loads.json`, `vehicle/endurance.json`.
Reproduce: `node vehicle/sim/vsweep.js && python3 vehicle/sim/final_ops.py`.
