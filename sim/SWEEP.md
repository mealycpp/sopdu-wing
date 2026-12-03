> **Rev D note (wing integrator).** This sweep was run on the rev C.1/C.3 wing with model v1 (quasi-steady, no stall). It is kept for reference and still feeds the "Recommended cruise" preset, but it is NOT the rev D operating point. Rev D changes the wing (gull-tip P4 with less tip twist, bond-window rod roots, telescoped spar). The simulator now defaults to model v2 (post-stall CN, fading LE suction), with v1 as a toggle. The vehicle integration re-sweeps with `sim/revd_eval.js` (D6: v2, real AUW, washout 0/10, feathering). **Unsteady caveat (improve/12_unsteady):** thrust x0.75-0.95, aero power x0.86-0.95, L/W ±1 %. The recommended point's thrust margin is 0.91-1.16x drag; 4.0 Hz restores margin under 2D theory at the cost of 15 % QS outer stall. Measure thrust (gate G2) before committing to 3.5 Hz. Under v2 the old 6 m/s / ±30° point gives L/W 0.37 and cannot fly.

# SOPDU wing: operating-point sweep (rev C.2 current layout)

Model: `sim/model.js` (the validated port of `analysis/sanity.py` / `revC_twist.py`) on the rev C.2 layout as built (rev C.2 current (build_data.json 2026-12-02 21:43): 17 rodded roots, 1.0 mm rods, finger rod frac 0.7, E_TPU 26, areal mass 0.3024 kg/m2 from parts). Geometry unchanged. 36855 points: V 5 to 12 m/s (0.5), stroke ±15 to 35° (2.5), f 3 to 6 Hz (0.25), root incidence 6 to 16° (0.5). Reproduce: `node sim/sweep.js && node sim/sweep.js --geom && python3 sim/sweep.py`. All points: `sim/sweep_raw.json`. Summary: `sim/sweep.json`.

**Drag (stated assumption).** D = 0.5 rho V^2 (0.006 m^2 x 0.4 body+tail + 0.214 m^2 x 0.03 wing profile) = 0.5 rho V^2 x 0.00882 m^2; mass 350 g. That is 0.19 N at 6 m/s and 0.71 N at 11.5 m/s.
**Thrust.** "Normal" is what the model computes: the horizontal component of the normal force. "+LES" adds an estimated leading-edge suction, CLα sin²α cosα q c along the chord, counted only where |α_eff| ≤ 18° (attached flow). It is an estimate and has not been validated.
**Constraints.** L/W >= 1.05; thrust >= drag; rod root <= 700 MPa; spar <= 300 MPa (X 40 6/4 over 4/2.5, X 310 4/2.5); rank: stall fraction (outer |a_eff| > 18 deg, X >= 400) then power.

## Bottom line

- **No operating point is stall-free with the model's own thrust.** Out of 669 points that meet every constraint with normal-force thrust, the lowest stall fraction is 28 % of the cycle (at 11 to 12 m/s and 6° incidence). Feasible points reach down to 6.5 m/s, where at least 79 % of the cycle is stalled.
- **Stall-free flight with L/W ≥ 1.05 exists only from 9.5 m/s up** (211 points). Adding thrust ≥ drag with the LE-suction estimate leaves 32 points, all at V ≥ 11 m/s.
- **Counts.** 26092 points give L/W ≥ 1.05. 16076 of those also pass rod and spar stress. Adding thrust ≥ drag leaves 669 points with normal-force thrust and 9899 with the LE-suction estimate.
- **The 6 m/s, ±30°, 4.5 Hz, 14° baseline** has L/W 1.077 and is stalled for 83 % of the cycle (max α_eff 62°). Thrust is 0.066 N (normal), or 0.417 N with LE suction, against 0.195 N of drag. Power is 44.4 W and rod stress 733 MPa. With normal-force thrust it fails the thrust constraint, and it fails rod stress either way. At 6 m/s the least stall at L/W ≥ 1.05 is 40 % of the cycle, and only the LE-suction estimate finds any thrust-feasible point.
- **Grid edges.** Every optimum sits on the lower edge of the grid: 6° incidence, and ±15 to 20° stroke. The excess L/W (1.2 to 1.3) at 6° means an incidence below 6° would trade lift for thrust. Extend the grid down if this direction is pursued.

## Recommended cruise point

Rule: stall-free, L/W >= 1.10, LE-suction thrust >= 1.2 x drag, rod <= 700, spar <= 300; minimum power.

| V m/s | stroke ± ° | f Hz | incidence ° | L/W | T normal N | T +LES N | drag N | stall % | max α_eff ° | power W | rod MPa | spar X40 / X310 MPa | J |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 12.0 | 20.0 | 3.5 | 6.0 | 1.307 | 0.131 | 0.948 | 0.778 | 0 | 17.8 | 14.1 | 392 | 100 / 110 | 4.16 |

Twist at mid-downstroke (X 60 / 320 / 580): 4.0 / 9.3 / 8.9°.

**Caveats.**
- This point depends on leading-edge suction. With normal-force thrust alone it makes 0.131 N against 0.778 N of drag. Bench-check thrust before trusting it.
- It is a fast cruise for a 350 g bird (41 km/h, gull-like). The reduced frequency k = π f c / V ≈ 0.18, which is the regime where quasi-steady is least wrong.
- Max outer α_eff 17.8° is in the 15 to 18° amber band.

## Top 8: all constraints, normal-force thrust (ranked by stall fraction, then power)
| V m/s | stroke ± ° | f Hz | incidence ° | L/W | T normal N | T +LES N | drag N | stall % | max α_eff ° | power W | rod MPa | spar X40 / X310 MPa | J |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 12.0 | 35.0 | 3.25 | 6.0 | 1.255 | 0.814 | 2.135 | 0.778 | 28 | 24.1 | 37.2 | 587 | 148 / 166 | 2.56 |
| 12.0 | 32.5 | 3.5 | 6.0 | 1.272 | 0.788 | 2.114 | 0.778 | 28 | 24.2 | 37.6 | 588 | 148 / 166 | 2.56 |
| 11.0 | 35.0 | 3.0 | 6.0 | 1.142 | 0.670 | 1.853 | 0.654 | 29 | 25.6 | 31.1 | 543 | 135 / 151 | 2.54 |
| 12.0 | 30.0 | 4.0 | 6.0 | 1.290 | 0.844 | 2.275 | 0.778 | 29 | 25.2 | 42.7 | 620 | 155 / 175 | 2.43 |
| 12.0 | 30.0 | 4.0 | 6.5 | 1.397 | 0.799 | 2.243 | 0.778 | 29 | 25.6 | 42.7 | 629 | 158 / 177 | 2.43 |
| 12.0 | 32.5 | 3.75 | 6.0 | 1.277 | 0.915 | 2.351 | 0.778 | 29 | 25.3 | 43.6 | 627 | 157 / 177 | 2.39 |
| 11.0 | 32.5 | 3.25 | 6.0 | 1.157 | 0.660 | 1.861 | 0.654 | 31 | 25.8 | 31.8 | 548 | 136 / 152 | 2.53 |
| 11.5 | 30.0 | 3.75 | 6.0 | 1.231 | 0.736 | 2.053 | 0.714 | 31 | 25.5 | 37.0 | 584 | 145 / 163 | 2.48 |

## Top 8: all constraints, thrust with LE-suction estimate
| V m/s | stroke ± ° | f Hz | incidence ° | L/W | T normal N | T +LES N | drag N | stall % | max α_eff ° | power W | rod MPa | spar X40 / X310 MPa | J |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 11.0 | 15.0 | 3.75 | 6.0 | 1.200 | -0.012 | 0.656 | 0.654 | 0 | 17.2 | 9.1 | 328 | 83 / 89 | 4.75 |
| 11.0 | 17.5 | 3.25 | 6.0 | 1.194 | 0.007 | 0.672 | 0.654 | 0 | 17.3 | 9.1 | 328 | 83 / 90 | 4.70 |
| 11.0 | 17.5 | 3.25 | 6.5 | 1.293 | -0.036 | 0.669 | 0.654 | 0 | 17.7 | 9.1 | 336 | 85 / 92 | 4.70 |
| 11.0 | 20.0 | 3.0 | 6.0 | 1.187 | 0.043 | 0.748 | 0.654 | 0 | 17.9 | 10.0 | 341 | 86 / 94 | 4.45 |
| 11.5 | 20.0 | 3.0 | 6.0 | 1.245 | 0.043 | 0.723 | 0.714 | 0 | 16.9 | 10.1 | 344 | 88 / 95 | 4.65 |
| 11.5 | 20.0 | 3.0 | 6.5 | 1.349 | -0.000 | 0.720 | 0.714 | 0 | 17.3 | 10.1 | 353 | 90 / 97 | 4.65 |
| 11.5 | 20.0 | 3.0 | 7.0 | 1.452 | -0.047 | 0.717 | 0.714 | 0 | 17.6 | 10.1 | 361 | 93 / 100 | 4.65 |
| 11.5 | 15.0 | 4.0 | 6.0 | 1.261 | 0.012 | 0.721 | 0.714 | 0 | 17.1 | 10.5 | 348 | 88 / 96 | 4.65 |

## Pareto front (stall fraction vs power), normal-force thrust
| V m/s | stroke ± ° | f Hz | incidence ° | L/W | T normal N | T +LES N | drag N | stall % | max α_eff ° | power W | rod MPa | spar X40 / X310 MPa | J |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 12.0 | 35.0 | 3.25 | 6.0 | 1.255 | 0.814 | 2.135 | 0.778 | 28 | 24.1 | 37.2 | 587 | 148 / 166 | 2.56 |
| 11.0 | 35.0 | 3.0 | 6.0 | 1.142 | 0.670 | 1.853 | 0.654 | 29 | 25.6 | 31.1 | 543 | 135 / 151 | 2.54 |
| 10.5 | 35.0 | 3.0 | 6.5 | 1.175 | 0.622 | 1.797 | 0.596 | 32 | 27.5 | 31.0 | 549 | 135 / 151 | 2.43 |
| 10.0 | 27.5 | 3.75 | 6.0 | 1.061 | 0.560 | 1.721 | 0.540 | 46 | 28.7 | 30.6 | 535 | 130 / 145 | 2.35 |
| 9.5 | 35.0 | 3.0 | 7.5 | 1.204 | 0.511 | 1.669 | 0.488 | 50 | 31.7 | 30.4 | 555 | 135 / 148 | 2.20 |
| 9.5 | 27.5 | 3.75 | 6.5 | 1.079 | 0.510 | 1.649 | 0.488 | 51 | 30.8 | 30.3 | 539 | 130 / 144 | 2.24 |
| 9.0 | 27.5 | 3.75 | 7.0 | 1.085 | 0.456 | 1.529 | 0.438 | 57 | 33.1 | 29.9 | 540 | 129 / 142 | 2.12 |
| 8.5 | 35.0 | 3.0 | 8.0 | 1.110 | 0.441 | 1.434 | 0.390 | 60 | 36.1 | 29.5 | 546 | 130 / 142 | 1.97 |
| 8.5 | 27.5 | 3.75 | 7.5 | 1.076 | 0.399 | 1.375 | 0.390 | 61 | 35.6 | 29.4 | 540 | 127 / 140 | 2.00 |
| 8.0 | 35.0 | 3.0 | 8.5 | 1.082 | 0.379 | 1.215 | 0.346 | 65 | 38.7 | 28.9 | 540 | 127 / 139 | 1.85 |
| 7.5 | 32.5 | 3.25 | 9.0 | 1.052 | 0.308 | 1.022 | 0.304 | 68 | 41.8 | 28.9 | 542 | 125 / 136 | 1.72 |

## By speed (L/W ≥ 1.05)
| V | points L/W≥1.05 | min stall % | min max-α_eff ° | feasible (normal) | min stall % (normal) | feasible (+LES) | min stall % (+LES) |
|---|---|---|---|---|---|---|---|
| 5 | 0 |  |  | 0 |  | 0 |  |
| 5.5 | 124 | 44 | 38.5 | 0 |  | 0 |  |
| 6 | 696 | 40 | 34.1 | 0 |  | 35 | 76 |
| 6.5 | 1160 | 38 | 30.6 | 4 | 79 | 187 | 60 |
| 7 | 1482 | 35 | 27.8 | 19 | 75 | 402 | 36 |
| 7.5 | 1742 | 31 | 25.2 | 41 | 68 | 586 | 33 |
| 8 | 1950 | 26 | 22.9 | 58 | 65 | 742 | 26 |
| 8.5 | 2104 | 22 | 21.1 | 74 | 60 | 845 | 22 |
| 9 | 2222 | 15 | 19.4 | 82 | 57 | 929 | 15 |
| 9.5 | 2339 | 0 | 17.9 | 90 | 50 | 1012 | 12 |
| 10 | 2445 | 0 | 16.5 | 92 | 46 | 1088 | 7 |
| 10.5 | 2457 | 0 | 15.6 | 78 | 32 | 1073 | 6 |
| 11 | 2457 | 0 | 14.8 | 59 | 29 | 1044 | 0 |
| 11.5 | 2457 | 0 | 14.0 | 42 | 31 | 1003 | 0 |
| 12 | 2457 | 0 | 13.3 | 30 | 28 | 953 | 0 |

## What geometry change does the model point to? (reported only; geometry not changed)

| Operating point V / ± / f / incidence | finger rod frac | E_TPU | mid pitch | L/W | stall % | max α_eff ° | twist root / mid / tip ° | T normal / +LES N | power W |
|---|---|---|---|---|---|---|---|---|---|
| 6/30/4.5/14 | 0.7 | 26 | as built | 1.077 | 83 | 62 | 4.3 / 13.0 / 10.1 | 0.07 / 0.42 | 44.4 |
| 6/30/4.5/14 | 0.5 | 26 | as built | 1.041 | 90 | 78 | 4.3 / 13.0 / 38.1 | 0.01 / 0.39 | 38.7 |
| 6/30/4.5/14 | 0.3 | 26 | as built | 0.932 | 97 | 110 | 4.3 / 13.0 / 55.1 | -0.65 / -0.27 | 33.5 |
| 6/30/4.5/14 | 0.3 | 9.2 | as built | 0.896 | 100 | 125 | 4.3 / 13.1 / 62.3 | -1.08 / -0.71 | 31.4 |
| 6/30/4.5/14 | 0.7 | 26 | 66 | 1.045 | 83 | 62 | 4.3 / 22.2 / 10.1 | 0.11 / 0.47 | 43.0 |
| 6/30/4.5/14 | 0.3 | 9.2 | 66 | 0.864 | 96 | 125 | 4.3 / 22.2 / 62.3 | -1.04 / -0.66 | 30.0 |
| 8/15/3/8 | 0.7 | 26 | as built | 1.067 | 26 | 23 | 3.0 / 6.4 / 4.9 | -0.23 / 0.37 | 5.2 |
| 8/15/3/8 | 0.5 | 26 | as built | 0.985 | 7 | 18 | 3.0 / 6.4 / 14.3 | -0.18 / 0.40 | 4.3 |
| 8/15/3/8 | 0.3 | 26 | as built | 0.924 | 7 | 18 | 3.0 / 6.4 / 21.8 | -0.23 / 0.32 | 3.7 |
| 8/15/3/8 | 0.3 | 9.2 | as built | 0.898 | 7 | 18 | 3.0 / 6.4 / 25.1 | -0.26 / 0.29 | 3.4 |
| 8/15/3/8 | 0.7 | 26 | 66 | 1.000 | 26 | 23 | 3.0 / 9.6 / 4.9 | -0.19 / 0.35 | 4.9 |
| 8/15/3/8 | 0.3 | 9.2 | 66 | 0.831 | 0 | 16 | 3.0 / 9.6 / 25.1 | -0.22 / 0.27 | 3.1 |
| 11.5/17.5/3.75/6 | 0.7 | 26 | as built | 1.257 | 3 | 18 | 3.8 / 8.8 / 8.2 | 0.07 / 0.86 | 12.5 |
| 11.5/17.5/3.75/6 | 0.5 | 26 | as built | 1.121 | 0 | 14 | 3.8 / 8.8 / 17.8 | 0.04 / 0.64 | 9.6 |
| 11.5/17.5/3.75/6 | 0.3 | 26 | as built | 1.056 | 0 | 14 | 3.8 / 8.8 / 22.9 | -0.07 / 0.53 | 8.3 |
| 11.5/17.5/3.75/6 | 0.3 | 9.2 | as built | 1.033 | 0 | 14 | 3.8 / 8.8 / 24.7 | -0.11 / 0.49 | 7.9 |
| 11.5/17.5/3.75/6 | 0.7 | 26 | 66 | 1.149 | 3 | 18 | 3.8 / 11.6 / 8.2 | 0.08 / 0.79 | 11.6 |
| 11.5/17.5/3.75/6 | 0.3 | 9.2 | 66 | 0.926 | 0 | 12 | 3.8 / 11.6 / 24.7 | -0.10 / 0.42 | 7.0 |

**Reading.** At 6 m/s the stall is set by the kinematics, not by the twist. J ≈ 1.1, so the plunge angle at the outer wing is around 50°. Removing it passively would need roughly 45° of nose-down tip twist on the downstroke, and the same amount nose-up on the upstroke. More finger compliance (finger rod fraction 0.5 or 0.3, or soft TPU) does produce 38 to 62° of tip twist, but the over-twist then pushes α_eff past -18° on the upstroke and L/W falls below 1. Opening the mid-zone pitch to 66 mm raises mid twist from 13 to 22° and leaves the outer stall unchanged.

At 8 m/s, ±15°, 3 Hz, 8°, a finger rod fraction of 0.5 cuts the stall fraction from 26 % to 7 %, but L/W drops to 0.99. Raising incidence to win the lift back costs some of that gain. So in this model, more outboard twist (lower FINGER_ROD_FRAC) helps only once J is about 2 or more.

The model's main lever is the advance ratio: fly faster, or use a smaller stroke and a lower frequency. The geometric lever is a second-order trim at that operating point. At 11.5 m/s, ±17.5°, 3.75 Hz, 6° the as-built fingers leave 3 % of the cycle stalled. FINGER_ROD_FRAC 0.5 removes it (L/W 1.12, max α_eff 13.8°, 9.6 W), but the LE-suction thrust drops to 0.64 N, short of the 0.71 N drag. A design change worth checking on the bench is a built-in (rigid) washout of about 5 to 8° at the tip. It lowers the outer geometric angle without relying on load-dependent twist. The model has no input for it yet.

## Active root feathering (servo option)

Model option: theta_f(t) = theta0 cos(omega t + psi) added to the root incidence (rigid whole-wing pitch about the spar axis); flap phi = A cos(omega t); nose-down peak at t/T = (180 - psi)/360 (psi 90 = mid-downstroke). Servo torque and power not modelled. Grid: 162960 points. V 5 to 12 m/s (1), stroke ±15 to 35° (5), f 3 to 6 Hz (0.5), incidence 6 to 16° (2), θ0 5 to 40° (5), ψ 0 to 165° (15). Same constraints.

**Feathering is the only way the model finds stall-free flight on its own (normal-force) thrust.** 10 points qualify, out of 2763 feathered points that meet every constraint. All of them fly at V ≥ 10 m/s, with θ0 20 to 25° and ψ 45 to 60°: nose-down peak just after mid-downstroke. With the LE-suction estimate, 433 feathered points are stall-free, from 9 m/s up.

**Feathering removes the stall at 6 to 9 m/s, but not with thrust.** At those speeds feathering does find stall-free points with L/W ≥ 1.05 and stresses within limits. Every one of them has normal-force thrust well below drag. The amount of feathering needed to unstall the outer wing tilts the force vector aft. Best T − D by speed, stall-free:
- 6 m/s: -1.30 N normal, -0.68 N with LE suction
- 7 m/s: -0.78 N normal, -0.19 N with LE suction
- 8 m/s: -0.55 N normal, -0.02 N with LE suction
- 9 m/s: -0.62 N normal, +0.16 N with LE suction

One rigid pitch angle also cannot match a plunge angle that grows from root to tip, so unstalling the tip over-feathers the root. Least stall fraction with feathering, L/W ≥ 1.05 only (no thrust constraint), by speed: 5 m/s 49 %, 6 m/s 0 %, 7 m/s 0 %, 8 m/s 0 %, 9 m/s 0 %, 10 m/s 0 %, 11 m/s 0 %, 12 m/s 0 %.

### Best without feathering (from the main grid, normal-force thrust)
| V m/s | stroke ± ° | f Hz | incidence ° | L/W | T normal N | T +LES N | drag N | stall % | max α_eff ° | power W | rod MPa | spar X40 / X310 MPa | J |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 12.0 | 35.0 | 3.25 | 6.0 | 1.255 | 0.814 | 2.135 | 0.778 | 28 | 24.1 | 37.2 | 587 | 148 / 166 | 2.56 |

### Best with feathering, stall-free, normal-force thrust (min power)
| V | stroke ± | f Hz | incid. ° | θ0 ° | ψ ° | L/W | T normal / +LES N | drag N | stall % | max α_eff ° | power W | rod MPa | spar MPa |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 11.0 | 35.0 | 4.0 | 6.0 | 20.0 | 60.0 | 1.147 | 0.72 / 1.52 | 0.65 | 0 | 17.2 | 27.5 | 534 | 121 / 142 |

Without feathering, the best point meeting every constraint on normal-force thrust is still stalled for 28 % of the cycle at about 37 W. With feathering it is stall-free at 27.5 W (servo power excluded). At 6 m/s neither option meets the thrust constraint: feathering unstalls the wing there, but only by giving up thrust.

### Top 8 with feathering, normal-force thrust
| V | stroke ± | f Hz | incid. ° | θ0 ° | ψ ° | L/W | T normal / +LES N | drag N | stall % | max α_eff ° | power W | rod MPa | spar MPa |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 11.0 | 35.0 | 4.0 | 6.0 | 20.0 | 60.0 | 1.147 | 0.72 / 1.52 | 0.65 | 0 | 17.2 | 27.5 | 534 | 121 / 142 |
| 10.0 | 30.0 | 5.0 | 6.0 | 25.0 | 60.0 | 1.068 | 0.68 / 1.58 | 0.54 | 0 | 17.8 | 31.0 | 617 | 135 / 155 |
| 12.0 | 35.0 | 4.0 | 6.0 | 20.0 | 45.0 | 1.260 | 0.78 / 1.69 | 0.78 | 0 | 17.9 | 31.2 | 616 | 147 / 165 |
| 12.0 | 30.0 | 4.5 | 6.0 | 15.0 | 60.0 | 1.286 | 0.81 / 1.68 | 0.78 | 0 | 17.3 | 31.3 | 534 | 123 / 146 |
| 12.0 | 35.0 | 4.0 | 6.0 | 15.0 | 60.0 | 1.258 | 0.97 / 1.86 | 0.78 | 0 | 17.7 | 33.3 | 542 | 126 / 150 |
| 12.0 | 35.0 | 4.5 | 6.0 | 20.0 | 60.0 | 1.262 | 0.94 / 1.84 | 0.78 | 0 | 16.5 | 37.2 | 595 | 135 / 160 |
| 11.0 | 30.0 | 5.5 | 6.0 | 25.0 | 60.0 | 1.189 | 0.76 / 1.76 | 0.65 | 0 | 17.3 | 39.2 | 674 | 148 / 171 |
| 12.0 | 30.0 | 5.0 | 6.0 | 20.0 | 45.0 | 1.306 | 1.07 / 2.07 | 0.78 | 0 | 17.9 | 40.2 | 683 | 159 / 181 |

### Top 8 with feathering, LE-suction thrust estimate
| V | stroke ± | f Hz | incid. ° | θ0 ° | ψ ° | L/W | T normal / +LES N | drag N | stall % | max α_eff ° | power W | rod MPa | spar MPa |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 10.0 | 15.0 | 3.5 | 6.0 | 5.0 | 15.0 | 1.075 | -0.00 / 0.55 | 0.54 | 0 | 17.3 | 7.0 | 315 | 78 / 83 |
| 10.0 | 20.0 | 3.0 | 6.0 | 5.0 | 60.0 | 1.062 | 0.07 / 0.56 | 0.54 | 0 | 16.6 | 7.2 | 287 | 69 / 77 |
| 10.0 | 20.0 | 3.0 | 6.0 | 5.0 | 120.0 | 1.060 | -0.03 / 0.55 | 0.54 | 0 | 17.4 | 7.2 | 265 | 65 / 73 |
| 10.0 | 15.0 | 4.0 | 6.0 | 5.0 | 60.0 | 1.076 | 0.06 / 0.56 | 0.54 | 0 | 16.7 | 7.6 | 297 | 71 / 79 |
| 10.0 | 15.0 | 4.0 | 6.0 | 5.0 | 120.0 | 1.073 | -0.08 / 0.55 | 0.54 | 0 | 17.7 | 7.6 | 269 | 65 / 73 |
| 10.0 | 20.0 | 3.0 | 6.0 | 5.0 | 45.0 | 1.063 | 0.08 / 0.60 | 0.54 | 0 | 17.2 | 7.7 | 304 | 74 / 81 |
| 10.0 | 25.0 | 3.0 | 8.0 | 10.0 | 75.0 | 1.394 | -0.09 / 0.55 | 0.54 | 0 | 17.3 | 8.0 | 312 | 73 / 84 |
| 10.0 | 15.0 | 4.0 | 6.0 | 5.0 | 45.0 | 1.078 | 0.07 / 0.60 | 0.54 | 0 | 17.2 | 8.1 | 315 | 76 / 83 |


---
## REV D VEHICLE OPERATING POINTS (appended by the rev D vehicle integrator, 2026-12-03; sections above are unchanged)

Model `sim/model.js` rev D (v2 aero, gull tip, rod-root spring "window", washout linear X 177.5 -> 590) on `build_data.json` rev D (2026-12-03 00:06). **Real AUW 338 g** (3S 450, `vehicle/mass_cg_3S450_gps0.json`). **Drag SCD 0.0109 m²**: rev D body frontal area 0.0136 m² x 0.25 + V-tail 0.0522 x 0.02 + wing 0.214 x 0.03, which is 23 % above the 0.00882 used above. 45 900 points: V 6-14, stroke ±20/25/30 (crank throws), f 3-5 Hz, incidence 0-16°, washout 0/10°, feathering eccentric off / 15-25° at ψ 30-90°. Constraints as above, plus steady hinge moment ≤ 2.5 N·m (root fitting).

**Recommended.** ±20° throw, 4.0 Hz, 10° washout, wing incidence 9° to the boom.
- First flight (hand launch): **10 m/s, root incidence 11°**: L/W 1.16, T+LES 0.90 N vs drag 0.67 N (1.35x), 13.2 W.
- Cruise: **11 m/s, 10°**: L/W 1.22, T+LES 0.97 vs 0.81 N (1.21x), 14.7 W, 11.8 min on 3S 450.

**Flags.**
- Normal-force thrust is ≤ 0 at both points. **0 of 45 900 points** meet thrust ≥ drag without LES. The unsteady factor (x0.75-0.95) puts cruise at 0.91-1.15 x drag.
- **Outer-stall metric.** The "outer |α| / min-f at X ≥ 400" metric used above reads ≥ 50 % everywhere on rev D, because the gull-tip strips (X > 540) separate in v2 regardless of kinematics. Rev D points are therefore ranked by the chord-weighted separated fraction of the outer wing: 29 % (first flight) and 17 % (cruise).
- **Washout 10°** is needed: with 0° the cruise point falls to 0.86 x drag.
- Strokes **±25/30** need the 04 root-fitting re-check (fitting sized for ±20).

Details: `vehicle/OPERATING_POINT.md`.
