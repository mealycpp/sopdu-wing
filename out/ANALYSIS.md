> **Rev D note (wing integrator):** this file is the rev B/C analysis record. For rev D numbers (gull-tip P4, bond-window rod roots, telescoped spar, model v2) see `REVD_SUMMARY.md`, `analysis/revD_twist.json`, `analysis/revD/` and `out/twist_vs_span.png`.

# SOPDU half-wing — structural / aero sanity check (rev A → rev B)

Model: quasi-steady flapping strips (27 stations), V = 6 m/s, ±30° stroke, AR-corrected CN,
each vein a 14°-swept cantilever from the spar, twist solved self-consistently with load.
Limits: no LEV/added-mass dynamics, no vein–vein coupling through fabric/cross-veins, no spar bend-twist coupling.

## Verdict on rev A
- TPU-only veins are ~800–2900× too soft (EI 3.9 → 0.47 N·mm² vs 6735 → 655 needed). Twist runs 21° root / 45° mid / 67° tip: the wing feathers out, lift/weight ≈ 0.
- 4/2.5 carbon spar: 520–590 MPa static, 640–940 MPa with dynamic amplification (fatigue allowable ~300 MPa); first bending mode 8.2 Hz, too close to 4.5–5 Hz flapping; tip whips 6–17 cm.
- TPU stiffness: Bambu TPU 95A datasheet 9.2 MPa (XY) / 7.8 MPa (Z); PolyFlex TPU95 33.6 MPa. Conclusion is insensitive across 9–60 MPa.

## Loads (one half-wing)
| | 4.5 Hz | 5 Hz |
|---|---|---|
| Flapping speed @75% span | 6.55 m/s | 7.28 m/s |
| q | 48 Pa | 55 Pa |
| Effective AoA mid-downstroke | ~45° | ~48° |
| Peak membrane pressure (aero) | 131 Pa | 148 Pa |
| Peak inertial pressure | 24 Pa | 29 Pa |
| Root bending moment | 2.8 N·m | 3.1 N·m |

Wing area (both) 0.214 m², loading 1.64 kg/m², required CL 0.73 at 6 m/s, mean L = W at ~12.5° root pitch.
Advance ratio ~0.9 → outer wing stalls mid-downstroke; cruise ≥ 8 m/s or reduce stroke to ±20–25°.

## Rev B fixes
| Item | Rev B |
|---|---|
| Vein stiffener | pultruded carbon rod bonded in a groove in each vein: Ø1.0 (X<250), 0.9 (<400), 0.8 (<480), 0.7 (<540), 0.6 (tip) |
| Vein section | width = rod + 0.8; height = 0.4 + rod; groove rod+0.1 wide × rod deep |
| Twist (4.5 / 5 Hz) | 4° → 12.5° → 17° (peak 25°), L/W 1.04 / 4° → 14° → 19.5° (peak 28°), L/W 1.06 |
| Rod stress at spar | 400–490 MPa vs ~1500 capability |
| Spar | 6/4 carbon doubler X 8–310 epoxied over the 4/2.5: 133–151 MPa at root; 4/2.5 sees 165–190 MPa at X=310 |
| Sleeves | continuous D-sleeve (16.7 g) replaced by ~6 mm bosses at each vein root + end collars (~5 g); bond/key to spar so panels can't rotate |

## Mass (one half-wing, excl. root fitting 5.2 g + rib 4.9 g)
| Item | Rev A | Rev B |
|---|---|---|
| Spar 4/2.5 | 6.85 | 6.85 |
| 6/4 doubler | – | 7.35 |
| Fabric 0.0947 m² | 2.94 | 2.94 |
| Primary veins TPU | 6.62 | 7.73 |
| Carbon rods | – | 4.56 |
| Cross-veins + rims | 2.48 | 2.48 |
| Sleeves | 16.68 | 5.0 |
| Solar frame | 1.07 | 1.07 |
| Adhesive | 1.0 | 1.0 |
| **Total** | **37.6 g** | **38.9 g** (target 40) |

Stiffness ∝ d⁴: ±0.05 mm rod diameter ≈ ±20% twist. Tune rod sizes on the bench.
Plot: twist_vs_span.png. Scripts: ../analysis/.
