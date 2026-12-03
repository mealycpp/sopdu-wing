# Stand results vs model
data: /home/rscl/sopdu-wing/improve/10_stand/data/SYNTHETIC_selftest

**SYNTHETIC SELF-TEST DATA -- generated from the model, not measurements.**

**LE-suction recovery s = 0.50 +- 0.01** (n 14, reduced chi2 0.33). Cruise 12/+-20/3.5/6 needs s >= 0.792 under the SWEEP.md drag assumption.

**Cruise check (model-free):** net thrust -0.209 +- 0.001 N after 0.206 N body+tail drag; L/W 1.47; crank ripple 11.4% -> closes: False

static polar: {"CD0": 0.0299, "K": 0.1165, "CLa_meas": 2.782, "CLa_model_effective": 2.703, "CLa_2D_AR": 4.839, "alpha0_deg": 0.01, "s_static_modelfit": 0.5, "CD0_modelfit": 0.03, "s_static": {"0.7": 0.65, "0.85": 0.598, "0.95": 0.576}, "note": "s_static_modelfit: X_locked = T_normal + s*suction - CD0 q S over the polar (the model has no induced drag, so real induced drag biases it low). s_static from K: classical polar estimate (K = 1/CLa no suction, 1/(pi e AR) full suction); indicative only, the model wing twists under load."}

| pair | V | f | amp | inc | dX meas | +-SE | model s=0 | model s=1 | s(point) | ripple % |
|---|---|---|---|---|---|---|---|---|---|---|
| K1 | 4.0 | 3.5 | 20.0 | 6.0 | 0.177 | 0.000 | 0.154 | 0.242 | 0.271 | 11.4 |
| C1 | 5.01 | 3.5 | 20.0 | 6.0 | 0.271 | 0.000 | 0.202 | 0.386 | 0.374 | 11.4 |
| C2 | 6.5 | 3.5 | 20.0 | 6.0 | 0.442 | 0.000 | 0.269 | 0.654 | 0.449 | 11.4 |
| C3 | 8.0 | 3.5 | 20.0 | 6.0 | 0.577 | 0.001 | 0.321 | 0.861 | 0.474 | 11.4 |
| C4 | 10.0 | 3.5 | 20.0 | 6.0 | 0.661 | 0.001 | 0.364 | 0.964 | 0.496 | 11.4 |
| C5 | 12.0 | 3.5 | 20.0 | 6.0 | 0.673 | 0.001 | 0.381 | 0.954 | 0.51 | 11.4 |
| F1 | 12.0 | 2.5 | 20.0 | 6.0 | 0.355 | 0.000 | 0.210 | 0.491 | 0.519 | 11.5 |
| F2 | 12.0 | 3.0 | 20.0 | 6.0 | 0.504 | 0.001 | 0.292 | 0.704 | 0.514 | 11.2 |
| F3 | 12.0 | 4.0 | 20.0 | 6.0 | 0.844 | 0.000 | 0.471 | 1.208 | 0.506 | 10.9 |
| F4 | 12.0 | 4.5 | 20.0 | 6.0 | 1.003 | 0.002 | 0.559 | 1.446 | 0.501 | 10.7 |
| A1 | 12.0 | 3.5 | 15.0 | 6.0 | 0.380 | 0.001 | 0.211 | 0.539 | 0.513 | 11.4 |
| A2 | 12.0 | 3.5 | 25.0 | 6.0 | 1.005 | 0.001 | 0.602 | 1.399 | 0.505 | 11.4 |
| I1 | 12.0 | 3.5 | 20.0 | 3.0 | 0.675 | 0.001 | 0.382 | 0.961 | 0.506 | 11.4 |
| I2 | 12.0 | 3.5 | 20.0 | 9.0 | 0.651 | 0.000 | 0.378 | 0.911 | 0.513 | 11.4 |

crank speed ripple > 8.0% on ['K1', 'C1', 'C2', 'C3', 'C4', 'C5', 'F1', 'F2', 'F3', 'F4', 'A1', 'A2', 'I1', 'I2']: model assumes sinusoidal flapping in time; treat those points as +-10% on the flapping part.
