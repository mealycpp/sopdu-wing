# Rev D merge queue (lead notes)
## 03 spar — MERGE
T1 telescoped spar: 6/4 pultruded X 8-310 + 4/2.5 pultruded X 270-585 (40 mm bonded overlap). -3.1 g/wing. No printed-part change.
Edits: wingspec SPAR_CORE_X0 = 270 (don't change SPAR_X0); assemble_revB.py L233/264 + sim/build.py L110 weigh/draw 4/2.5 from SPAR_CORE_X0;
model.js lineMass 4/2.5 only X>=270; root stress use Zsec(6,4). BUILD_NOTES step 4: cut 4/2.5 315 mm, bond 40 mm, chamfer 6/4 end, buy pultruded (not uxcell roll-wrapped 6x4), 200 g bend test reject E<100 GPa.
## 15 fabric — MERGE
Keep Icarex PC31; FABRIC_GSM 31 -> 37 (PC31 = 31 g/yd^2 = 37 g/m^2), +0.62 g/half-wing. Budget: Polymax 42-Z (not Porus lot).
PRINT_GUIDE: measure fabric (<=0.10 mm), Z offset 0; first layer over fabric 240 C, 15-20 mm/s, fan off (M104 S240 at pause-1 layer, M104 S228 at Z 1.0); IPA wipe top; 3M 77 base; T-peel coupon >=0.35 N/mm per lot.
## 16 solar — DESIGN INPUT (merge frame changes; cells are optional build)
36 Maxeon C60 1/16 tiles (31.25 mm): 8/P1 (frame widened to X45-175 x Y10-80), 4/inner P2 (new 70x75 frame X180-250 Y10-85), 4 body deck, 8 tail.
3 strings x12 (6.9 Vmp) + Schottky -> TI BQ25798 buck-boost MPPT -> 2S 650. 7.4 W STC; 5.0 W June / 2.4 W Dec delivered perched; +25.8 g.
Flight elec ~27 W -> 8.5 min/pack; perch recharge 0.8 h June / 1.6 h Dec (wings spread). In flight solar only pays for itself.
Pitch line: "7.4 W of 22% back-contact Si on stiff wing/back/tail areas, 26 g; cannot fly on sun; refills its battery perched in <1 h summer (~1.6 h winter) -> up to ~10 x 8-min flights/day without a ground charger."
Risks: tile cracking on P2, twist stiffening (rerun twist), hinge wire fatigue. Bench: flap P1+P2 with tiles 30 min, check I-V.
Files: 16_solar/solar_budget.py/json, solar_table.csv, layout.png.
## 12 unsteady — CAVEAT (doc merge)
QS fine for lift/L-W/twist (±2%) when attached. Thrust incl LES at cruise: QS 0.948 N -> 0.902 N (Jones finite-AR, 1.16x drag) .. 0.711 N (2D Theodorsen, 0.91x drag). Aero power -5..-14%.
k_root 0.19 at cruise. 4.0 Hz restores margin even under 2D (0.866 N) at cost 15% QS outer stall, +3.5 W.
SWEEP.md caveat line: "unsteady: thrust x0.75-0.95, aero power x0.86-0.95, L/W ±1%; recommended point thrust margin 0.91-1.16x drag; 4.0 Hz restores margin under 2D theory at the cost of 15% QS outer stall". Thrust measurement needed before committing 3.5 Hz.
## 19 3mf — MERGE (regenerate after rev D panels!)
8 Bambu Studio project 3MF (P1-P4 R/L) with pauses at slider 0.60 & 1.80 (type="1", Application BambuStudio-02.08.02.61), P1S 0.4, TPU 95A HF, textured PEI, 0.45 Arachne walls, 100% infill, 3.5 mm3/s, fan off 3 layers.
Unverified in real Bambu Studio (owner 3-step check). Owner to OK: no brim; top shell thickness 0.
Regenerate: python3 improve/19_3mf/make_3mf.py <BambuStudio checkout v02.08.02.61> (needs the checkout the agent used). Fallback insert_pauses.py.
PRINT_GUIDE section A line: "Or open .../Pn_X_P1S_TPU95A_2pause.3mf and do the 3-step check."
Also: if 15_fabric's 240 C first layer over fabric is adopted, add custom gcode M104 S240 at pause-1 layer / M104 S228 at Z 1.0 into the 3MF.
## 20 red-team — MUST ADDRESS (verified rod-root section myself: P1/P2 channels start Y 2.5 aft of 6 mm bore, NOT under spar; P3/P4 pass under to Y -2.7)
1 Operating point: 12 m/s/±20/3.5 Hz needs ~79% LES (134% w/ unsteady) -> likely can't hold level; no launchable point <7 m/s. -> adjustable crank stroke ±20/25/30 (r 5.5/6.8/8.0 mm on 16 mm horn), 4-4.5 Hz capable; first flight 7-8 m/s ±30 4 Hz (conservative thrust 0.40-0.59 N vs drag 0.26-0.35; rod 623-627 MPa, spar 140-160).
2 P1/P2 rod roots are hinges (L/W 1.31 -> 0.78-1.13 for 33-300 N·mm/rad). Fix: raise spar axis so P1/P2 channels pass under doubler (bore bottom >= ~2.45 -> axis >= ~5.6 globally, spar is straight) OR unroofed last 6 mm + Kevlar lash/epoxy rod ends to doubler.
3 Docs contradictions: incidence 14 vs 6 (give vs fuselage datum, +4..6°; elevator trims), §6 stale steps, doubler window 309.3 vs 307.5, root fitting orientation/mass, simulator file path. -> single rev D build sheet.
4 Fabric bond peel coupons (conflicts w/ 15: 15 says PU-coated Icarex bonds best; red-team says uncoated open weave). -> coupon test both.
5 Fatigue: brass sleeves/3x6 bearings at pivot & pushrod eye; root fitting rerun at ~12 MPa or PA6-CF; taper doubler end 10 mm; move collar 2 off the step; inspect every 5 flights.
6 Drive: symmetric dual-gear crank, crank position sensor, glide stop.
7 Pause procedure: custom pause gcode (retract, lift, park, 170 C, reheat+prime), tape tongues, aux fan off, glue sheet outside printer.
8 TE flutter: Dyneema leech line in TE channel at pause 2; rounded notch corners.
9 Heavy wings 2x55.7 g -> body heave; FC notch filters.
10 Gel CA at rod roots at pause 2; gel CA/flex epoxy bosses; rib load test.
11 CG 42-51 mm aft of spar; Vh 0.4-0.6, Vv ~0.04; hand-glide first.
12 Explicit left templates; emboss L/R on parts.
13 Buy 6/4 with ID >= 4.05 instead of sanding 4 mm tube.
Gates: G1 root stiffness (10 g at 100 mm on v84: pass <=7 mm), G2 thrust rig 6/8/10/12 m/s at ±20/±30 (net thrust >=1.2x drag at first-flight speed), G3 fabric peel + 20k flap cycles.
## 06 feather — OPTION (bench prototype)
Eccentric on flap crank shaft (phase-locked, no servo). Wing side: feather_yoke.stl (replaces root_fitting, same interface) + 2x 6x10x3 ZZ bearings + feather_horn (ball on flap-hinge axis ±0.3 mm) + M2 ball links + 2 mm pushrod; eccentric radii 3.29/4.32/5.33 mm -> 15/20/25 deg.
Model w/ real waveform: stall-free, L/W 1.10, T 0.756 N vs 0.654 drag at 11 m/s ±35 4 Hz; ~+10 g aircraft. Servo: only KST X08 Plus V2 @8.4V (w/ bias spring) on paper; tracking lag 10° -> 17% stall.
NB: bearing rotation about spar -> conflicts w/ red-team #2 root-hinge fix if spar axis raised (re-check). Needs fuselage crank position (08/07). Not flight-cleared (no FEA, fillets).
## 18 coupons — MERGE (regenerate after rev D: C1 vein A 6 mm-boss capture must reflect the P1/P2 root fix)
8 plates (C1 channels, C2 peel, C3 boss/bore 4/6, C4 wrap 4/6, C5a collars PETG-CF, C5b peg pads), TEST_CARDS.pdf, coupon templates. ~1h40 printing, ~11 g TPU.
Peel pass >=0.4 N/mm (1.02 kg on 25 mm). New finding: fabric covers collar-peg holes -> add hot-needle pierce step to BUILD_NOTES.
Release: copy to out/coupons/, PRINT_GUIDE §A "print the coupons first".
Suggest adding a G1 root-stiffness coupon (P1 vein with 6 mm boss, rod 100 mm, 10 g hang) — red-team gate.
## 02 rims — MERGE 'rec' (-1.39 g TPU/half-wing; hold 'max' -2.16 g until P4 fan flutter test)
Joint/LE-side rims 0.9->0.45 (0.8 tall); LE strip P1-P3 2.0->0.9 (narrow from aft, fold line unchanged; P4 strip stays 2.0); solar ring/locators 0.9->0.45; vein stub after channel end lowered to 0.8 with 0.9 cap. Expected P1 8.25, P2 4.93, P3 2.72, P4 4.12 g.
Recipe: wingspec REV C.4 constants (RIM_WIDTH_JOINT 0.45, RIM_WIDTH_FREE 0.9, LE_STRIP_W_C 0.9, LE_STRIP_W_P4 2.0, SOLAR_RIM_C 0.45, VEIN_STUB_LOW True, VEIN_STUB_CAP 0.9); panel_lib rim_split()/lower_stub() from improve/02_rims/gen/panel_lib_r.py; gen_P1 solar ring; gen_P4 edits marked "02_rims". Wrap bond land text 0.9+5.1 mm.
NOTE interacts with 01 bosses, solar frame resize (16), red-team root fix (spar axis) — merge order matters.
## 11 aero model v2 — MERGE (model_v2.js, flag-off bit-identical) + add v1/v2 toggle in sim; v2 default for decisions
Post-stall CN (LB f-blend, CD90 1.2), LES efficiency fades with separation, optional dyn lag.
v2: old point L/W 0.37 (can't fly). Rec cruise 12/±20/3.5/6°: 22% separated, L/W 1.18, T+LES 0.80 vs 0.78 drag (1.03x). Feather: 13 m/s ±27.5 5 Hz 5° θ0 20 ψ50: L/W 1.12, T 0.48 (1.10 w LES) vs 0.91 drag, 26.6 W.
Reduced sweep: 0 stall-free points meeting all constraints (passive); lowest speed any constraint-meeting point 9 m/s.
CONFLICT: red-team's first-flight 7-8 m/s ±30 4 Hz is likely stalled under v2 -> re-evaluate with v2 before choosing first-flight point. v2 has no LEV overshoot -> may be pessimistic in deep stall. Bench polar + thrust rig decide.
Relabel SWEEP.md / presets accordingly.
## 17 power — ADOPT AUW (re-run operating point with model v2!)
AUW 272 g nominal / 319 g conservative with 2S 850 (no feathering); feathering 300/349 g. Wings are 41% of AUW.
v1 re-opt at 272 g: 10.5 m/s ±15° 4.0 Hz 4.5° -> 10.4 W shaft, 19.2 W battery, 15.7 min (9.1 conservative). Feathered 5.5/3.7 min.
Benchmarks: Robo Raven 289-346 g 37 W; SmartBird 450 g 23 W.
ACTION: re-run v2 sweep at AUW 0.272 (and 0.319) with incidence down to 2-4°, ±15-35°, 3-5 Hz, + feathering; pick first-flight & cruise points from v2. Solar recommendation conflicts (17: PowerFilm MPT6-75 5.4 g; 16: C60 tiles 25.8 g) — choose per goal (story vs energy).
## 01 bosses — MERGE (after CA torque coupon) -1.91 g/wing; doubler roots stiffer (27->16 mm equiv)
Open-top saddle bosses (225/236° wrap, snap 0.23/0.25 interf, ≤28° overhang, no bridge), 3.5 mm (doubler)/4.0 mm (tube) long, aft 45° gusset. Gel CA/flex epoxy. Recipe: merge/wingspec_revC4_block.py + merge/panel_lib_revC4.patch (boss_solid, rooted_boss). Notches = boss length+1 each side.
Confirms red-team #2 (P1/P2 hinge: +54%/+150% TE deflection C.3; +32%/+91% with saddles) -> still need spar-axis raise or Kevlar lash; twist model needs root spring.
NEW BUG: P4 tip-plug collar 4.0 vs boss bore 4.25 -> doesn't stop P4 axially. Fix tip plug shoulder OD to ~5.0 or close P4 end boss.
Coupon: torque-test 4 mm saddle on tube stub, >=3 MPa (~0.22 N·m) else keep tube bosses 6 mm.
NOTE: saddle cut height interacts with spar-axis raise decision.
## 14 fatigue — MERGE (process + small geometry)
FIRST FAILURE: doubler-end epoxy bond at X310 (elastic peak shear 22-49 MPa cruise > epoxy yield). Scarf 6/4 end over 15 mm (X295-310 to 0.2 mm edge) + keep small fillet (BUILD_NOTES currently says wipe it — WRONG) -> 4.8 MPa, >4000 flights. Applies to T1 telescoped spar too.
Root fitting PETG-CF: 12.9 MPa cruise, median ~48 flights -> consumable, replace every 25; taper shoulder from X16 + socket walls +0.6 (+0.3 g) -> 72; 6061-T6 machined = unlimited (+6.7 g/wing).
Boss strain-relief ramp 8 mm (6->2.1 wide, 4-layer roof, R1.5 fillets) + flexible glue on inboard 10 mm of each rod at pause 2. (check vs 01 saddle design)
Collars 2,3 CLAMP 0.075->0.03.
P4 base rod: second 1.0 rod (two-rod channel) optional; rod strength 3-pt bend test.
Bushings at pivot/eye (bronze/PTFE). Inspection checklist (pre-session, /10 flights, /25 flights) -> BUILD_NOTES.
Coupons: rod bend x5, doubler-end 50k cycles plain vs scarf, peel >=0.5 N/mm, wrap glue hang 250 g 24 h 50 C.
## 09 tail — MERGE as subsystem
All-moving V-fan tail, 35° dihedral, 2 TPU feather fans (0.0522 m², 24% wing), each on 4/2.5 hinge tube at 28% root chord, PETG-CF hub on 6/4 boom (x170-450), 2x ES9051 in fuselage, ruddervator mixing. 34.2 g. Same pause process (0.4/1.6), 6 rods/half (+2 pushrod bars: 12 bars total).
CG target 30 mm aft of spar (limits 20.6-40.3) -> non-wing/non-tail 205 g must sit ~49 mm AHEAD of spar (battery in head/neck like SmartBird). Wing +4° to boom; tail neutral -2.3°. Static margin 24%@12, 16%@7 m/s. Cm0 unknown ±0.03 (=±6° trim) -> bench measure.
Paste tail_spec_block.py into wingspec. NOTE: used 350 g AUW; recompute CG with 17_power's 272 g and 08 fuselage.
## 08 body — MERGE geometry; CG INTEGRATION ISSUE
6-piece body 38.8 g (+1.9 film), clevis sets incidence (6°, reprint for other), pivots ±22 mm, 2x2 mm shims, drive bay x-30..30 z-42..-12, battery deck x-96..-32 (nose-loaded via head), FC deck x56, 6/4 boom socket z-12. 0 mm³ collisions ±25°.
CG with its assumed 20 g tail @370: 37.9 mm. With 09's real tail (34.2 g @439 incl boom): CG ~55.6 mm (see calc) vs 09 target 30 (limits 20.6-40.3) -> needs ~46 g·... ballast or redesign: move battery further forward (longer neck), shorten boom/tail arm, lighter tail, move FC/ESC forward. Also wing incidence conflict: 09 says wing +4° to boom, 08 builds 6° clevis; 17/v2 sweep may change incidence -> settle after v2 operating point.
## 13 FEA — P3 VALIDATED; P4 FINGERS BROKEN (must redesign)
P3 cruise twist FE 8.0-10.2° (9.9 coupled) vs strip 8.5-12.6 (10.5): OK; strip's station alternation is an artifact (66 mm window) — real twist smooth. LE wrap confirmed (w/o it LE lifts 4.2 mm). P3 first mode 15-17 Hz.
P4 as built: fingers 1-4 hang off base vein torsion (TPU only) -> near-free hinge, tip defl 0.5-1.6 m linear, modes 2.2/3.5/4.9 Hz IN FLAPPING BAND. Bonded rods still 130-210 mm, 5.9 Hz. Base-vein tube over-stiffens.
FIX: P4 redesign — every rod rooted in its own spar boss (fan layout) or moment-carrying hand joint. => Strongly favors GULL-TIP P4 (pointed tip, swept veins rooted at spar bosses like P1-P3), which also suits 12 m/s gull-class flight. Do this in rev D.
## 10 stand — MERGE as tool (out/test_stand/)
2-axis printed stand: TAL220 10 kg (lift, horiz) + TAL220B 5 kg (thrust, vert), 2x Adafruit HX711 #5974 @80 SPS, INA260, ASPD-4525 pitot, Pico logger + goBILDA 5203 19.2:1 crank (PLL), incidence -4..+16 about crank axis. ~$250, 14 h print.
Test: ΔX = X(flap)-X(locked mid-stroke); cruise needs LES fraction s>=0.79; model ΔX 0.38 N (s=0) vs 0.95 (s=1) at 12 m/s. 56-run matrix; car-top 5-12 m/s recommended (box fan shakedown only; CPP tunnel semispan only).
Risk: crank ripple 10-17% -> ~10% bias. Firmware syntax-checked only. Params YP=22, ARM=16 in gen_stand.py — update if body/drive change. Also measures Cm0 (needed by tail).
## 05 washout — MERGE sim option; build via twist jig (after spring-back test)
10° nose-down washout, 0 at collar 1 (X177.5) -> 10° at X458, constant on hand. Cruise 12 m/s: trim inc 6->10.5°, max outer α 17.8->14.1°, stall-free window widens to 10-16°, rod 392->302 MPa. With LES: slowest feasible 10 -> 7.5 m/s (8.5 m/s ±12.5° 3.5 Hz 12.5°: L/W 1.17, T 0.45 vs 0.39 N, 5.1 W). Never closes on normal-force thrust alone. Model v1 only — re-run with v2.
Build: CA jig at step 10 (wedge under P4, shim at collar 2, boss heights 80·sin(wo)). Left/right within 1°. 0 g.
With GULL-TIP P4 (rods rooted at own bosses), washout can keep growing to tip (linear/outer shapes = 7.0-7.5 m/s) -> better.
## 04 root — MERGE PA6-CF fitting + rib (-2.07 g/wing)
Current PETG-CF fitting FAILS new loads (13.5 vs 10.5 MPa allowable; PETG-CF real TDS 35 MPa/2460 MPa, not 45-50/3500; spar pitch torque 0.49/0.89 N·m on knuckle unchecked). Loads: cruise +2.32/-0.90 N·m, gust +4.13/-2.59; pushrod 145/258 N.
Recommended: root_fitting_A16z12_vf50_PA6CF.stl 4.83 g (util 0.90; 1.16 if water-saturated) — or current STL in PA6-CF 5.19 g (util 0.64, 0.83 saturated) = safer. Rib in PA6-CF 3.70 g. Hardened 3 mm dowel pin (pin bending 192/347 MPa). Dry 12 h 80 °C, store sealed. Crank r 5.5 mm for ±20° on 16 mm arm; stroke mechanically limited to ±20° (fitting sized for it).
PA6_CF_DENSITY 1.09e-3. Feathering-bearing yoke concept 11.87 g — not now (06's eccentric yoke is the alternative).
DECISION: use current STL in PA6-CF (5.19 g) for first article (wet margin), vf0.50 later.
## 07 drive — MERGE w/ mass cut
3-stage spur 47.56:1 (PAHT-CF gears; PETG-CF too weak), twin counter-rotating 40T final gears = phase-locked mirrored cranks; T-Motor AS2303 KV1500 long-shaft on 3S, Hobbywing Skywalker 20A V2 mini. Crank 15.04 inboard & 50 below pivot; PIVOTS AT ±40.09 mm (conflicts body ±22); pushrod 50 mm; throws 5.47/8.00/9.17 for ±20/30/35. Cruise: pushrod 147 N, crank 0.79/0.28 N·m, 12.1 W wings, ~20-23 W battery, ~11 min 3S 450. Ripple 23% (flywheel 30 g to 10%).
MASS PROBLEM: drive 138 g (78 printed solid + 60 hw) -> AUW ~400 g with body+tail+avionics. Must cut: infill plates (-8), hollow/lightened gears, tubular stubs, Al pins; target <=90 g. Root fitting at feathering/old points 1.12-1.26x design -> PA6-CF (04) covers.

# ===== LEAD DECISIONS FOR REV D =====
D1 Wing merges: 03 telescoped spar + 14 scarf (X295-310) + keep fillet; 15 FABRIC_GSM 37; 02 'rec' rims; 01 saddle bosses (+ 14 strain-relief ramp where compatible, gel CA at rod roots); 04 root fitting = current shape in PA6-CF (5.19 g) + rib PA6-CF + hardened 3 mm dowel; 14 collars CLAMP 0.03; 01 tip-plug shoulder fix.
D2 P1/P2 rod-root hinge (20/01): evaluate (a) raise global spar axis so channels pass under 6 mm doubler, (b) long aft boss socket/gusset embedding rod root >=10 mm, (c) Kevlar lash. Pick the lightest that meets G1 (equivalent extra rod length <= ~5 mm / 10 g at 100 mm deflects <= 7 mm). Add root spring to twist model.
D3 P4 -> GULL TIP: pointed swept gull tip, every vein rod rooted in its own spar boss (like P1-P3), no fingers; meets planform envelope; mode >= 3x flap freq; washout-compatible to tip.
D4 Washout 10° via jig as documented option; shape may extend to tip with gull P4; verify with model v2.
D5 Aero model v2 (11) into sim as default with v1 toggle; unsteady caveat (12); washout option (05).
D6 Operating point: re-sweep with v2 at real AUW (from integration), incl. washout 0/10 and feathering eccentric; pick first-flight (hand-launch) & cruise points; flag LES dependence. Crank throws must match.
D7 Vehicle: pivots at ±40.09 (drive geometry) -> body re-gen; drive mass cut to <=90 g; V-tail (09); CG target per tail analysis with real masses — restack body (battery forward/neck), avoid ballast; AUW target <= 340 g.
D8 Solar: P1 frame sized for C60 tiles (16) — cells optional; P2 frame optional (skip in rev D unless trivial).
D9 Docs: single rev D build sheet (no contradictions), inspection checklist (14), pause gcode (20), 240 C first layer over fabric (15), hot-needle peg holes (18), coupons first + G1/G2/G3 gates, explicit L templates + L/R emboss.
D10 Regenerate: coupons (18), Bambu 3MF (19), test stand params (10), sim build.
