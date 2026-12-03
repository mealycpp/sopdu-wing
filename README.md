<div align="center">

<img src="docs/assets/banner.svg" alt="SOPDU, the bionic bird" width="100%"/>

<br/>

<a href="https://mealycpp.github.io/sopdu/"><img src="https://img.shields.io/badge/▶_LIVE_SIMULATOR-open_in_browser-d4af37?style=for-the-badge&labelColor=0d1b47" alt="Live simulator"/></a>
<a href="https://mealycpp.github.io/sopdu/trailer.html"><img src="https://img.shields.io/badge/🎬_VIDEO_TOUR-1:50-d85a30?style=for-the-badge&labelColor=0d1b47" alt="Video tour"/></a>
<a href="out/PRINT_GUIDE.md"><img src="https://img.shields.io/badge/🖨️_PRINT_GUIDE-Bambu_P1S-0e7c86?style=for-the-badge&labelColor=0d1b47" alt="Print guide"/></a>

<br/>

![Revision](https://img.shields.io/badge/revision-D-1240e0?style=flat-square)
![Status](https://img.shields.io/badge/status-pre--flight_gates-orange?style=flat-square)
![Competition](https://img.shields.io/badge/NASA_ORBIT-2027-0b3d91?style=flat-square)
![Team](https://img.shields.io/badge/team-GL_725_B_c-6b21a8?style=flat-square)
![Printer](https://img.shields.io/badge/printer-Bambu_Lab_P1S-00ae42?style=flat-square)
![Material](https://img.shields.io/badge/wing-TPU_95A_on_Icarex-d85a30?style=flat-square)
![Rods](https://img.shields.io/badge/veins-1.0_mm_carbon-222b3a?style=flat-square)
![Sim](https://img.shields.io/badge/simulator-three.js-black?style=flat-square&logo=threedotjs)
![Python](https://img.shields.io/badge/generators-Python-3776ab?style=flat-square&logo=python&logoColor=white)
[![License](https://img.shields.io/badge/license-RSCL_Proprietary-b91c1c?style=flat-square)](LICENSE)

**[Watch it](#-watch-it-fly)** · **[At a glance](#-at-a-glance)** · **[What's new](#-what-makes-it-different)** · **[Architecture](#-architecture)** · **[Simulator](#-the-simulator)** · **[Flight status](#-honest-flight-status)** · **[Build it](#-build-it)** · **[Insights](#-insights-from-four-revisions)** · **[Designer](#-designer)** · **[Sponsors](#-sponsors)**

</div>

---

## 🦅 Watch it fly

<table>
<tr>
<td width="50%"><img src="docs/media/sim_wing.gif" alt="Wing simulator: both wings flapping with computed passive twist"/></td>
<td width="50%"><img src="docs/media/sim_aero.gif" alt="Aero view: force arrows, lift and thrust split, chord-section inset"/></td>
</tr>
<tr>
<td align="center"><b>Wing mode</b>: 3D wings with passive twist computed from the real rod layout, five camera views and colour modes for material, twist and α<sub>eff</sub></td>
<td align="center"><b>Aero mode</b>: per-strip force arrows, the lift/thrust split, and a chord-section inset that shows <i>why</i> flapping makes thrust</td>
</tr>
<tr>
<td colspan="2"><img src="docs/media/sim_race.gif" alt="Herring gull vs SOPDU flying side by side under the same air"/></td>
</tr>
<tr>
<td colspan="2" align="center"><b>Bird vs SOPDU</b>: a real herring gull (Pennycuick 2013 data) and SOPDU fly <i>in parallel</i> in the same air with the same model and the same autopilot, with live altitude, airspeed, thrust/drag and power</td>
</tr>
</table>

> [!TIP]
> **Full 1:50 video tour:** [mealycpp.github.io/sopdu/trailer.html](https://mealycpp.github.io/sopdu/trailer.html). **Run the simulator in your browser:** [mealycpp.github.io/sopdu](https://mealycpp.github.io/sopdu/), or just double-click [`sim/index.html`](sim/index.html). It is one file and needs no install.

---

## 📊 At a glance

<div align="center">

| | Metric | Value |
|:-:|---|---|
| 🪶 | **Half-wing mass** (target ≤ 40 g) | **38.1 g** (47.0 g with PA6-CF root parts) |
| 📏 | Half-wing span | 609 mm, gull-tip planform |
| 🦴 | Carbon veins per wing | 21 × ⌀1.0 mm solid rods, cut from 15 uxcell 305 mm bars |
| 🧵 | Membrane | Icarex PC31 ripstop, 37 g/m² |
| 🖨️ | Panels per wing | 4 (P1 to P4), each fits the 256 mm P1S bed |
| 〰️ | Tip first mode | **32.9 Hz** (rev C fingers: 2.2 Hz) |
| ⚖️ | All-up weight (target ≤ 340 g) | **338 g** on 3S 450 mAh |
| 🎯 | CG | 25.0 mm aft of the spar, **no ballast** (band 19.3 to 30.8) |
| 📐 | Static margin | 18.6 % nominal / 13.4 % pessimistic at 11 m/s |
| ⚙️ | Drive | 89.7 g, 47.6:1 three-stage, twin phase-locked cranks |
| 🌬️ | Cruise point | 11 m/s · ±20° · 4.0 Hz · 10° washout · 11.8 min endurance (model) |

</div>

---

## ✨ What makes it different

> [!IMPORTANT]
> **Print-on-fabric with sealed rod channels.** The printer lays TPU 95A veins *directly onto* the ripstop fabric. At **pause 1** (Z 0.4) you lay the fabric down. At **pause 2** (Z 1.6) you drop the 1 mm carbon rods into open 1.2 × 1.2 mm channels. The printer then **roofs every channel with two layers**, sealing the rods in. No glue lines, no sewing, no hand-threading.

<table>
<tr>
<td width="33%" valign="top">

### 🧬 Bird-like structure
TPU veins act like the **rachis of a feather**: stiff in bending where the carbon is, compliant in torsion, so the wing **twists passively** nose-down on the downstroke like a real gull wing.

</td>
<td width="33%" valign="top">

### 🧠 Generative design
The root fitting is **topology-optimized (SIMP)** for the combined flap and lift loads, then re-analysed. It comes out at 5.19 g in PA6-CF, with every non-load-bearing gram removed.

</td>
<td width="33%" valign="top">

### 🔗 Bonded rod roots
A **bond window** unroofs each channel over its spar boss, so epoxy wicks in and ties every rod straight to the carbon spar. It fixes the rod-root "hinge" that rev C had.

</td>
</tr>
<tr>
<td valign="top">

### 🪽 Gull tip
The P4 tip is swept forward and carries five rods, each in its own boss. It replaced the eagle-style slotted fingers, which **resonated at 2 to 5 Hz** in FEA, near the flap frequency.

</td>
<td valign="top">

### 🔩 Telescoped spar
A pultruded 6/4 tube over a 4/2.5 tube, **scarfed** to a 0.2 mm wall. Peak bond shear drops from 22–49 MPa to 4.8 MPa in the model.

</td>
<td valign="top">

### 🔁 Independent wings
Each wing has its **own pivot** (±40.09 mm) and its own crank. Twin counter-rotating cranks are **phase-locked** through the gear train, so there is no single through-rod tying the wings together.

</td>
</tr>
</table>

### Which bird are we mimicking?

**The herring gull** (*Larus argentatus*): 0.705 kg, 1.35 m span, a measured cruise of 13.4 m/s, and a reference wingbeat of about 3.3 Hz (Pennycuick). SOPDU copies its **planform and span class**, and gets with passive structure the **outer-wing twist** that a gull makes with muscle. SOPDU is about half the gull's mass and cruises slower (11 m/s). The tip went from eagle fingers (the first idea) to a gull tip once the vibration analysis ruled the fingers out. The simulator's comparison mode flies a gull built from Pennycuick, Åkesson & Hedenström (2013) next to SOPDU.

---

## 🏗️ Architecture

```mermaid
flowchart LR
    classDef wing fill:#d85a30,stroke:#7a2a10,color:#fff,font-weight:bold
    classDef drive fill:#d4af37,stroke:#8a6d12,color:#0d1b47,font-weight:bold
    classDef body fill:#1240e0,stroke:#0b2a99,color:#fff,font-weight:bold
    classDef ctl fill:#0e7c86,stroke:#09545b,color:#fff,font-weight:bold
    classDef pwr fill:#6b21a8,stroke:#4a1574,color:#fff,font-weight:bold

    BAT["🔋 3S 450 mAh<br/>(neck, forward CG)"]:::pwr --> ESC["ESC 12 A<br/>BLHeli_S"]:::pwr
    ESC --> MOT["T-Motor AS2303<br/>KV1500"]:::drive
    MOT --> GB["3-stage gearbox<br/>47.6 : 1 · PAHT-CF"]:::drive
    GB --> CR["Twin cranks<br/>phase-locked, ±20/25/30°"]:::drive
    CR --> WL["Left wing<br/>pivot −40 mm"]:::wing
    CR --> WR["Right wing<br/>pivot +40 mm"]:::wing
    WL --> P["P1 · P2 · P3 · P4 gull tip<br/>TPU on fabric + 21 rods"]:::wing
    WR --> P
    FC["Matek F411-WSE<br/>+ ELRS EP2"]:::ctl --> ESC
    FC --> SV["2 × ES9051 servos"]:::ctl --> VT["V-tail 35°<br/>TPU fan + ripstop"]:::body
    BODY["PETG-CF lattice chassis<br/>film skin · 6/4 boom"]:::body --- VT
    SOL["☀️ Solar patches<br/>(optional, P1 harness)"]:::pwr -.-> BAT
```

### How a feather panel is printed

```mermaid
flowchart LR
    classDef s fill:#0d1b47,stroke:#d4af37,color:#fff
    classDef p fill:#d4af37,stroke:#8a6d12,color:#0d1b47,font-weight:bold
    A["Load 3MF in<br/>Bambu Studio"]:::s --> B["Base layers<br/>TPU 95A, 228–230 °C"]:::s --> C{{"⏸ Pause 1 · Z 0.4<br/>lay Icarex fabric"}}:::p
    C --> D["Veins print into<br/>the fabric at 240 °C"]:::s --> E{{"⏸ Pause 2 · Z 1.6<br/>drop in 1.0 mm rods"}}:::p
    E --> F["2 roof layers<br/>seal every channel"]:::s --> G["Trim · bond to spar<br/>wick epoxy in windows"]:::s
```

<table>
<tr>
<td width="50%"><img src="docs/assets/bird_iso.png" alt="SOPDU rev D full vehicle"/><br/><sub><b>Rev D vehicle</b>: gull-tip wings, body, V-tail</sub></td>
<td width="50%"><img src="docs/assets/bird_cutaway.png" alt="Cutaway of the body"/><br/><sub><b>Cutaway</b>: gold gears, blue LiPo in the neck, servo deck, avionics shelf</sub></td>
</tr>
<tr>
<td><img src="docs/assets/render_iso.png" alt="Half-wing rev D"/><br/><sub><b>Half-wing rev D</b>: TPU lattice on Icarex, telescoped spar, 21 bonded rods</sub></td>
<td><img src="docs/assets/rod_channel_section.png" alt="Rod channel section"/><br/><sub><b>Sealed rod channel</b>: a 1.0 mm rod in a 1.2 × 1.2 channel, roofed after pause 2</sub></td>
</tr>
<tr>
<td><img src="docs/assets/topopt_root_fitting.png" alt="Topology-optimised root fitting"/><br/><sub><b>Generative design</b>: SIMP topology optimisation of the root fitting, then stress re-check</sub></td>
<td><img src="docs/assets/stand_render.png" alt="Thrust test stand"/><br/><sub><b>Test stand</b>: two-axis load cells to measure lift and thrust (gate G2)</sub></td>
</tr>
</table>

---

## 🎮 The simulator

One self-contained HTML file ([`sim/index.html`](sim/index.html)). It is built from the **same STLs and rod JSONs that you print**, so whatever the simulator shows is the wing on the bed.

| Mode | What it shows |
|---|---|
| 🪽 **Wing simulator** | Both wings flapping in 3D with **passive twist solved from the rod layout**. Views: 3/4, front, tip, top, side. Colours: material, twist, α<sub>eff</sub> with stall warning |
| 🌪️ **Aero view** | Force arrow on every strip, relative-wind particles, **lift/thrust split**, and a chord-section inset you can scrub through the stroke |
| 🎛️ **Design knobs** | Speed, frequency, stroke, root incidence, feathering servo, washout shape, rod diameter per zone, vein pitch, materials, aero model v1/v2, unsteady thrust correction |
| 📈 **Live results** | L/W, T/D, power, twist vs span, forces over the cycle, outer-wing α<sub>eff</sub>, and the full operating-point sweep |
| 🐦 **Bird vs SOPDU** | **Split screen**: a herring gull and SOPDU fly in parallel under the same air, start state, gusts and autopilot, with altitude, airspeed, climb, T/D, power, energy and cost of transport |

<p align="center"><img src="docs/assets/sim_race_frame.png" width="90%" alt="Split-screen gull vs SOPDU"/></p>

> [!NOTE]
> **Model.** A quasi-steady strip model (27 strips × 72 phases) with Leishman–Beddoes-style post-stall and leading-edge-suction (LES) efficiency, plus a Theodorsen/Jones unsteady thrust correction of ×0.75 to 0.95. It is good for **trends and sizing**. Absolute thrust has to come from the bench (gate G2).

---

## 🚦 Honest flight status

> [!WARNING]
> **SOPDU rev D is not flight-cleared yet.** Mass and CG close, but **every operating point depends on leading-edge suction**: with normal-force thrust alone, no point in the sweep reaches thrust ≥ drag. In the closed-loop split-screen run, SOPDU porpoises (T/D 0.75 to 0.88) while the gull holds altitude. That is exactly why the gates exist.

| Gate | Test | Pass criterion | Status |
|:-:|---|---|:-:|
| **G1** | Root stiffness: rod bonded through the window | 10 g at 100 mm deflects **≤ 7.0 mm** (model 5.6–5.8 mm) | ⏳ coupons |
| **G2** | Thrust on the test stand, 6 to 12 m/s, ±20° and ±30° | net thrust **≥ 1.2 × drag** at first-flight speed | ⏳ stand built |
| **G3** | Fabric peel + **20 000** flap cycles on the drive | no delamination, no rod or window crack, no scarf crack | ⏳ |

**Backups already designed in:** a 4.5 Hz throttle point, the ±25° and ±30° crank holes, and a feathering eccentric.

<details>
<summary><b>📉 Operating map (click)</b></summary>
<br/>
<img src="docs/assets/operating_map.png" alt="Operating map"/>
<img src="docs/assets/twist_vs_span.png" alt="Twist vs span"/>
</details>

---

## 🛠️ Build it

```mermaid
flowchart LR
    classDef a fill:#0e7c86,stroke:#09545b,color:#fff
    classDef g fill:#d85a30,stroke:#7a2a10,color:#fff,font-weight:bold
    S1["1 · Coupons<br/>C1–C6"]:::a --> S2["2 · Spar<br/>telescope + scarf"]:::a --> S3["3 · Root parts<br/>PA6-CF + dowel"]:::a --> S4["4 · Print P1–P4<br/>2-pause 3MFs"]:::a --> S5["5 · Panels on spar<br/>bond windows"]:::a --> G1{{"G1"}}:::g --> S6["6 · Drive + body<br/>+ V-tail"]:::a --> G2{{"G2 stand"}}:::g --> G3{{"G3 20k cycles"}}:::g --> F["✈️ Hand launch<br/>10 m/s"]:::a
```

| Step | Read this | Files |
|---|---|---|
| Print the wing panels | [`out/PRINT_GUIDE.md`](out/PRINT_GUIDE.md) | [`out/3mf/`](out/3mf) (ready 3MFs with both pauses), [`out/print/`](out/print) STLs (L & R) |
| Assemble the wing | [`out/BUILD_NOTES.md`](out/BUILD_NOTES.md) · [`out/INSPECTION_CHECKLIST.md`](out/INSPECTION_CHECKLIST.md) | [`out/fabric_templates_letter.pdf`](out/fabric_templates_letter.pdf), [`parts/rod_cut_plan.json`](parts/rod_cut_plan.json) |
| Coupons first | [`out/coupons/TEST_CARDS.pdf`](out/coupons/TEST_CARDS.pdf) | [`out/coupons/stl/`](out/coupons/stl) |
| Vehicle | [`vehicle/VEHICLE_SUMMARY.md`](vehicle/VEHICLE_SUMMARY.md) · [`vehicle/OPERATING_POINT.md`](vehicle/OPERATING_POINT.md) | [`vehicle/stl/print/`](vehicle/stl/print) (drive, body, stand), [`improve/09_tail/print/`](improve/09_tail/print) |
| Rev D changes | [`out/REVD_SUMMARY.md`](out/REVD_SUMMARY.md) | [`improve/MERGE_QUEUE.md`](improve/MERGE_QUEUE.md) |

**Bambu P1S tip:** in the slider the two pauses show as layers **0.60** and **1.80**. That is correct: pause 1 stops after Z 0.4 and pause 2 after Z 1.6.

<details>
<summary><b>🔁 Regenerate everything from source</b></summary>

```bash
pip install numpy scipy trimesh manifold3d shapely matplotlib
bash run_revD_pipeline.sh      # panels, rods, root parts, 3MFs, validation
python3 sim/build.py           # rebuild sim/index.html from the new STLs
python3 sim/validate.py        # JS model vs Python model cross-check
```

Every STL in this repo is produced by a script here, starting from the shared spec in [`wingspec.py`](wingspec.py), where the rev A → D blocks override in order.
</details>

---

## 💡 Insights from four revisions

```mermaid
timeline
    title SOPDU wing: what each revision fixed
    Rev A : TPU-only veins far too soft → carbon rods added
    Rev B : 4 mm spar overstressed → 6/4 doubler : open grooves → closed rod channels
    Rev C : P1 root collided with rib : fabric left the LE spar → notched LE wrap : old 6 m/s ±30° point was stalled → swept
    Rev D : rod roots were hinges → bond window : tip fingers resonated → gull tip : PETG-CF root fails fatigue → PA6-CF : doubler-end bond → scarf
```

<table>
<tr>
<td width="50%" valign="top">

**🔬 What the numbers taught us**
- Stiffness comes from **where the carbon is**, not how much TPU you print. TPU-only veins sagged far too much under flight load.
- A vein is only as stiff as its **root**. A 27 mm free TPU root turned every rod into a hinge.
- **Resonance beats strength.** The fingers were strong enough but would have rung near the 4 Hz flap frequency.
- Glue lines fail at **stress concentrations**. Scarfing the doubler end cut the peak bond shear about 5 to 10 times.

</td>
<td width="50%" valign="top">

**🧭 What it means for flapping flight**
- Thrust lives in the **outer wing**, which plunges fastest. Passive twist is what keeps that part from stalling.
- An operating point that looks fine on lift can still be **thrust-starved**. That is why washout and incidence were re-swept.
- The model's LES term is the **single biggest uncertainty**, and gate G2 measures it directly.
- Running a **real gull in the same model** gives an honest benchmark of how far a printed wing is from nature.

</td>
</tr>
</table>

The 20-track improvement review, from bosses, rims and spar through FEA, fatigue, fabric, solar, power and red team, is in [`improve/`](improve) with every lead decision (D1 to D10) in [`improve/MERGE_QUEUE.md`](improve/MERGE_QUEUE.md).

---

## 🗂️ Repository map

```
sopdu-wing/
├── wingspec.py · run_revD_pipeline.sh   shared spec (rev A→D) and the one-command pipeline
├── parts/        panel generators P1–P4, root topology optimisation, hardware, rod JSONs
├── print3mf/     builds Bambu Studio 3MFs with the two custom pauses
├── out/          ⭐ deliverables: print STLs (L/R), 3MFs, coupons, templates, guides
├── analysis/     passive-twist and spar analyses (rev C/D)
├── coupons/      coupon and test-card generators
├── sim/          🎮 simulator: model.js, build pipeline, validation, index.html
├── vehicle/      drive, body, tail integration, mass/CG, operating points, test stand
├── improve/      20 improvement tracks (01_bosses … 20_redteam) + merge queue
└── docs/         banner, renders, GIFs, video tour
```

---

## 👤 Designer

<table>
<tr>
<td align="center" width="160"><img src="docs/assets/rscl_logo.png" width="110" alt="RSCL seal"/></td>
<td>

**Designed and built by Dr. Mohamed El-Hadedy**, Director of the Reconfigurable Space Computing Lab ([RSCL](https://github.com/mealycpp)), Department of Electrical and Computer Engineering, Cal Poly Pomona

🌐 [recoiot.com](https://recoiot.com) · 🐙 [github.com/mealycpp](https://github.com/mealycpp)

</td>
</tr>
</table>

---

## 🤝 Sponsors

<p align="center">
<img src="docs/assets/sponsors/afrl.png" width="24%" alt="AFRL, Agreement FA8650-24-2-2403"/>
<img src="docs/assets/sponsors/dod.png" width="24%" alt="U.S. DoD, Award W911NF-24-1-0265"/>
<img src="docs/assets/sponsors/neec.png" width="24%" alt="U.S. Navy NEEC, Grant N00174-23-1-0002"/>
<img src="docs/assets/sponsors/onr.png" width="24%" alt="ONR Summer Faculty Research Program"/>
</p>

<p align="center"><sub>RSCL research is supported by the Air Force Research Laboratory (Agreement FA8650-24-2-2403), the U.S. Department of Defense (Award W911NF-24-1-0265), the U.S. Navy NEEC (Grant N00174-23-1-0002) and the ONR Summer Faculty Research Program. Opinions and findings are those of the authors and do not necessarily reflect the views of the sponsors.</sub></p>

---

<div align="center">

**© 2026 Mohamed El-Hadedy and RSCL, Cal Poly Pomona. All rights reserved.**
Released under the [RSCL Proprietary Source-Available License](LICENSE): view, learn and build one for non-commercial education or research, with credit.
No commercial use, redistribution, patent filing or AI training without written permission. Licensing: mealy@cpp.edu

<sub>Designed by Dr. Mohamed El-Hadedy, Director of RSCL · SOPDU, named for the falcon god of ancient Egypt's eastern frontier</sub>

</div>
