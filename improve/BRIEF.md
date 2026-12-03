# SOPDU wing — improvement round (20 agents)
Project: SOPDU "bionic bird" flapping-wing robot (NASA ORBIT 2027 student entry, Cal Poly Pomona RSCL).
~1.26 m span, ~350 g target AUW. Current design rev C.3 in /home/rscl/sopdu-wing:
- wingspec.py (shared spec, rev blocks A..C.3 — later blocks override), parts/ (generators gen_P1..P4.py, panel_lib.py,
  gen_root.py, gen_hardware.py, topopt.py, STLs, P*_rods.json, rod_cut_plan.json, revC_panels.json, revC_rigid.json),
  analysis/ (sanity.py, final.py, revC_twist.py + json: quasi-steady flapping strip model with passive twist),
  sim/ (model.js = validated JS port of the model, index.html simulator, sweep.js, SWEEP.md),
  out/ (BUILD_NOTES.md, PRINT_GUIDE.md, ANALYSIS.md, validation_revC.json, print files, templates, renders).
- Wing: TPU 95A vein lattice printed on a Bambu Lab P1S (256 mm bed) directly onto ripstop (pause 1 Z 0.4), uxcell 1.0 mm
  solid carbon rods dropped into enclosed channels at pause 2 (Z 1.6), 4/2.5 carbon spar + 6/4 doubler to X 310,
  PETG-CF topology-optimized root fitting + rib, snap collars, fabric leading-edge wrap. 22 rods/wing, 15 bars/wing.
- Half-wing 45.1 g (target 40). Recommended cruise from sim sweep: 12 m/s, ±20° stroke, 3.5 Hz, 6° incidence (L/W 1.31,
  stall-free; thrust > drag only with leading-edge-suction estimate). Old 6 m/s/±30° point is stalled.
RULES FOR EVERY AGENT:
- READ-ONLY on everything outside your own folder /home/rscl/sopdu-wing/improve/<your folder>/. Never edit shared files.
  If you need to modify a generator, copy it into your folder and run the copy (import wingspec via sys.path but write your
  own overrides locally).
- Python has cadquery, trimesh, manifold3d, shapely, numpy, scipy, matplotlib; node at /opt/node22/bin/node.
- Quantify. Honest limits. No fake data; if you look things up on the web, cite sources in your report.
- Deliver in your folder: REPORT.md (≤ 1 page summary on top: recommendation, numbers, effort, risk; then details), plus files.
- Final reply: 6-10 lines: recommendation, key numbers, files, whether it's ready to merge (and exactly what to change).
