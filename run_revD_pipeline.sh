#!/bin/bash
# Rev D wing pipeline (wing integrator). Run from anywhere: bash /home/rscl/sopdu-wing/run_revD_pipeline.sh
set -e
R=/home/rscl/sopdu-wing
cd $R/parts
for p in 1 2 3 4; do python3 gen_P$p.py > /tmp/gen_P$p.log; tail -1 /tmp/gen_P$p.log | cut -c1-160; done
python3 gen_hardware.py > /tmp/gen_hw.log
python3 check_revC_panels.py > /tmp/check_panels.log
python3 rod_cut_plan.py > /tmp/rod_cut.log
python3 le_wrap_section.py > /tmp/le_wrap.log
cd $R
python3 analysis/revD_twist.py > /tmp/revD_twist.log
python3 assemble_revB.py > /tmp/assemble.log
python3 render_revB.py > /tmp/render.log 2>&1
python3 make_print_prep.py > /tmp/mpp.log
python3 sim/build.py | tail -2
python3 sim/validate.py | tail -1
python3 analysis/revD/wing_mass_props.py ${FINAL:+--final} > /tmp/massprops.log
cd $R/coupons && python3 gen_coupons.py > /tmp/coupons.log && python3 make_templates.py > /dev/null && python3 make_cards.py | tail -1
echo PIPELINE OK
