#!/bin/bash
# usage: run_variant.sh <preset|json>  -> gen/out_<name>/ (P1..P4 STL, *_rods.json, previews, revC_panels.json)
set -e
cd /home/rscl/sopdu-wing/improve/02_rims/gen
export RIMS_VARIANT="$1"
for p in P1 P2 P3 P4; do python gen_$p.py > /dev/null; done
python check_revC_panels.py
