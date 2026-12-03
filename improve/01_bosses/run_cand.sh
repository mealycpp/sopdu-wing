#!/bin/bash
# usage: BOSS_CFG='{...}' ./run_cand.sh
cd /home/rscl/sopdu-wing/improve/01_bosses
for n in 1 2 3 4; do python gen_P$n.py 2>&1 | grep -v "^notes" | sed "s/^/  /" ; done
