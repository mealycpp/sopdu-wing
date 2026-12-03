#!/bin/sh
# reproduce: sh run_all.sh && python3 analyze.py
N=/opt/node22/bin/node
for w in 0 2 4 6 8 10 12; do $N sweep_wo.js sweep lin$w linear $w; done
for w in 4 8 12; do $N sweep_wo.js sweep ell$w elliptic $w; $N sweep_wo.js sweep out$w outer $w; done
