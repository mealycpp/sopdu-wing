#!/bin/sh
# refinement below the main grid's lower edge (stroke 10-20, f 2.5-4, incidence 4-18 by 0.5), V 7-10
N=/opt/node22/bin/node
export GRIDJSON='{"V":[7,7.5,8,8.5,9,9.5,10],"amp":[10,12.5,15,17.5,20],"f":[2.5,2.75,3,3.25,3.5,3.75,4],"alpha":[4,4.5,5,5.5,6,6.5,7,7.5,8,8.5,9,9.5,10,10.5,11,11.5,12,12.5,13,13.5,14,14.5,15,15.5,16,16.5,17,17.5,18]}'
for w in 0 4 6 8 12; do $N sweep_wo.js sweep rlin$w linear $w; done
for w in 8 12; do $N sweep_wo.js sweep rout$w outer $w; done
for w in 6 10 14; do /opt/node22/bin/node sweep_wo.js sweep rout$w outer $w; done
GRIDJSON=... (same grid with V 6.5 added): for w in 4 6 8 10; do node sweep_wo.js sweep rhand$w hand $w; done
X0=177.5: for w in 8 10 12; do node sweep_wo.js sweep rhandc1_$w hand $w; done
X0=40: for w in 10 12 14; do node sweep_wo.js sweep rhandr_$w hand $w; done
