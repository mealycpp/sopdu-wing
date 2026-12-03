"""Rev D drive mass budget (vehicle/drive). Printed parts = STL volume x filament density (solid; gears/webs/rods
printed 100 %, plates 1.6 mm are solid at 4 walls). Hardware: computed or sourced as noted. -> ../mass_revD.json"""
import json, os, math
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, '..')
P = json.load(open(os.path.join(OUT, 'cad_report.json')))['parts']; P.update(json.load(open(os.path.join(OUT, 'cad_gears_report.json')))['parts'])
printed = {k: v['mass_g'] for k, v in P.items() if not k.startswith(('standoff', 'motor_tube'))}
st = lambda d, L: 7.85e-3 * math.pi * d * d / 4 * L
al = lambda d, L: 2.81e-3 * math.pi * d * d / 4 * L
cf = lambda do, di, L: 1.55e-3 * math.pi * (do * do - di * di) / 4 * L
hw = [
 ('T-Motor AS2303 KV1500 long shaft (unchanged from 07; 3S)', 1, 17.0, 'vendor, as improve/07_drive'),
 ('ESC 12 A BLHeli_S 2-3S (DYS XSD 12A class) incl. leads/heat-shrink', 1, 3.0, '17_power mass_budget.csv (vendor 1.2 g bare, 3.0 g with leads); x30 peak 9.0 A < 12 A'),
 ('12T m0.8 POM pinion, 3 mm bore', 1, 0.5, 'ESTIMATE (07)'),
 ('684ZZ 4x9x4: crank stubs x4, pushrod eyes x2', 6, 0.7, 'estimate (07)'),
 ('compound-2: 2 x PTFE/bronze 4x9x4 flanged bushings (525 rpm, replaces 684ZZ)', 2, 0.15, 'estimate'),
 ('MR63ZZ 3x6x2.5 (compound-1, 2300 rpm)', 2, 0.25, 'estimate (07)'),
 ('crank pin 7075-T6 4 x 13.2 (double supported web/gear)', 2, round(al(4, 13.2), 2), 'computed 2.81 g/cc'),
 ('aft crank stub 7075-T6 4 x 10 (feather option: 4 x 18 D-flat, +0.2 g)', 2, round(al(4, 10), 2), 'computed'),
 ('front crank stub 7075-T6 4 x 19', 2, round(al(4, 19), 2), 'computed'),
 ('compound-2 axle 4 mm pultruded CF x 42', 1, round(cf(4, 0, 42), 2), 'computed 1.55 g/cc'),
 ('compound-1 axle 3 mm pultruded CF x 42', 1, round(cf(3, 0, 42), 2), 'computed'),
 ('wing pivot pins, hardened steel dowel 3 x 26 (boss-to-boss)', 2, round(st(3, 26), 2), 'computed; 04 hardened 3 mm dowel'),
 ('horn pins 2 mm steel x 16 + clips', 2, round(st(2, 16) + 0.05, 2), 'computed (07)'),
 ('frame standoffs CF tube 4/2 x 38 (M2 through-bolts)', 4, round(cf(4, 2, 38), 2), 'computed'),
 ('motor-spider standoffs CF tube 4/2 x 17.6', 3, round(cf(4, 2, 17.6), 2), 'computed'),
 ('fasteners: 4 x M2x45 Al + nut, 3 x M2x25 Al + nut, 4 x M2x5 steel (motor)', 1, round(4 * (al(2, 45) + 0.10) + 3 * (al(2, 25) + 0.10) + 4 * st(2, 5), 2), 'computed'),
 ('motor-ESC phase leads (XT30 + battery lead counted in power group)', 1, 1.0, 'estimate'),
]
hw_tot = sum(q * e for _, q, e, _ in hw); pr_tot = sum(printed.values())
out = dict(printed=printed, printed_total_g=round(pr_tot, 2), hardware=[dict(item=a, qty=q, each_g=e, total_g=round(q * e, 2), source=s) for a, q, e, s in hw],
           hardware_total_g=round(hw_tot, 2), drive_total_g=round(pr_tot + hw_tot, 2),
           improve07_total_g=138.0, scope_note='same scope as 07 (mechanism + motor + ESC) except XT30/battery lead (~2 g) moved to the power group')
json.dump(out, open(os.path.join(OUT, 'mass_revD.json'), 'w'), indent=1)
print('printed', round(pr_tot, 2), {k: v for k, v in sorted(printed.items())})
for a, q, e, s in hw: print(f'  {q} x {e:5.2f}  {a}')
print('hardware', round(hw_tot, 2), 'DRIVE TOTAL', round(pr_tot + hw_tot, 2))
