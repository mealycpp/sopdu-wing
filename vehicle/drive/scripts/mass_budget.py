import json, os, math
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, '..')
P = json.load(open(os.path.join(OUT, 'cad_report.json')))['parts']; P.update(json.load(open(os.path.join(OUT, 'cad_gears_report.json')))['parts'])
printed = {k: v['mass_g'] for k, v in P.items()}
st = lambda d, L: 7.85e-3 * math.pi * d * d / 4 * L
cf = lambda d, L: 1.55e-3 * math.pi * d * d / 4 * L
hw = [  # (item, qty, each_g, source)
 ('T-Motor AS2303 KV1500 long shaft', 1, 17.0, 'vendor (T-Motor / ligpower page)'),
 ('Hobbywing Skywalker 20A V2 mini ESC (BEC 5 V 2 A)', 1, 15.0, 'vendor (Hobbywing)'),
 ('12T m0.8 POM pinion, 3 mm bore (RS PRO 521-7231)', 1, 0.5, 'ESTIMATE (vendor mass not listed); steel ServoCity 2303-0003-0012 = 6.8 g'),
 ('684ZZ 4x9x4 (crank stubs x4, pushrod eyes x2, compound-2 x2)', 8, 0.7, 'NSK open 0.63 g + shields (estimate)'),
 ('MR63ZZ 3x6x2.5 (compound-1)', 2, 0.25, 'NSK open 0.20 g + shields (estimate)'),
 ('crank pin, steel dowel 4 x 16', 2, round(st(4, 16), 2), 'computed, steel 7.85'),
 ('aft crank stub, steel dowel 4 x 10', 2, round(st(4, 10), 2), 'computed'),
 ('front crank stub, steel dowel 4 x 19', 2, round(st(4, 19), 2), 'computed'),
 ('compound-2 axle, 4 mm pultruded carbon rod x 42 (steel: 4.1 g)', 1, round(cf(4, 42), 2), 'computed, CF 1.55'),
 ('compound-1 axle, 3 mm pultruded carbon rod x 42', 1, round(cf(3, 42), 2), 'computed'),
 ('wing pivot pins, steel 3 x 42', 2, round(st(3, 42), 2), 'computed'),
 ('horn pins, 2 mm steel x 16 + clips', 2, round(st(2, 16) + 0.05, 2), 'computed'),
 ('frame bolts M2 x 40 aluminium + nut (x4), motor-cage M2 x 22 (x3), motor M2 x 5 (x4)', 1, 3.0, 'ESTIMATE'),
 ('motor/ESC wiring, XT30', 1, 3.0, 'ESTIMATE'),
]
hw_tot = sum(q * e for _, q, e, _ in hw)
pr_tot = sum(printed.values())
batt = ('Tattu 450 mAh 3S 75C (long)', 45.0, 'vendor (Gens Tattu)')
wing_pair = 2 * (45.1 + 6.19 + 4.41)
out = dict(printed=printed, printed_total_g=round(pr_tot, 1), hardware=[dict(item=a, qty=q, each_g=e, total_g=round(q * e, 2), source=s) for a, q, e, s in hw],
           hardware_total_g=round(hw_tot, 1), drive_total_g=round(pr_tot + hw_tot, 1), battery=dict(item=batt[0], g=batt[1], source=batt[2]),
           wings_pair_g=round(wing_pair, 1), AUW_target_g=350.0,
           remaining_for_body_tail_rx_servos_solar_g=round(350 - wing_pair - pr_tot - hw_tot - batt[1], 1))
json.dump(out, open(os.path.join(OUT, 'mass_budget.json'), 'w'), indent=1)
print('printed', round(pr_tot, 1)); [print(' ', k, v) for k, v in sorted(printed.items())]
print('hardware', round(hw_tot, 1)); [print(' ', a, q, e) for a, q, e, _ in hw]
print('drive', out['drive_total_g'], 'battery', batt[1], 'wings', round(wing_pair, 1), 'remaining', out['remaining_for_body_tail_rx_servos_solar_g'])
