"""SOPDU full-vehicle mass budget -> mass_budget.csv (nominal + conservative columns).
Wing numbers from out/validation_revC.json (read-only). Purchased parts from vendor pages (URLs in CSV).
Estimated parts are computed from stated dimensions x density and marked 'estimate'."""
import csv, json, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
V = json.load(open(os.path.join(HERE, '..', '..', 'out', 'validation_revC.json')))['mass']
RHO_CF, RHO_STEEL = 1.55e-3, 7.85e-3          # g/mm^3 (CF as model.js)
tube = lambda od, idd, L: RHO_CF * math.pi / 4 * (od**2 - idd**2) * L
pin = lambda d, L: RHO_STEEL * math.pi / 4 * d**2 * L

half = 45.1                                   # brief; validation_revC.json wing_excl_root = %.2f
rows = []   # (group, item, qty, unit_nom, unit_high, basis, source)
def add(*r): rows.append(r)
add('wing', 'Half-wing rev C.3 (TPU panels, spar, doubler, rods, fabric, collars, adhesive)', 2, half, half,
    'measured-from-CAD: validation_revC.json wing_excl_root %.2f g' % V['wing_excl_root'], 'out/validation_revC.json')
add('wing', 'Root fitting + root rib (PETG-CF, topopt)', 2, V['root_fitting_rib'], V['root_fitting_rib'],
    'measured-from-CAD', 'out/validation_revC.json root_fitting_rib')
add('drive', 'Brushless motor, EMAX RS1306 class (2700 KV for 2S), + 0.6 g leads', 1, 9.6 + 0.6, 18.0,
    'vendor 9.6 g excl. wire (4000KV listing, same can); high = 1806/2204 class if RS1306 overheats with no prop wash', 'https://www.getfpv.com/emax-rs1306b-v2-4000kv-brushless-motor.html')
add('drive', 'Gearbox ~70:1, 3-stage spur (steel/brass final stage, POM others), 6 mini bearings, shafts, CF side plates', 1, 18.0, 28.0,
    'estimate: gears 8, bearings 6x0.5, shafts 1.5, plates 2x1.5 mm CF lightened 5.5; final stage sized for ~1.4 N m crank peak. Cross-check: BirdKit gearbox+motor 88 g for 100 W / 0.5 kg bird, scaled to ~30 W -> ~26 g', 'https://nathan.ornithopter.org/models.gbx.html')
add('drive', 'Crank, 2 pushrods (2 mm CF) + 4 ball links', 1, 4.0, 6.0, 'estimate', '')
add('fuselage', 'Keel / gearbox frame / wing-pivot clevis / battery tray (PETG-CF + CF plate)', 1, 16.0, 24.0,
    'estimate: must react 2 x ~190 N pushrod loads (BUILD_NOTES root-fitting check)', '')
add('fuselage', 'Tail boom CF tube 6/4 x 250 mm', 1, round(tube(6, 4, 250), 2), round(tube(8, 6, 250), 2), 'computed, rho_CF 1.55 g/cc (high: 8/6)', '')
add('fuselage', 'Wing pivot pins steel 3 x 20 mm', 2, round(pin(3, 20), 2), round(pin(3, 20), 2), 'computed, steel 7.85 g/cc', '')
add('fuselage', 'Nose fairing / canopy (foam + film)', 1, 4.0, 8.0, 'estimate', '')
add('tail', 'Tail surfaces 0.035 m^2 (ripstop 31 g/m^2 on 1.0 mm CF rod frame, hinges, horns)', 1,
    round(0.035 * 31 + 1.22e-3 * 900 + 1.5, 2), 8.0, 'computed: fabric 1.09 + 0.9 m rod 1.10 + fittings 1.5', 'wingspec.FABRIC_GSM')
add('tail', 'Tail servo EMAX ES9051 (0.8 kg cm)', 2, 4.1, 4.1, 'vendor', 'https://alofthobbies.com/products/emax-es9051-servo-0-8kg-11-11-oz-in-09-sec-4-1-grams')
add('tail', 'Servo pushrods 0.8 mm CF + Z-bends', 2, 0.5, 0.8, 'estimate', '')
add('avionics', 'Flight controller Matek F411-WSE (ArduPilot/INAV, 2-6S, 5V + servo BEC)', 1, 8.5, 8.5, 'vendor (EOL; F411-WTE successor)', 'https://www.mateksys.com/?portfolio=f411-wse')
add('avionics', 'ESC DYS XSD 12A BLHeli_S 2-3S', 1, 1.2, 3.0, 'vendor (high: with leads/heatshrink)', 'https://www.getfpv.com/dys-xsd-12a-2-3s-esc-blheli-s.html')
add('avionics', 'Receiver ExpressLRS EP2 + antenna', 1, 0.44 + 0.3, 1.0, 'vendor 0.44 g', 'https://www.getfpv.com/happymodel-expresslrs-nano-2-4ghz-ep2-rx.html')
add('avionics', 'GPS + compass Matek M10Q-5883 (optional; needed for logged/autonomous ORBIT flights)', 1, 7.5, 7.5, 'vendor', 'https://www.racedayquads.com/products/matek-sam-m10q-5883-gnss-gps-module')
add('power', 'XT30 connector pair', 1, 1.0, 1.0, 'vendor ~1 g/pair', 'https://www.progressiverc.com/xt30-connectors-2-pairs.html')
add('power', 'Wiring: power leads, servo/signal leads, solar leads across the flap hinge', 1, 4.5, 7.0, 'estimate', '')
add('solar', 'PowerFilm MPT6-75 flexible module, encapsulation stripped (7.3 x 11.4 cm, fits P1 frame 11.5 x 7.0)', 2, 1.7, 1.7,
    'Robo Raven III paper: 1.7 g/module, 50 mA @ 6 V full sun', 'https://doi.org/10.1088/0964-1726/24/6/065042')
add('solar', 'Solar charge controller / MPPT board', 1, 2.0, 3.0, 'estimate', '')
add('misc', 'Fasteners, glue, Velcro strap, heat-shrink', 1, 3.0, 6.0, 'estimate', '')
FEATHER = [('feather', 'Feather servo EMAX ES08MD II (2.0 kg cm @ 6 V) per wing', 2, 12.0, 12.0, 'vendor; torque marginal (see REPORT)', 'https://www.readymaderc.com/products/details/emax-es08mdii-12g-digital-metal-gear-servo'),
           ('feather', 'Feather pitch bearing + horn + link per wing', 2, 2.0, 3.0, 'estimate', '')]
BATT = {450: (29.0, 'https://www.gensace.de/tattu-450mah-2s-75c-7-4v-lipo-battery-pack-with-xt30-plug-long-size-1981.html'),
        650: (43.0, 'https://www.gensace.de/tattu-650mah-2s1p-75c-7-4v-lipo-battery-pack-with-xt30-plug.html'),
        850: (55.0, 'https://www.stefansliposhop.de/akkus/sls-quantum/sls-quantum-30c/sls-quantum-850mah-2s1p-7-4v-30c-60c::1647.html')}

def total(rs, col):
    return sum(r[2] * r[col] for r in rs)
base_nom, base_high = total(rows, 3), total(rows, 4)
f_nom, f_high = total(FEATHER, 3), total(FEATHER, 4)
grp = {}
for r in rows: grp.setdefault(r[0], [0, 0]); grp[r[0]][0] += r[2] * r[3]; grp[r[0]][1] += r[2] * r[4]

with open(os.path.join(HERE, 'mass_budget.csv'), 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['group', 'item', 'qty', 'unit_nominal_g', 'unit_conservative_g', 'line_nominal_g', 'line_conservative_g', 'basis', 'source'])
    for r in rows: w.writerow([r[0], r[1], r[2], r[3], r[4], round(r[2] * r[3], 2), round(r[2] * r[4], 2), r[5], r[6]])
    w.writerow([]); w.writerow(['SUBTOTAL', 'airframe + drive + avionics + solar, no battery, no feathering', '', '', '', round(base_nom, 1), round(base_high, 1)])
    for k, (a, b) in grp.items(): w.writerow(['  group', k, '', '', '', round(a, 1), round(b, 1)])
    w.writerow(['OPTION', 'active root feathering (2 servos + pitch hardware)', '', '', '', round(f_nom, 1), round(f_high, 1)])
    for mah, (m, src) in BATT.items(): w.writerow(['BATTERY', '2S %d mAh LiPo' % mah, 1, m, m, m, m, 'vendor', src])
    w.writerow([]); w.writerow(['AUW', 'config', '', '', '', 'nominal_g', 'conservative_g', 'margin_vs_350_nominal', 'margin_vs_350_conservative'])
    auw = {}
    for mah, (m, _) in BATT.items():
        for fe in (False, True):
            n = base_nom + m + (f_nom if fe else 0); h = base_high + m + (f_high if fe else 0)
            key = '%d%s' % (mah, '+feather' if fe else ''); auw[key] = (n, h)
            w.writerow(['AUW', '2S %d%s' % (mah, ' + feathering' if fe else ''), '', '', '', round(n, 1), round(h, 1), round(350 - n, 1), round(350 - h, 1)])
json.dump({'base_nom': base_nom, 'base_high': base_high, 'feather_nom': f_nom, 'feather_high': f_high, 'groups': grp, 'auw': auw,
           'batt': {k: v[0] for k, v in BATT.items()}}, open(os.path.join(HERE, 'mass_budget.json'), 'w'), indent=1)
print('base nom %.1f high %.1f  feather +%.1f/+%.1f' % (base_nom, base_high, f_nom, f_high))
for k, v in grp.items(): print('  %-9s %6.1f %6.1f' % (k, *v))
for k, v in auw.items(): print('AUW %-14s %6.1f %6.1f' % (k, *v))
