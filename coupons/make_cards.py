"""One-page test card per coupon (US Letter) -> TEST_CARDS.pdf (+ the 2 template pages appended)."""
import json, os
from reportlab.lib.pagesizes import letter
from reportlab.lib.units import mm
from reportlab.lib import colors
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import (SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, Image, PageBreak,
                                KeepTogether)
from pypdf import PdfReader, PdfWriter

HERE = '/home/rscl/sopdu-wing/out/coupons'
G = json.load(open(f'{HERE}/coupons.json'))
H1 = ParagraphStyle('h1', fontName='Helvetica-Bold', fontSize=12.5, leading=15, textColor=colors.HexColor('#1b2a49'))
SUB = ParagraphStyle('sub', fontName='Helvetica', fontSize=7.6, leading=9.4, textColor=colors.HexColor('#444444'))
H2 = ParagraphStyle('h2', fontName='Helvetica-Bold', fontSize=8.6, leading=10.5, spaceBefore=3, spaceAfter=1,
                    textColor=colors.HexColor('#8a6d1d'))
B = ParagraphStyle('b', fontName='Helvetica', fontSize=7.6, leading=9.3)
T = ParagraphStyle('t', fontName='Helvetica', fontSize=7.1, leading=8.6)
TB = ParagraphStyle('tb', parent=T, fontName='Helvetica-Bold')


def t(name):
    return G[name]['est_print_min']


def bullets(items):
    return [Paragraph('&bull;&nbsp;' + s, B) for s in items]


def pf_table(rows):
    data = [[Paragraph('Check', TB), Paragraph('PASS', TB), Paragraph('FAIL &rarr; action', TB)]]
    data += [[Paragraph(a, T), Paragraph(b, T), Paragraph(c, T)] for a, b, c in rows]
    tb = Table(data, colWidths=[44 * mm, 62 * mm, 82 * mm], repeatRows=1)
    tb.setStyle(TableStyle([('GRID', (0, 0), (-1, -1), 0.3, colors.grey),
                            ('BACKGROUND', (0, 0), (-1, 0), colors.HexColor('#e9e4d4')),
                            ('VALIGN', (0, 0), (-1, -1), 'TOP'),
                            ('TOPPADDING', (0, 0), (-1, -1), 1.5), ('BOTTOMPADDING', (0, 0), (-1, -1), 1.5)]))
    return tb


def img(name, h=58):
    p = f'{HERE}/png/{name}.png'
    from PIL import Image as PI
    w, hh = PI.open(p).size
    return Image(p, width=h * mm * w / hh, height=h * mm)


PANEL = ('Bambu Studio: the PRINT_GUIDE A.2 TPU process unchanged (0.20 layers incl. first, 0.45 lines, Arachne, '
         '2 walls, 2/2 shells, 100 % infill, 30/40 mm/s, &le; 3.5 mm&sup3;/s, 225-230 &deg;C, bed 35-45 &deg;C textured PEI, '
         'fan off for 3 layers, no supports, no brim; <b>first layer after pause 1 at 240 &deg;C, 15-20 mm/s, fan off</b>, back to 228 &deg;C at Z 1.0 (15)), dried TPU 95A from the external spool, door open. '
         'Import the STL as-is (already centred on the bed with its fabric sheet).')
story = []
footer = ('Times are estimates from a per-layer model of the slicer settings (not a Bambu Studio slice), &plusmn;30 %, '
          'excluding heat-up/homing (~4-6 min) and the time you spend at pauses. All geometry from wingspec <b>rev D</b> via '
          'parts/panel_lib.py; generator coupons/gen_coupons.py (files in out/coupons/).')

# ---------------------------------------------------------------- C1
g = G['C1_channels']
story += [Paragraph('C1 &middot; Channel coupon: rod drop-in, nozzle clearance, roof bridging', H1),
          Paragraph(f"stl/C1_channels.stl &middot; TPU 95A &middot; {g['mass_g']} g &middot; est. {t('C1_channels')} min "
                    f"&middot; 68 x 71 mm &middot; <b>pause 1 Z 0.4</b> (slider 0.60) fabric, <b>pause 2 Z 1.6</b> "
                    f"(slider 1.80) rods &middot; fabric: template p.1", SUB),
          img('C1_channels', 52),
          Paragraph('What it is', H2),
          Paragraph('Three panel veins (2.1 wide, top 2.0) at the 22 mm pitch with the closed channel 1.2 x 1.2 '
                    '(floor Z 0.4 on the fabric, walls one 0.45 line, 2 roof layers), each 60.5 long for a <b>60.0 mm</b> '
                    'sample rod. Rev D: every root sits in an open-top <b>saddle boss</b> (3.5 / 4.0 long, aft gusset) and the '
                    'channel is <b>unroofed over the boss (D2 bond window)</b>: a 1.2 slot runs from the rod up into the bore, '
                    'so the spar later sits right above the rod root and wicked epoxy bonds rod to spar. Vein A: 6 mm-doubler '
                    'boss (P1/P2, rod root at Y 1.13 just behind the axis); veins B, C: 4 mm-tube bosses (P3/P4, rod root '
                    'under the bore). Rim 0.9 x 0.8, LE strip 0.9 x 0.8, fabric at Z 0.4 as on a panel.', B),
          Paragraph('Prepare', H2)]
story += bullets([PANEL,
                  'Cut 3 rods 60.0 &plusmn; 0.3 from a uxcell 1.0 bar; measure each with calipers at 3 points and put the '
                  '<b>fattest</b> (up to 1.05) in vein C. Cut the fabric on the template; fold line on the front edge of '
                  'the LE strip base, boss feet in the notches, tape only the tongue front edge and the 10 mm margin.'])
story += [Paragraph('Pass / fail', H2), pf_table([
    ('Pause 2: rod drop-in', 'Each rod drops in root-first into the slot inside its boss and lies on the fabric floor '
     'with light finger pressure; walls intact; a 1.2 drill shank enters every slot.',
     'Rod rides on the walls: check wall line width 0.45/flow (walls fat), rod dia. If walls are right and 1.05 rods still '
     'bind: CHANNEL_CLEAR 0.20 &rarr; 0.30 (but depth becomes 1.4: pause 2 Z 1.8, vein top 2.2, +TPU mass).'),
    ('Pause 2: nozzle clearance', 'Steel rule laid across each vein rests on both wall tops and does not rock on the '
     'rod; no rod end visible above the slot from the side (torch).',
     'Rod proud: fabric > 0.1 mm thick or wrinkled under the channel, or rod > 1.05: use thinner fabric / another bar. '
     'Never resume with a proud rod (nozzle drags it).'),
    ('Resume: first roof layer', 'Nozzle passes without clicking; no rod pulled, no TPU smear on rods.',
     'Abort. Re-check Z-offset was not changed and pause 2 marker is between 1.60 and 1.80.'),
    ('Roof bridging', 'Roof closed along all 3 veins, no rod visible, top flat to &plusmn; 0.1 (calipers 2.0). Cut vein B '
     'across mid-length with flush cutters: 2 roof layers continuous, channel floor = fabric.',
     'Holes/strings: fan 60 % and bridge speed 20 mm/s for the 2 roof layers (PRINT_GUIDE troubleshooting), reprint.'),
    ('Rod capture', 'Shake: no rattle; rods cannot be pushed out of either end; flex the coupon: no wall split.',
     'Wall split: walls starved (check flow, line width), reprint before any panel.'),
    ('Membrane bond', 'Pinch-flex the fabric bays: fabric stays attached to rim, strip and veins.',
     'Run C2 (peel) and fix the bond first.'),
    ('Bond windows (rev D)', 'Each window is open from the rod up into the bore over the whole boss; the rod root is '
     'visible from above; no TPU strings across the slot; the walls either side of the slot are complete.',
     'Strings: pick them out with a needle before the epoxy step. Slot closed: check the slicer kept the window '
     '(re-import the STL, no "close holes").')])]
story += [Spacer(1, 2), Paragraph(footer, SUB), PageBreak()]

# ---------------------------------------------------------------- C2
g = G['C2_peel']
story += [Paragraph('C2 &middot; Fabric bond peel coupon (TPU strip on fabric, 25 mm wide)', H1),
          Paragraph(f"stl/C2_peel.stl &middot; TPU 95A &middot; {g['mass_g']} g &middot; est. {t('C2_peel')} min &middot; "
                    "2 strips 25 x 50 x 0.8 (1 and 2 ID dots on the tab) &middot; <b>pause 1 Z 0.4</b> (slider 0.60) "
                    "&middot; fabric: template p.2 (70 mm tail to +X)", SUB),
          img('C2_peel', 46),
          Paragraph('What it is', H2),
          Paragraph('The rim / LE-strip section of every panel: 0.4 TPU | fabric | 0.4 TPU, 25 mm wide like the DIN 53530 '
                    'strips used for printed TPU on woven fabric (Kozior et al., 120 x 25 x 0.8 mm, 100 mm/min). 10 mm clamp '
                    'tab + 40 mm test length; the fabric runs on as a free 70 mm tail. Use the same fabric roll and the same '
                    'face up as the panels.', B),
          Paragraph('Procedure (no test machine; dead weight or luggage scale)', H2)]
story += bullets([
    'Wait 24 h. Cut the fabric between the strips and trim it flush with each strip edge (razor along the TPU) so the '
    'tail is exactly 25 mm wide. Mark the strip every 10 mm from the tail end.',
    'Stick the strip, bed face down, onto a stiff board with double-sided carpet tape over its whole length. Clamp the board <b>vertical</b>, tail end up. Fold the tail back down over the strip '
    '(180&deg; peel) and clip a cup to it with a binder clip.',
    'Load in steps: start at 200 g, add 100 g (water) every 30 s. Peel load = the mass at which the front runs &ge; 5 mm '
    'in 30 s, read between the 10 and 40 mm marks (ignore the start peak). Or pull the tail with a digital luggage scale '
    'at about 1-2 mm/s and read the steady value. F/b [N/mm] = mass [kg] x 9.81 / 25.',
    'Look at both faces after peeling: fibres or fuzz left in the TPU = mixed/cohesive (good); clean weave imprint = '
    'adhesive release (bad).'])
story += [Paragraph('Pass / fail (both strips)', H2), pf_table([
    ('Peel strength', '<b>&ge; 0.4 N/mm</b> (&ge; 1.02 kg hanging), or the fabric tears first.',
     '0.2-0.4 N/mm (0.51-1.02 kg): marginal. Add PRINT_GUIDE step 11 (light 3M 77 mist) or 235 &deg;C for the first '
     'layer after pause 1, reprint C2. &lt; 0.2 N/mm (&lt; 0.51 kg): do not print panels.'),
    ('Failure surface', 'Fibres in the TPU over &ge; 80 % of the peeled length.',
     'Clean release: wrong fabric face (coating) up, damp TPU, fabric lifted at the pause, or spray film too thick. '
     'Flip the fabric face and reprint.'),
    ('Strip to strip', 'The two strips within 30 % of each other.', 'Scatter: fabric not flat/tensioned at the pause; '
     're-tension and reprint.'),
    ('Print', 'No fabric drag on the first pass after the pause; strips 0.8 &plusmn; 0.1 thick.',
     'Drag: PRINT_GUIDE step 13 (re-tape, thinner fabric).')]),
    Spacer(1, 2),
    Paragraph('Why 0.4 N/mm: a 44 mm membrane bay at 177 Pa with 1.1 mm sag (wingspec rev C.1) carries a line tension '
              'T = pL&sup2;/8f = 0.039 N/mm; 0.4 N/mm is 10x that for peel concentration at rims, flutter and fatigue, '
              '0.2 N/mm is the 5x floor. These are engineering-judgement margins, not a qualified allowable.', SUB),
    Paragraph(footer, SUB), PageBreak()]

# ---------------------------------------------------------------- C3
g4, g6 = G['C3_boss_bore_4mm'], G['C3_boss_bore_6mm']
story += [Paragraph('C3 &middot; Boss / bore coupon: 4 mm tube and 6 mm doubler slip fit', H1),
          Paragraph(f"stl/C3_boss_bore_4mm.stl ({g4['mass_g']} g, est. {t('C3_boss_bore_4mm')} min) and "
                    f"stl/C3_boss_bore_6mm.stl ({g6['mass_g']} g, est. {t('C3_boss_bore_6mm')} min) &middot; TPU 95A "
                    "&middot; <b>no fabric, no pause</b> &middot; 3 pieces each", SUB),
          img('C3_boss_bore_4mm', 50),
          Paragraph('What it is', H2),
          Paragraph('The rev D panel boss (01): keyhole base (45&deg; V under the ring, foot to Z 2.0), wall 1.2, aft '
                    'gusset (2.0 doubler / 1.0 tube) and an <b>open-top saddle</b> cut at the spar axis + 1.2 / + 1.0 (wraps '
                    '225&deg; / 236&deg;, 0.23 / 0.25 mm snap), 3.5 (doubler) / 4.0 (tube) long, spar axis Z 4.4. Front piece: '
                    '3 <b>spec</b> bosses coaxial at 22 mm pitch joined by the LE strip, vein stubs and a back bar. Back pieces: '
                    'ladder bosses, bore <b>spec - 0.10</b> (1 dot) and <b>spec + 0.10</b> (3 dots). Spec bore = tube + 0.25: '
                    '4.25 / 6.25.', B),
          Paragraph('Prepare', H2)]
story += bullets([PANEL,
                  'Offcuts &ge; 80 mm of the 4/2.5 spar tube and of the 6/4 doubler (or doubler epoxied on a 4 mm tube). '
                  'Measure both ODs with calipers and write them on the card. Do not ream or drill the bores.'])
story += [Paragraph('Pass / fail (each tube size)', H2), pf_table([
    ('Saddle as printed', 'Saddle lips clean and complete, no strings; drill shank 4.2 (6.2) lies in the spec saddle.',
     'Strings: pick out; lips missing: check Arachne kept the 1.2 wall.'),
    ('Spec, single boss', 'Tube snaps in from the top (or slides in) by hand, &le; 5 N (kitchen scale &le; 500 g), '
     'boss turns on the tube with the fingers, no split at the lips or the V.',
     'Too tight / splits: if spec + 0.10 passes, sleeve_bore offset 0.25 &rarr; 0.35 (new wingspec block, regenerate '
     'panels).'),
    ('Spec, no slop', 'Hold the boss, wiggle the tube 30 mm out: play &lt; 0.5 mm; tube does not fall through under its '
     'own weight.', 'Loose: if spec - 0.10 also passes the 5 N test, offset 0.25 &rarr; 0.15.'),
    ('3-boss coaxial row', 'Tube goes through all 3 bosses in one push (&le; 5 N), row lies flat on the table with the '
     'tube in.', 'Single boss passes but the row binds: bed not flat / part warped; check the bed, re-level; '
     'panels have up to 7 bosses in a row.'),
    ('Ladder bracket', 'spec - 0.10 tighter than spec, spec + 0.10 looser (the ladder brackets the right fit).',
     'All three the same: the bore is not printing to size (check flow / Arachne); fix before panels.'),
    ('Saddle CA torque (01, 4 mm)', 'Gel-CA one spec saddle boss to a 4/2.5 stub, 24 h. Clamp the stub, hang '
     '<b>225 g at 100 mm</b> on a lever bonded to the boss foot (0.22 N&middot;m = 3 MPa on the bond): no rotation in 60 s.',
     'Slips: use flexible epoxy on the tube bosses, repeat; still fails: tube bosses back to 6 mm long (BOSS_LEN_TUBE 6.0).')]),
    Spacer(1, 2),
    Paragraph('On the wing the bosses are CA\'d to the spar, so the slip fit only has to go on without tearing and leave '
              'a gap CA can fill (&lt; 0.3 mm radial).', SUB),
    Paragraph(footer, SUB), PageBreak()]

# ---------------------------------------------------------------- C4
g4, g6 = G['C4_wrap_4mm'], G['C4_wrap_6mm']
story += [Paragraph('C4 &middot; Leading-edge wrap mini-coupon with notched flap', H1),
          Paragraph(f"stl/C4_wrap_4mm.stl ({g4['mass_g']} g, est. {t('C4_wrap_4mm')} min; flap {g4['geometry']['flap_w']} mm) "
                    f"and stl/C4_wrap_6mm.stl ({g6['mass_g']} g, est. {t('C4_wrap_6mm')} min; flap "
                    f"{g6['geometry']['flap_w']} mm) &middot; TPU 95A &middot; <b>pause 1 Z 0.4</b> (slider 0.60) "
                    "&middot; fabric: template p.1", SUB),
          img('C4_wrap_4mm', 50),
          Paragraph('What it is', H2),
          Paragraph('A 72 mm bay with two bosses 44 mm apart (the longest P3 tongue, 36 mm) and a collar notch at the '
                    'outboard end; fold line = front of the LE strip; flap = wingspec.wrap_flap_w (wrap loop 16.4 / 21.6 '
                    '+ 6 mm bond land), notched boss + 1 mm and collar + 1 mm each side. Print the 4 mm one first (tighter '
                    'radius, P3/P4); the 6 mm one checks P1/P2.', B),
          Paragraph('Procedure', H2)]
story += bullets([PANEL + ' Tape only the outer 3-4 mm of each tongue, &ge; 15 mm in front of the fold line.',
                  'After the print: slide onto a tube offcut (&ge; 90 mm), optionally snap a C5 collar into the collar '
                  'notch, then wrap exactly as BUILD_NOTES 9.9 steps 2-5 with the adhesive you will use on the wing '
                  '(3M 77 or Fabri-Tac). Weigh before and after the wrap (0.01 g scale). Cure 24 h.'])
story += [Paragraph('Pass / fail', H2), pf_table([
    ('During the print', 'Tongues stay flat; the nozzle only travels over them; boss feet print inside the notches; '
     'nothing printed onto a tongue.', 'Tongue lifted into the strip: more tape at the tongue front, thinner fabric, '
     'flatter lay; on panels this is a scrap.'),
    ('Wrap length', 'Each tongue goes under, round and over the spar and lands on the LE strip top with a bond land '
     '&ge; 5 mm (design 6).', 'Short: measure the real loop with a paper strip and report it: WRAP_BOND_LAND or the '
     'wrap_loop_len model needs correcting before panel templates are cut.'),
    ('Seal', 'Against a lamp, no daylight under or over the spar between the bosses; no wrinkle &gt; 1 mm across a tongue.',
     'Roll tighter from mid-tongue outward; more adhesive on the spar.'),
    ('Notch edges / short tongues', 'The 6 mm end tongues and the notch corners stay down; collar seat free of fabric.',
     'Corners lift: thin CA tack (step 5); consider 0.5 mm smaller notch clearance.'),
    ('Durability', 'Hold the tube, wave the coupon &plusmn;30&deg; at about 3-4 Hz for 60 s (~200 cycles): no lifting or '
     'fraying &gt; 1 mm; thumbnail at a tongue corner does not lift it.', 'Lifting: change adhesive (Fabri-Tac vs 77) and '
     'repeat; fraying: hot-knife the notch edges when cutting.'),
    ('Mass', 'Glue added &le; 0.03 g on this coupon (wing allowance 0.1 g for 9539 mm&sup2; of flap).',
     'Heavier: lighter spray; record the number for the mass budget.')]),
    Spacer(1, 2), Paragraph(footer, SUB), PageBreak()]

# ---------------------------------------------------------------- C5
ga, gb = G['C5a_collars_PETGCF'], G['C5b_peg_pads_TPU']
story += [Paragraph('C5 &middot; Snap collar + peg fit coupon', H1),
          Paragraph(f"stl/C5a_collars_PETGCF.stl (PETG-CF, {ga['mass_g']} g, est. {t('C5a_collars_PETGCF')} min, hardened "
                    f"nozzle) + stl/C5b_peg_pads_TPU.stl (TPU, {gb['mass_g']} g, est. {t('C5b_peg_pads_TPU')} min, "
                    "<b>pause 1 Z 0.4</b>, fabric: template p.2)", SUB),
          img('C5a_collars_PETGCF', 34), img('C5b_peg_pads_TPU', 34),
          Paragraph('What it is', H2),
          Paragraph('C5a: the release collars from parts/gen_hardware.collar() printed as out/print/collar_* (inboard face '
                    'down, pegs horizontal). Left to right: 4 mm collar with radial clamp <b>0.0 / 0.03 (rev D spec, 14) / 0.075 (rev C)</b> '
                    '(bore 4.00 / 3.94 / 3.85), then the 6 mm doubler collar 1 at spec (bore 5.94). <b>Mark them with a paint '
                    'pen 1-4 as they come off the plate.</b> C5b: the panels\' peg pads (hull of two R1.65 discs round the '
                    'holes, 0.8 tall, fabric at Z 0.4) with their edge rim and a handle. O = outboard-panel pad (bottom of '
                    'the stack), I = inboard-panel pad (top). Hole ladder: 1 dot 1.4, 2 dots <b>1.5 (spec)</b>, 3 dots 1.6; '
                    '4 dots = a second spec pair for the 6 mm collar.', B)]
story += [Paragraph('Pass / fail', H2), pf_table([
    ('Collar snap (4 mm, 3 variants)', 'Snaps on a 4 mm offcut by thumb, no crack/whitening; holds axially with the tube '
     'vertical and 200 g hung on the tab; off and on 3 times without cracking. Pick the tightest variant that passes.',
     'Spec cracks: COLLAR_CLAMP 0.03 &rarr; 0.0 (wingspec). Spec slides under 200 g and 0.075 passes without cracking: COLLAR_CLAMP &rarr; 0.075.'),
    ('Pegs as printed', 'Both pegs on every collar complete: shank, barb step, cone; drop flat on the bed side.',
     'Broken/stringy pegs: PETG-CF 250-260 &deg;C dry filament, slower outer wall; reprint.'),
    ('Fabric over the holes', 'Record it: the fabric spans every 1.5 hole (it is laid over the whole sheet). Press a spec '
     'collar\'s pegs through an O2 pad: do they pierce it cleanly?', 'Pegs do not pierce / tear the fabric: pierce each '
     'hole from the top with a hot needle (&le; 1.2 mm) before assembly (rev D BUILD_NOTES: always done).'),
    ('Peg stack (O then I)', 'O and I pads go down flat on the tab (no gap &gt; 0.2), barb clicks over the I pad; pads '
     'do not lift when inverted and shaken or with 100 g pulled on the I handle; no torn hole wall.',
     'Pick the hole size from the ladder: 1.5 too tight (wall tears / peg shears) and 1.6 passes &rarr; COLLAR_PEG_D 1.6; '
     'loose and 1.4 passes &rarr; 1.4.'),
    ('6 mm collar (4 dots)', 'Same snap and stack tests on a 6 mm doubler offcut.', 'As above, collar 1 only.')]),
    Spacer(1, 2),
    Paragraph('Order for the whole set (TPU coupons on one spool, then swap to the hardened nozzle for C5a): C3 4/6 &rarr; '
              'C2 (both fabrics) &rarr; C1 &rarr; C6 6/4 &rarr; C4 4/6 &rarr; C5b, C5a. Print a panel only when C1, C2, C3, C4 '
              'and <b>C6 (gate G1)</b> for that panel\'s tube size pass.', SUB),
    Paragraph(footer, SUB), PageBreak()]

# ---------------------------------------------------------------- C6 (rev D, new): gate G1
g6, g4 = G['C6_G1_root_6mm'], G['C6_G1_root_4mm']
story += [Paragraph('C6 &middot; G1 root-stiffness coupon (gate G1, rev D bond window)', H1),
          Paragraph(f"stl/C6_G1_root_6mm.stl ({g6['mass_g']} g, est. {t('C6_G1_root_6mm')} min) and stl/C6_G1_root_4mm.stl "
                    f"({g4['mass_g']} g, est. {t('C6_G1_root_4mm')} min) &middot; TPU 95A &middot; <b>pause 1 Z 0.4</b> fabric strip, "
                    f"<b>pause 2 Z 1.6</b> one rod cut to <b>{g6['geometry']['rod_cut_mm']} mm</b> (6) / "
                    f"<b>{g4['geometry']['rod_cut_mm']} mm</b> (4) &middot; fabric: template p.3", SUB),
          img('C6_G1_root_6mm', 50),
          Paragraph('What it is', H2),
          Paragraph('One panel vein rooted in a rev D saddle boss with its bond window, plus a dummy boss 22 mm away so the '
                    'coupon sits on a tube stub. Two bumps on the vein mark the load point, <b>100 mm aft of Y0</b> '
                    '(Y0 = 3.5 mm behind the spar axis, the strip model\'s vein root). The 6 mm coupon checks the P1/P2 roots '
                    '(red-team finding #2: the rev C.3 roots there were hinges), the 4 mm one the P3/P4 roots.', B),
          Paragraph('Procedure', H2)]
story += bullets([PANEL,
                  'Snap the coupon onto a &ge; 40 mm stub of the real tube (6/4 pultruded / 4/2.5 pultruded), boss gel-CA as on the '
                  'wing. Wick thin laminating epoxy into the window from the aft port until it shows at the front of the slot; '
                  'cure 24 h at room temperature (as BUILD_NOTES step 12).',
                  'Clamp the stub in a vice, vein horizontal, fabric side down. Zero a dial gauge or a steel rule at the load '
                  'point, hang <b>10.0 g</b> on a thread loop between the bumps, read after 10 s; remove; repeat 3 times.'])
story += [Paragraph('Pass / fail', H2), pf_table([
    ('G1 deflection', f"<b>&le; 7.0 mm</b> (model, bonded window: {g6['geometry']['predicted_defl_mm']['bonded_window']} / "
     f"{g4['geometry']['predicted_defl_mm']['bonded_window']} mm; ideal clamp {g6['geometry']['predicted_defl_mm']['ideal_clamp']} mm).",
     f"&gt; 7.0: the window is dry or the bond failed (TPU-only root: {g6['geometry']['predicted_defl_mm']['tpu_only_dry_window']} mm on "
     "the 6 mm tube, a free hinge on the 4 mm tube). Re-wick, or add a 3-turn Kevlar lash round rod and spar at the port. "
     "Do not fly a wing whose coupon fails."),
    ('Return to zero', 'Back to within 0.3 mm of zero after unloading.', 'Creep / no return: the boss slips on the tube: '
     'CA the boss, re-test (C3 torque row).'),
    ('Bond line', 'Cut the coupon across the window after the test: epoxy fills the slot between rod and tube, no voids '
     'over &gt; 1/3 of the window length.', 'Voids: thinner epoxy, warm the part to 35 &deg;C while wicking.')]),
    Spacer(1, 2), Paragraph('On the wing: the same 10 g / 100 mm check on vein v84 (P1) and v370 (P3) of every built wing is '
                             'part of the inspection checklist (gate G1).', SUB),
    Paragraph(footer, SUB), PageBreak()]

# ---------------------------------------------------------------- C7 (rev D): bench tests, no printing
story += [Paragraph('C7 &middot; Bench tests on bought parts (no printing) &middot; 03 / 14 / 15 / 20', H1),
          Paragraph('Do these once per material lot, before cutting parts for a wing.', SUB), Spacer(1, 3),
          pf_table([
    ('Spar tube lot (03)', 'Each pultruded 6/4 and 4/2.5: 200 g at mid-span of a 300 mm simple span, deflection gives '
     'E &ge; 100 GPa (6/4: &delta; &le; 0.22 mm; 4/2.5: &delta; &le; 1.04 mm). 6/4 bore admits the 4/2.5 (ID &ge; 4.05).',
     'Reject the tube (roll-wrapped or wrong layup). Do not sand the 4 mm tube to fit.'),
    ('Rod lot (14)', '5 uxcell 1.0 rods, 3-point bend 60 mm span to failure: record the load; '
     'mean &ge; 7.2 N (&sigma; = 8FL/&pi;d&sup3; &ge; 1100 MPa), all diameters 0.95-1.05.', 'Low strength: rods flagged for P3/P4 only after '
     'the operating point is re-checked (rod 600 MPa at first-flight points).'),
    ('Doubler-end scarf (14)', 'Two 6/4-over-4/2.5 joints (40 mm overlap), one plain, one scarfed X 295-310 with fillet: '
     '&plusmn;cruise moment 50k cycles on the flap rig; no crack at the 6/4 end.', 'Plain fails first (expected): keep the scarf; '
     'scarf also fails: shorten the inspection interval to 5 flights.'),
    ('Fabric peel per lot (15 / 18 / 20)', 'C2 coupons on BOTH candidate fabrics (Icarex PC31 PU-coated face up, and an '
     'uncoated ripstop): &ge; 0.4 N/mm, target 0.5.', 'Use the fabric that passes; record the lot number.'),
    ('LE-wrap glue (14)', 'C4 coupon, 250 g hung on a tongue, 24 h at 50 &deg;C (car dashboard / oven): no creep &gt; 1 mm.',
     'Switch adhesive (Fabri-Tac &harr; 3M 77 + CA tack at the tongue ends).'),
    ('Root fitting (04)', 'PA6-CF fitting, dried 12 h 80 &deg;C: 3 mm hardened dowel is a slip fit by hand; pushrod eye '
     'accepts the 3x6 bearing / bushing.', 'Tight: ream 3.0 H7 by hand; never force the dowel (splits the knuckle).')]),
    Spacer(1, 2), Paragraph(footer, SUB)]


doc = SimpleDocTemplate(f'{HERE}/_cards.pdf', pagesize=letter, leftMargin=13 * mm, rightMargin=13 * mm,
                        topMargin=11 * mm, bottomMargin=10 * mm, title='SOPDU rev D test coupons')
doc.build(story)
w = PdfWriter()
for f in ('_cards.pdf', 'fabric_templates_coupons_letter.pdf'):
    for p in PdfReader(f'{HERE}/{f}').pages:
        w.add_page(p)
w.write(f'{HERE}/TEST_CARDS.pdf')
os.remove(f'{HERE}/_cards.pdf')
print('pages', len(PdfReader(f'{HERE}/TEST_CARDS.pdf').pages))
