"""1:1 fabric templates for the coupons (US Letter, print at 100 % / Actual size).
Top view from the front of the printer: front of the bed at the bottom of the page (as the panel
templates, rev C.2). Solid = cut line, dashed = TPU footprint, blue dash-dot = fold line,
red dotted = start of the 6 mm wrap bond land (C4). Reads fabric/*.json written by gen_coupons.py."""
import json, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

HERE = '/home/rscl/sopdu-wing/out/coupons'
PW, PH = 215.9, 279.4                      # Letter, mm
IN = 25.4
G = json.load(open(f'{HERE}/coupons.json'))

pages = [['C1_channels', 'C4_wrap_4mm', 'C4_wrap_6mm'], ['C2_peel', 'C5b_peg_pads_TPU'], ['C6_G1_root_6mm', 'C6_G1_root_4mm']]
label = {'C1_channels': 'C1 channels: sheet from the fold line aft + 10 mm tape tongue, notched at the 3 boss feet',
         'C2_peel': 'C2 peel: one sheet under both strips; 70 mm free tail to the right (+X). Cut between strips after.',
         'C4_wrap_4mm': 'C4 wrap 4 mm tube: notched flap (boss 4.0 + 1 mm each side, collar). Flap NOT trimmed',
         'C4_wrap_6mm': 'C4 wrap 6 mm doubler: notched flap (boss 3.5 + 1 mm each side, collar). Flap NOT trimmed',
         'C5b_peg_pads_TPU': 'C5b peg pads: one sheet under all 8 pads (fabric spans the peg holes, as on the panels)',
         'C6_G1_root_6mm': 'C6 G1 root coupon, 6/4 doubler boss: fabric strip from the fold line aft (boss feet in front of it)',
         'C6_G1_root_4mm': 'C6 G1 root coupon, 4/2.5 tube boss: fabric strip from the fold line aft'}

with PdfPages(f'{HERE}/fabric_templates_coupons_letter.pdf') as pdf:
    for names in pages:
        fig = plt.figure(figsize=(PW / IN, PH / IN))
        ax = fig.add_axes([0, 0, 1, 1])
        ax.set_xlim(0, PW); ax.set_ylim(0, PH); ax.set_aspect('equal'); ax.axis('off')
        y_cursor = PH - 14
        for n in names:
            f = json.load(open(f'{HERE}/fabric/{n}_fabric.json'))
            sh = np.asarray(f['sheet'])
            x0, y0 = sh.min(0); x1, y1 = sh.max(0)
            ox = (PW - (x1 - x0)) / 2 - x0
            oy = y_cursor - 6 - (y1 - y0) - y0
            ax.text(PW / 2, y_cursor, label[n], ha='center', va='top', fontsize=7.5)
            ax.plot(sh[:, 0] + ox, sh[:, 1] + oy, 'k-', lw=0.8)
            for fp in (f['tpu_footprint'] or []):
                q = np.asarray(fp); ax.plot(q[:, 0] + ox, q[:, 1] + oy, 'k--', lw=0.5)
            if f.get('fold_y') is not None:
                ax.plot([x0 + ox, x1 + ox], [f['fold_y'] + oy] * 2, '-.', color='b', lw=0.7)
                ax.text(x1 + ox + 1, f['fold_y'] + oy, 'fold line', color='b', fontsize=6, va='center')
                if n.startswith('C4'):
                    fw = G[n]['geometry']['flap_w']
                    yb = f['fold_y'] - fw + 6.0
                    ax.plot([x0 + ox, x1 + ox], [yb + oy] * 2, ':', color='r', lw=0.7)
                    ax.text(x1 + ox + 1, yb + oy, 'bond land\n(front 6 mm)', color='r', fontsize=5.5, va='center')
                    ax.text(x0 + ox - 1, f['fold_y'] - fw / 2 + oy, 'tape\nhere', fontsize=5.5, ha='right', va='center')
            ax.text(x0 + ox, y0 + oy - 3, 'front of printer', fontsize=5.5, va='top')
            y_cursor = oy + y0 - 12
        # 50 mm scale bar
        ax.plot([15, 65], [10, 10], 'k-', lw=1.2); ax.plot([15, 15], [8, 12], 'k-'); ax.plot([65, 65], [8, 12], 'k-')
        ax.text(40, 13, '50 mm: check with a ruler, print at 100 % / Actual size', ha='center', fontsize=6.5)
        ax.text(PW - 12, 10, 'SOPDU rev D coupons', ha='right', fontsize=6.5)
        pdf.savefig(fig); plt.close(fig)
print('ok')
