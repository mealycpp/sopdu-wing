"""02_rims variant knobs (local overrides, read-only on the shared wingspec).
RIMS_VARIANT env var = name of a preset below or a JSON dict of knobs. Output dir: gen/out_<name>/.
Channel / rod geometry is NOT touched: channel zones keep using the rev C rim width (0.9) so every rod
path, channel length and cut length stays bit-identical to rev C.3 (rod_cut_plan.json unchanged)."""
import os, json
BASE = dict(rim_free=0.9,     # trailing edge, finger edges, P4 mini-bay TE (free aero edges)
            rim_joint=0.9,    # skewed joint edges (inside the shingle overlap) + LE side of the outline
            le_w=2.0,         # LE strip width on P1..P3 (front edge = fold line, unchanged); P4 strip stays 2.0
            solar_rim=0.9,    # P1 solar frame ring (2.0 tall) incl. the 4 corner locators
            barbs=True,       # P4 finger barbs (0.8 x 0.8)
            stub_low=False,   # vein body beyond channel end + stub_cap lowered to rim height 0.8
            stub_cap=0.9)
PRESETS = {
    'baseline': {},
    # single-feature marginals (what each lever is worth on its own)
    'm_rim_joint': dict(rim_joint=0.45),
    'm_rim_free': dict(rim_free=0.45),
    'm_le': dict(le_w=0.9),
    'm_solar': dict(solar_rim=0.45),
    'm_barbs': dict(barbs=False),
    'm_stub': dict(stub_low=True),
    # recommended: every lever that is load-justified AND has no process/aero-elastic doubt
    'rec': dict(rim_joint=0.45, le_w=0.9, solar_rim=0.45, stub_low=True),
    # aggressive: also 1-line free-edge rims and no barbs (bench-gated: TE flutter, trim tolerance)
    'max': dict(rim_joint=0.45, rim_free=0.45, le_w=0.9, solar_rim=0.45, stub_low=True, barbs=False),
}
_v = os.environ.get('RIMS_VARIANT', 'baseline')
NAME = _v if _v in PRESETS else 'custom'
V = dict(BASE, **(PRESETS[_v] if _v in PRESETS else json.loads(_v)))
OUTDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), f'out_{NAME}')
os.makedirs(OUTDIR, exist_ok=True)
