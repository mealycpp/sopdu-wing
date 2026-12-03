"""Rev C.1 rod cut plan: every rod is cut from uxcell 1.0 x 305 mm solid carbon bars.
Minimum-bar packing (branch and bound over a first-fit-decreasing start) of ONE wing's
rods (cut lengths from Pn_rods.json), kerf 1.0 mm per cut, offcuts >= MIN_USABLE mm kept as spares.
Writes parts/rod_cut_plan.json."""
import sys, json, math
sys.path.insert(0, '/home/rscl/sopdu-wing')
import wingspec as W

BAR, KERF, MIN_USABLE = W.ROD_BAR_L, W.ROD_KERF, 30.0
P = '/home/rscl/sopdu-wing/parts'
rods = []
for n in ('P1', 'P2', 'P3', 'P4'):
    for r in json.load(open(f'{P}/{n}_rods.json'))['rods']:
        rods.append((r['cut_length'], r['label']))
rods.sort(key=lambda t: -t[0])


def used(bar):           # every piece costs its length + one kerf (last kerf may hit the bar end)
    return sum(L for L, _ in bar) + KERF * len(bar)


def fits(bar, L):
    return used(bar) + L <= BAR + KERF - 1e-9 and used(bar) + L + KERF * 0 <= BAR + KERF


# first-fit decreasing, then exact search on the bar count
def ffd():
    bars = []
    for L, lab in rods:
        best = None
        for b in bars:          # best fit: tightest remaining space
            if used(b) + L <= BAR + KERF - KERF + 1e-9 + (0 if b else 0):
                rem = BAR - (used(b) + L)
                if rem >= -KERF + 1e-9 and (best is None or rem < best[0]):
                    best = (rem, b)
        if best: best[1].append((L, lab))
        else: bars.append([(L, lab)])
    return bars


def cap_ok(b, L):
    # n pieces need n-1 internal kerfs; a kerf at the bar end is not needed
    return sum(x for x, _ in b) + L + KERF * len(b) <= BAR + 1e-9


bars0 = []
for L, lab in rods:
    cand = [b for b in bars0 if cap_ok(b, L)]
    if cand:
        min(cand, key=lambda b: BAR - sum(x for x, _ in b) - KERF * len(b) - L).append((L, lab))
    else:
        bars0.append([(L, lab)])
lower = max(sum(1 for L, _ in rods if L > (BAR - KERF) / 2),
            math.ceil((sum(L for L, _ in rods) + KERF * (len(rods) - 1)) / (BAR + KERF)))
best = bars0
# exact: try to fit in fewer bars than FFD (DFS); small instance
def dfs(i, bars, nmax):
    if i == len(rods): return [list(b) for b in bars]
    L, lab = rods[i]
    seen = set()
    for b in bars:
        key = round(sum(x for x, _ in b), 1)
        if key in seen or not cap_ok(b, L): continue
        seen.add(key); b.append((L, lab))
        r = dfs(i + 1, bars, nmax)
        b.pop()
        if r: return r
    if len(bars) < nmax:
        bars.append([(L, lab)]); r = dfs(i + 1, bars, nmax); bars.pop()
        if r: return r
    return None
for n in range(lower, len(bars0)):
    r = dfs(0, [], n)
    if r: best = r; break
# robustness: with the bar count fixed, re-place the pieces worst-fit (largest free space first)
# so no bar is cut to within a few mm of its length (cut tolerance +-0.3, bar length tolerance)
wf = [[]] * 0
for L, lab in rods:
    cand = [b for b in wf if cap_ok(b, L)]
    if cand and len(wf) >= len(best) or (cand and L <= (BAR - KERF) / 2):
        max(cand, key=lambda b: BAR - sum(x for x, _ in b) - KERF * len(b)).append((L, lab))
    else:
        wf.append([(L, lab)])
if len(wf) == len(best):
    best = wf
plan = []
for k, b in enumerate(sorted(best, key=lambda b: -b[0][0])):
    tot = sum(x for x, _ in b) + KERF * len(b)
    off = round(BAR - tot, 1)
    plan.append(dict(bar=k + 1, pieces=[dict(rod=lab, cut_mm=L) for L, lab in b],
                     offcut_mm=max(off, 0.0), offcut_usable=bool(off >= MIN_USABLE)))
res = dict(bar_mm=BAR, kerf_mm=KERF, min_usable_offcut_mm=MIN_USABLE, n_rods_per_wing=len(rods),
           rod_total_mm=round(sum(L for L, _ in rods), 1), bars_per_wing=len(best), bars_per_bird=2 * len(best),
           lower_bound_bars=lower, plan=plan,
           note='left wing = same cut list (mirror parts use identical rods). Lower bound = number of rods longer than (305-1)/2.')
json.dump(res, open(f'{P}/rod_cut_plan.json', 'w'), indent=1)
print('bars/wing', len(best), 'lower bound', lower, 'per bird', 2 * len(best))
for p in plan:
    print(p['bar'], ' + '.join(f"{q['rod']} {q['cut_mm']}" for q in p['pieces']), '| offcut', p['offcut_mm'])
