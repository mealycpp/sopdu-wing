"""Summarise raw_lin/ell/out.json -> summary.json + tables printed (markdown)."""
import json, os, numpy as np, sys
HERE = os.path.dirname(os.path.abspath(__file__))
import glob
def load(tag):
    fs = sorted(glob.glob(os.path.join(HERE, f'raw_{tag}[0-9]*.json')))
    if tag != 'lin': fs = [os.path.join(HERE, 'raw_lin0.json')] + fs   # washout 0 is shape-independent
    Rs = [json.load(open(f)) for f in fs if os.path.exists(f)]
    P = np.concatenate([np.array(R['points'], float) for R in Rs])
    R = dict(Rs[0]); R['grid'] = dict(R['grid']); R['grid']['wo'] = sorted({w for r in Rs for w in r['grid']['wo']}); R['n'] = len(P)
    return {k: P[:, i] for i, k in enumerate(R['keys'])}, R
def masks(A):
    lw = A['LW'] >= 1.05; st = (A['rod'] <= 700) & (np.maximum(A['sRoot'], A['sD']) <= 300)
    sf = A['stall'] == 0
    return lw, st, sf, A['T'] >= A['drag'], A['Tles'] >= A['drag']
KEYS = ['V', 'amp', 'f', 'alpha', 'wo', 'LW', 'T', 'Tles', 'drag', 'P', 'stall', 'aMax', 'aPos', 'aNeg', 'rod', 'sD', 'J']
def row(A, i): return {k: round(float(A[k][i]), 3) for k in KEYS}
out = {}
for tag in ('lin', 'ell', 'out'):
    if not glob.glob(os.path.join(HERE, f'raw_{tag}[0-9]*.json')): continue
    A, R = load(tag); lw, st, sf, tN, tL = masks(A)
    res = {'shape': {'lin':'linear','ell':'elliptic','out':'outer'}[tag], 'grid': R['grid'], 'n': R['n'], 'table': [], 'best': {}}
    for wo in R['grid']['wo']:
        for V in R['grid']['V']:
            m = (A['wo'] == wo) & (A['V'] == V)
            e = dict(wo=wo, V=V)
            for lab, mm in (('LW', m & lw), ('LWst', m & lw & st), ('N', m & lw & st & tN), ('L', m & lw & st & tL)):
                e['n_' + lab] = int(mm.sum()); e['n_sf_' + lab] = int((mm & sf).sum())
                e['minstall_' + lab] = round(float(A['stall'][mm].min()), 3) if mm.sum() else None
            # best T - D among stall-free LW+struct points
            k = m & lw & st & sf
            e['bestTmD_N'] = round(float((A['T'] - A['drag'])[k].max()), 3) if k.sum() else None
            e['bestTmD_L'] = round(float((A['Tles'] - A['drag'])[k].max()), 3) if k.sum() else None
            # min outer max |a_eff| among LW+struct
            k2 = m & lw & st
            e['min_aMax'] = round(float(A['aMax'][k2].min()), 1) if k2.sum() else None
            res['table'].append(e)
            for lab, mm in (('N', m & lw & st & tN & sf), ('L', m & lw & st & tL & sf)):
                if mm.sum():
                    i = np.where(mm)[0]; res['best'][f'{wo}_{V}_{lab}'] = row(A, i[np.argmin(A['P'][i])])
            for lab, mm in (('Nstall', m & lw & st & tN), ('Lstall', m & lw & st & tL)):
                if mm.sum():
                    i = np.where(mm)[0]; j = i[np.lexsort((A['P'][i], A['stall'][i]))][0]; res['best'][f'{wo}_{V}_{lab}'] = row(A, j)
    out[tag] = res
json.dump(out, open(os.path.join(HERE, 'summary.json'), 'w'), indent=0)
print('ok', list(out))
