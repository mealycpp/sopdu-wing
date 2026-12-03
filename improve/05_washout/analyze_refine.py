"""Refinement grid (run_refine.sh): per washout config and speed, stall-free + L/W>=1.05 + structure, thrust (normal / +LES)."""
import json, glob, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); out = {}
for f in sorted(glob.glob(os.path.join(HERE, 'raw_r*.json'))):
    R = json.load(open(f)); P = np.array(R['points']); A = {k: P[:, i] for i, k in enumerate(R['keys'])}
    tag = os.path.basename(f)[4:-5]
    lw = A['LW'] >= 1.05; st = (A['rod'] <= 700) & (np.maximum(A['sRoot'], A['sD']) <= 300); sf = A['stall'] == 0
    rows = []
    for V in R['grid']['V']:
        m = (A['V'] == V) & lw & st
        e = {'V': V, 'n_sf': int((m & sf).sum()), 'n_sf_N': int((m & sf & (A['T'] >= A['drag'])).sum()),
             'n_sf_L': int((m & sf & (A['Tles'] >= A['drag'])).sum()),
             'n_sfW_L': int((m & sf & (A['aIn'] <= 18) & (A['Tles'] >= A['drag'])).sum()),
             'n_sfW': int((m & sf & (A['aIn'] <= 18)).sum()),
             'minstall': round(float(A['stall'][m].min()), 3) if m.sum() else None}
        k = m & sf
        if k.sum():
            i = np.where(k)[0]; jN = i[np.argmax((A['T'] - A['drag'])[i])]; jL = i[np.argmax((A['Tles'] - A['drag'])[i])]
            e['bestN'] = {kk: round(float(A[kk][jN]), 3) for kk in ('amp', 'f', 'alpha', 'LW', 'T', 'Tles', 'drag', 'P', 'aMax')}
            e['bestL'] = {kk: round(float(A[kk][jL]), 3) for kk in ('amp', 'f', 'alpha', 'LW', 'T', 'Tles', 'drag', 'P', 'aMax', 'aPos', 'aNeg', 'rod')}
        kW = m & sf & (A['aIn'] <= 18) & (A['Tles'] >= A['drag'])
        if kW.sum():
            i = np.where(kW)[0]; j = i[np.argmax((A['Tles'] - A['drag'])[i])]
            e['bestLW'] = {kk: round(float(A[kk][j]), 3) for kk in ('amp', 'f', 'alpha', 'LW', 'T', 'Tles', 'drag', 'P', 'aMax', 'aIn', 'rod')}
        rows.append(e)
    out[tag] = rows
json.dump(out, open(os.path.join(HERE, 'summary_refine.json'), 'w'), indent=0)
for tag, rows in out.items():
    print('==', tag)
    for e in rows:
        bl = e.get('bestL'); bn = e.get('bestN')
        print(e['V'], 'sfW', e['n_sfW'], 'sfW_L', e['n_sfW_L'], 'bestLW', None if 'bestLW' not in e else (e['bestLW']['amp'], e['bestLW']['f'], e['bestLW']['alpha'], e['bestLW']['LW'], round(e['bestLW']['Tles']-e['bestLW']['drag'],3), e['bestLW']['aIn']), 'sf', e['n_sf'], 'sfN', e['n_sf_N'], 'sfL', e['n_sf_L'], 'minst', e['minstall'],
              '| bestL', None if not bl else (bl['amp'], bl['f'], bl['alpha'], bl['LW'], 'T', bl['T'], 'Tles-D', round(bl['Tles'] - bl['drag'], 3), 'P', bl['P']),
              '| bestN T-D', None if not bn else round(bn['T'] - bn['drag'], 3))
