"""Rev D operating-point analysis of vsweep_raw.json at a given AUW and drag model."""
import json, sys, numpy as np, pandas as pd
RHO = 1.225
def load(fn='vsweep_raw.json'):
    d = json.load(open(fn)); return pd.DataFrame(d['points'])
def apply(df, auw, scd, mh_lim=2.5):
    df = df.copy(); W = auw * 9.81
    df['LW'] = df.L / W; df['drag'] = 0.5 * RHO * df.V ** 2 * scd
    df['Tn_D'] = df['T'] / df.drag; df['Tl_D'] = df.Tles / df.drag
    df['struct'] = (df.rod <= 700) & (df.sRoot <= 300) & (df.sD <= 300) & (df.Mpk <= mh_lim)
    df['feas_n'] = (df.LW >= 1.05) & df.struct & (df.Tn_D >= 1.0)
    df['feas_l'] = (df.LW >= 1.05) & df.struct & (df.Tl_D >= 1.0)
    return df
if __name__ == '__main__':
    auw = float(sys.argv[1]) if len(sys.argv) > 1 else 0.33; scd = float(sys.argv[2]) if len(sys.argv) > 2 else 0.0096
    df = apply(load(), auw, scd)
    pd.set_option('display.width', 250); pd.set_option('display.max_columns', 40)
    cols = ['V','amp','f','alpha','wo','fa','fp','LW','T','Tles','drag','Tn_D','Tl_D','sep','stall','aMax','P','rod','Mpk']
    print('AUW', auw, 'SCD', scd, 'n', len(df))
    for fe in (False, True):
        sub = df[(df.fa > 0) == fe]
        print('\n==== feather' if fe else '\n==== no feather')
        g = []
        for V, s in sub.groupby('V'):
            a = s[s.feas_n]; b = s[s.feas_l]
            g.append(dict(V=V, n_norm=len(a), minsep_norm=a.sep.min() if len(a) else np.nan, n_les=len(b), minsep_les=b.sep.min() if len(b) else np.nan,
                          lw_any=(s.LW >= 1.05).sum(), minsep_any=s[(s.LW>=1.05)&s.struct].sep.min()))
        print(pd.DataFrame(g).to_string(index=False))
