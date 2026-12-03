import sys, pandas as pd, numpy as np
from analyze import load, apply
auw = float(sys.argv[1]); scd = float(sys.argv[2])
df = apply(load(), auw, scd)
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 40)
cols = ['V','amp','f','alpha','wo','fa','fp','LW','T','Tles','drag','Tl_D','sep','stall','aMax','P','rod','sRoot','Mpk']
r = lambda d: d[cols].round(3).to_string(index=False)
print('--- no-Mh-limit L/W>=1.05 counts by V (no feather):', df[(df.fa==0)&(df.LW>=1.05)].groupby('V').size().to_dict())
for fe in (0, 1):
    s = df[(df.fa > 0) == bool(fe)]
    print(f'\n===== feather={fe}: FIRST FLIGHT candidates (LW>=1.10, struct, T+LES>=1.2 D), by V, min sep then min P')
    c = s[(s.LW >= 1.10) & s.struct & (s.Tl_D >= 1.2)]
    print(r(c.sort_values(['V','sep','P']).groupby('V').head(3)))
    for wo in (0, 10):
        print(f'\n===== feather={fe} wo={wo}: CRUISE (sep 0, LW>=1.10, T+LES>=1.2 D, struct) min P')
        c = s[(s.wo == wo) & (s.sep == 0) & (s.LW >= 1.10) & s.struct & (s.Tl_D >= 1.2)]
        print(r(c.sort_values('P').head(6)))
