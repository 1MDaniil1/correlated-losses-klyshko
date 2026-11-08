import os, sys, json; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from aperture import *
S = Setup(); S.Rtab()
out = {}
for a in [750., 1000., 1500., 2000., 2500., 3000.]:
    r = gfac(S, a, models=('M0', 'M1', 'M2', 'M3'), N=1_000_000, seed=5)
    out[a] = {m: r[m][2]/r['M0'][2]-1 for m in ('M1', 'M2', 'M3')}
    print(a, {k: round(100*v, 3) for k, v in out[a].items()}, flush=True)
json.dump({str(k): v for k, v in out.items()}, open('hier2.json', 'w'))
