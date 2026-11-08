import os, sys, json, time; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from aperture import *
S = Setup(); S.Rtab()
out = {}
for a in [1500., 2000., 2500., 3000.]:
    rows = []
    for seed in [1, 2]:
        r = gfac(S, a, N=2_000_000, seed=seed)
        rows.append({m: r[m][2] for m in r})
    out[a] = rows
    g = rows
    print('a=%.1f'%(a/1e3), ' '.join('%s/M0-1: %+.3f/%+.3f%%'%(m, 100*(g[0][m]/g[0]['M0']-1), 100*(g[1][m]/g[1]['M0']-1)) for m in ['M1','M2','M3']),
          ' M0 MC %.4f/%.4f exact %.4f'%(g[0]['M0'], g[1]['M0'], g0_exact(a, 2000.)), flush=True)
json.dump({str(k): v for k, v in out.items()}, open('hier.json', 'w'))
