import os, sys, json; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from aperture import *
from pert import kappa2
which = sys.argv[1]
if which == 'L':
    cfgs = [dict(L=Lmm*1000., z=2e6) for Lmm in [1, 2, 3, 5, 7, 10, 15, 20]]
else:
    cfgs = [dict(L=5000., z=zm*1e6) for zm in [0.5, 0.75, 1, 1.5, 2, 3, 4]]
res = []
for cf in cfgs:
    nOm = max(41, int(8*cf['L']/1000))
    S = Setup(L=cf['L'], z=cf['z'], w=2000., nOm=nOm, rmax=2.0e4); S.Rtab()
    k2 = kappa2(S)
    row = dict(L=cf['L'], z=cf['z'], k2=k2)
    for a in [1500., 3000.]:
        r = gfac(S, a, models=('M0', 'M1', 'M3'), N=600_000, seed=7)
        row['a%d' % a] = {m: r[m][2]/r['M0'][2]-1 for m in ('M1', 'M3')}
    res.append(row)
    print(json.dumps(row), flush=True)
json.dump(res, open('scan_%s.json' % which, 'w'))
