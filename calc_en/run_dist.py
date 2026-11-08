import os, sys, json; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from aperture import *
from accept import make_accept
w0c, M2 = 1000., 1.5
zR = np.pi*w0c**2/(M2*lam_p)
res = []
for zm in [0.75, 1.5, 3.0]:
    z = zm*1e6; w = w0c*np.sqrt(1+(z/zR)**2)
    S = Setup(L=5000., z=z, w=w, M2=M2, rmax=2.0e4); S.Rtab()
    acc = make_accept(z)
    for a in [750., 1000., 1500., 2000., 2500., 3000.]:
        r = gfac(S, a, models=('M0', 'M3'), N=500_000, seed=11)
        ra = gfac(S, a, models=('M3',), N=500_000, seed=11, accept=acc)
        row = dict(z=z, w=w, a=a, g0=r['M0'][2], g3=r['M3'][2], g3acc=ra['M3'][2], g0ex=g0_exact(a, w))
        res.append(row)
        print('z=%.2f w=%.3f a=%.2f  g0=%.3f  M3/M0-1=%+.2f%%  M3acc/M0-1=%+.2f%%  Rd=%.2f Ro/m=%.2f' % (zm, w/1e3, a/1e3, row['g0ex'], 100*(row['g3']/row['g0']-1), 100*(row['g3acc']/row['g0']-1), z*50/16e3/1e3, 3/((z+1.5e5)/z)), flush=True)
json.dump(res, open('dist.json', 'w'))
