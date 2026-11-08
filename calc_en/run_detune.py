import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import brentq
from aperture import *
from spectra import thI
L=5000.
def dk0(th): return dk_I(0.,0.,0.,0.,0.,th)*L/2
res={}
for x in [0.0,-0.33,0.33]:
    th = thI if x==0 else brentq(lambda t: dk0(t)-x, thI-0.01, thI+0.01)
    S=Setup(th=th); S.Rtab()
    for a in [1500.,2000.,2500.,3000.]:
        r=gfac(S,a,models=('M0','M1','M3'),N=1_000_000,seed=7)
        res[(x,a)]={m:r[m][2] for m in r}
        print('Dk0L/2=%+.2f dth_int=%+.5f deg a=%.1f: M1 %+.3f%%  M3 %+.3f%%'%(x,np.degrees(th-thI),a/1e3,100*(r['M1'][2]/r['M0'][2]-1),100*(r['M3'][2]/r['M0'][2]-1)),flush=True)
