"""Check aperture-factor sensitivity to the pupil and aperture radii (Sec. 3.3)."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from aperture import Setup, gfac
from accept import make_accept
S = Setup(L=5000., z=2e6, w=2000.)
N = 2_000_000
for a in [1500., 2000., 2500., 2750., 3000.]:
    base = gfac(S, a, models=('M0',), N=N, seed=7)['M0'][2]
    gR = [gfac(S, a, models=('M0',), N=N, seed=7, accept=make_accept(S.z, Ro=Ro, pad=False))['M0'][2] for Ro in (2970., 3000., 3030.)]
    ga = [gfac(S, aa, models=('M0',), N=N, seed=7, accept=make_accept(S.z, pad=False))['M0'][2] for aa in (a*0.99, a*1.01)]
    print('a=%.2f mm: pupil effect %+.3f%%, dln g/dln R_o %+.3f, dln g/dln a (with pupils) %+.3f' % (
        a/1e3, 100*(gR[1]/base - 1), np.log(gR[2]/gR[0])/np.log(3030/2970), np.log(ga[1]/ga[0])/np.log(1.01/0.99)), flush=True)
