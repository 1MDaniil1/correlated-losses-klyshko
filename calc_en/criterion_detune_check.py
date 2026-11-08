"""Check the curvature criterion away from exact phase matching (Supplementary S6)."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import brentq
from aperture import Setup
from quad import g_quad
from pert import r2c, kappa2
from kappa_detuning import band_half
from bbo import dk_I
from spectra import thI
L = 5000.; w = 2000.
dk0 = lambda th: dk_I(0., 0., 0., 0., 0., th)*L/2
for B in [1, 5, 10, 20, 50]:
  for x0 in [-2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0, 2.8]:
    th = thI if x0 == 0 else brentq(lambda t: dk0(t) - x0, thI-0.01, thI+0.01)
    for zm, a in [(2., 1500.), (2., 3000.), (4., 1500.), (4., 3000.)]:
        S = Setup(z=zm*1e6, Omb=band_half(B), nOm=81, rmax=3e4, th=th)
        GM1 = lambda r: (np.sinc(S.Dof(np.atleast_1d(r).ravel())*S.L/2/np.pi)**2*S.wq).sum(1).reshape(np.shape(r))
        ex = g_quad(GM1, a, w)/g_quad(lambda r: np.ones_like(r), a, w) - 1
        k2 = kappa2(S, rfit=min(5000., 0.4*8e-3*zm*1e6))
        kD = k2*((a**2+w**2)/2 - r2c(a, w))
        print('B=%2g x0=%+.1f z=%g a=%.1f (a+2w)/z=%.2f mrad: k2D %+.3f%%  direct %+.3f%%  diff %.3f pp' % (B, x0, zm, a/1e3, (a+2*w)/zm/1e3, 100*kD, 100*ex, 100*abs(kD-ex)), flush=True)
