"""Compare the curvature estimate with finite-length quadrature (Supplementary S6)."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from aperture import Setup
from quad import g_quad
from pert import r2c
from kappa_detuning import band_half, kappa_theta
w = 2000.
if __name__ == '__main__':
    print('band  z[m]  a[mm]  kappa_theta  kappa2*D[%]  direct[%]  (a+2w)/z[mrad]')
    for B in [1, 5, 10, 20, 50]:
        kth = kappa_theta(B)
        for zm in [0.5, 1., 2., 4.]:
            S = Setup(z=zm*1e6, Omb=band_half(B), nOm=81, rmax=3e4)
            GM1 = lambda r: (np.sinc(S.Dof(np.atleast_1d(r).ravel())*S.L/2/np.pi)**2*S.wq).sum(1).reshape(np.shape(r))
            for a in [1500., 3000.]:
                ex = g_quad(GM1, a, w)/g_quad(lambda r: np.ones_like(r), a, w) - 1
                kD = kth/(zm*1e6)**2*((a**2+w**2)/2 - r2c(a, w))
                print('%4g  %4g  %4.1f  %9.0f  %+9.3f  %+9.3f  %6.1f' % (B, zm, a/1e3, kth, 100*kD, 100*ex, (a+2*w)/(zm*1e3)), flush=True)
