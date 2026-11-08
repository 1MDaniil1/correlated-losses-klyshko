"""Calculate angular curvature versus bandwidth and phase mismatch (Sec. 3.2)."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from bbo import *
from spectra import thI
L = 5000.
def band_half(B_nm):                 # half-width in Omega of a frequency-symmetric band of width B (nm) at 650 nm
    return 0.5*(Om_of_lam(0.650-B_nm/2000) - Om_of_lam(0.650+B_nm/2000))
def Gbar(theta, Omb, x0, n=801):
    x, wq = np.polynomial.legendre.leggauss(n); Om, wq = x*Omb, wq*Omb
    q = (w0+Om)/c*np.sin(theta)
    d = dk_I(q, 0*q, -q, 0*q, Om, thI)*L/2 + x0
    return np.sum(np.sinc(d/np.pi)**2*wq)
def kappa_theta(B_nm, x0=0.0, t=3e-5):
    Omb = band_half(B_nm); G0 = Gbar(0., Omb, x0)
    return (Gbar(t, Omb, x0)/G0 - 1)/t**2
if __name__ == '__main__':
    for x0 in [0., +1., -1.]:
        print('dk0L/2=%+g: ' % x0 + ', '.join('%g nm: %.0f' % (B, kappa_theta(B, x0)) for B in [1, 5, 10, 20, 50]))
    print('band 50 nm:')
    for x0 in [-0.66, -0.33, -0.165, 0, 0.165, 0.33, 0.66, 0.9, 1.0]:
        print('  dk0L/2=%+.3f: kappa_theta = %.0f rad^-2' % (x0, kappa_theta(50, x0)))
