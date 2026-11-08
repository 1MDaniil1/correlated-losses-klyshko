"""Supplementary checks of angular curvature and spectral splitting."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from bbo import c, w0, dk_I, dk_II, lam_of
from spectra import thI, thII, Om_b
from filters import spec, Om as Omf
L = 5000.

def Gbar(theta, typ='I', n=2001, factor=False, nphi=1):
    x, wq = np.polynomial.legendre.leggauss(n); Om, wq = x*Om_b, wq*Om_b
    wt = wq*((1 - (Om/w0)**2)**2 if factor else 1.0)
    acc = 0.0
    for ph in np.linspace(0, 2*np.pi, nphi, endpoint=False):
        qx = (w0 + Om)/c*np.sin(theta)*np.cos(ph); qy = (w0 + Om)/c*np.sin(theta)*np.sin(ph)
        d = (dk_I if typ == 'I' else dk_II)(qx, qy, -qx, -qy, Om, thI if typ == 'I' else thII)*L/2
        acc += np.sum(np.sinc(d/np.pi)**2*wt)
    return acc/nphi

if __name__ == '__main__':
    g0 = Gbar(0.)
    print('(a) type I: Gbar(1.5 mrad)/Gbar(0) - 1 = %+.2f%%' % (100*(Gbar(1.5e-3)/g0 - 1)))
    gII0 = Gbar(0., 'II', nphi=36)
    kII = {t: (Gbar(t, 'II', nphi=36)/gII0 - 1)/t**2 for t in (1e-4, 1e-3)}
    Dmax = (3.0**2 + 2.0**2)/2                          # mm^2, upper bound of D for a <= 3 mm, w = 2 mm
    print('(b) type II: kappa_theta on axis (azimuthal average, theta = 0.1 mrad) = %.0f rad^-2 (%.0f at 1 mrad);'
          ' |kappa_theta| D/z^2 <= %.4f%% for a <= 3 mm, w = 2 mm, z = 2 m' % (kII[1e-4], kII[1e-3], 100*abs(kII[1e-4])*Dmax/2000.**2))
    eps = Om_b/w0
    t = 3e-5
    k1 = (Gbar(t)/g0 - 1)/t**2; k2 = (Gbar(t, factor=True)/Gbar(0., factor=True) - 1)/t**2
    print('(c) (1-eps^2)^2 at the band edge = %.4f (change %.2f%%); kappa_theta %.0f -> %.0f rad^-2 (%+.2f%%)'
          % ((1 - eps**2)**2, 100*(1 - (1 - eps**2)**2), k1, k2, 100*(k2/k1 - 1)))
    lam = lam_of(Omf)*1e3
    for x in (1.5, 2.0, 3.0, 4.4):
        S = spec(x); i = np.argmax(S*(Omf > 0)); j = np.argmax(S*(Omf < 0))
        half = abs(lam[j] - lam[i])/2
        print('(d) dk0L/2 = %.1f (%.4f deg external): peaks %.1f and %.1f nm, (dlam/2)^2 per degree = %.3g nm^2'
              % (x, x/0.664*0.01, lam[i], lam[j], half**2/(x/0.664*0.01)))
