"""Estimate prism dispersion effects on the angular curvature (Supplementary S3)."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from bbo import c, w0, lam_of
from aperture import Setup
from spectra import Om_b

def sellmeier(lam, B, C):                       # lam in um, C in um^2
    l2 = lam**2
    return np.sqrt(1 + sum(b*l2/(l2 - cc) for b, cc in zip(B, C)))
GLASS = {'fused silica (Malitson 1965)': ((0.6961663, 0.4079426, 0.8974794), (0.0684043**2, 0.1162414**2, 9.896161**2)),
         'N-SF11 (Schott)': ((1.73759695, 0.313747346, 1.89878101), (0.013188707, 0.0623068142, 155.23629))}
A = np.radians(60.)

def deviation(n, th1):                          # exact deviation for incidence angle th1
    th2 = np.arcsin(np.sin(th1)/n); th3 = A - th2
    return th1 + np.arcsin(np.clip(n*np.sin(th3), -1, 1)) - A

if __name__ == '__main__':
    zp = 2e6                                     # um
    S = Setup()
    Om, wq = S.Om, S.wq                          # 41 Gauss-Legendre nodes over the 50 nm band
    def curvature(shift):                        # shift(Om) in um along x, applied to r
        h = 400.                                 # um, step for second differences
        def Gbar(x, y):
            r = np.hypot(x - shift, y)           # (nOm,)
            D = np.array([np.interp(r[k], S.rg, S.D[:, k]) for k in range(len(Om))])
            return np.sum(np.sinc(D*S.L/2/np.pi)**2*wq)
        G0 = Gbar(0., 0.)
        kx = (Gbar(h, 0.) + Gbar(-h, 0.) - 2*G0)/(2*h*h*G0)
        ky = (Gbar(0., h) + Gbar(0., -h) - 2*G0)/(2*h*h*G0)
        return 0.5*(kx + ky)*S.z**2              # kappa_theta, rad^-2
    k_ref = curvature(np.zeros_like(Om))
    print('no prism: kappa_theta = %.0f rad^-2 (second differences, h = 0.4 mm)' % k_ref)
    for name, (B, C) in GLASS.items():
        n0 = sellmeier(0.650, B, C)
        th1 = np.arcsin(n0*np.sin(A/2))          # minimum deviation at 650 nm
        dD = lambda Om_: deviation(sellmeier(lam_of(Om_), B, C), th1) - deviation(n0, th1)
        edge = Om_b                             # exact band edge
        dr = zp*(dD(edge) - dD(-edge))/2; drho = zp*(dD(edge) + dD(-edge))/2
        k = curvature(zp*(dD(Om) - dD(-Om))/2)
        print('%s: n(650) = %.4f; at the band edges (%.1f / %.1f nm) the difference coordinate shifts by +-%.2f mm, '
              'the sum coordinate by %.3f mm; kappa_theta changes by %+.2f%%'
              % (name, n0, lam_of(edge)*1e3, lam_of(-edge)*1e3, abs(dr)/1e3, abs(drho)/1e3, 100*(k/k_ref - 1)))
