"""Sensitivity of g to an axial displacement (defocus) Delta of the detector active areas (Reviewer 1, minor 4).

Thin-crystal model, Monte Carlo over the sum (rho) and difference (r) coordinates in the aperture plane, common random
numbers for all Delta. A photon at angle theta = r/z that crosses the objective at h = rho + m r is detected at
f theta + Delta (theta - h/f); in aperture-plane units the active-area condition becomes |s r - (z Delta/f^2) rho| < R_d,
s = 1 + Delta/f - Delta z_o/f^2 (sign of r reversed for photon b). Delta < 0: towards the objective.
"""
import numpy as np

rng = np.random.default_rng(2); N = 8_000_000
w = 2.0; z = 2000.; rd = 0.05; Ro = 3.0; m = Ro / 2.79; zo = m * z
rho = rng.normal(0, w / 2, (N, 2)); u = np.sqrt(rng.random(N)); ph = 2 * np.pi * rng.random(N); Rmax = 9.0
r = np.stack([Rmax * u * np.cos(ph), Rmax * u * np.sin(ph)], 1)
nr = lambda v: np.hypot(v[:, 0], v[:, 1])
Pa = nr(rho + m * r) < Ro; Pb = nr(rho - m * r) < Ro
for f in (16., 25.):
    Rd = z * rd / f
    for a in (1.5, 2.0, 2.5):
        Aa = (nr(rho + r) < a) & Pa; Ab = (nr(rho - r) < a) & Pb; AA = Aa & Ab

        def g(D):
            s = 1 + D / f - D * zo / f**2; c = z * D / f**2
            Ca = nr(s * r - c * rho) < Rd; Cb = nr(-s * r - c * rho) < Rd
            return np.count_nonzero(Aa & Ca) / np.count_nonzero(AA & Ca & Cb)

        g0 = np.count_nonzero(Aa) / np.count_nonzero(AA); gd = g(0)
        print(f"f={f:.0f} a={a}: active-area corr {100*(gd/g0-1):+.2f}% | " +
              ' '.join(f"{D*1e3:+.0f}um:{100*(g(D)/gd-1):+.2f}%" for D in (-0.1, -0.05, -0.02, 0.02, 0.05, 0.1)))
print('f^2/z_o for f=16, 25 mm: %.3f %.3f mm' % (16**2 / zo, 25**2 / zo))
