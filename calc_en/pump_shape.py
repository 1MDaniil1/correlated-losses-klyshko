"""Thin-crystal aperture factor g0 for non-Gaussian virtual pump profiles (reply to Reviewer 1, minor comment 3).

g0 = 1 / integral I(rho) B(rho) d^2 rho  (Eq. 15 with the Gaussian replaced by the normalized intensity I of the
virtual pump beam in the aperture plane; for a partially coherent pump I is the mean intensity, since mutually
incoherent modes add in intensity). Each profile is scaled to the same second moment <rho^2> = w^2/2 as a Gaussian
of radius w = 2 mm. Columns: g0 of the profile; error of the Gaussian formula with the same <rho^2>; radius obtained by
fitting the Gaussian model c/g0(a; w) to 1/g0(a) of the profile at 15 radii 0.5-3 mm; max relative fit residual;
error of the Gaussian formula with the fitted radius.
"""
import numpy as np
from scipy.optimize import curve_fit
from scipy.special import eval_hermite

n = 801; X = np.linspace(-6, 6, n); XX, YY = np.meshgrid(X, X); R = np.hypot(XX, YY)
w = 2.0


def B(rho, a):
    q = np.clip(rho / a, 0, 1)
    return np.where(rho < a, 2 / np.pi * (np.arccos(q) - q * np.sqrt(1 - q * q)), 0.)


def resc(f):
    I = f(XX, YY); I = I / I.sum(); s = np.sqrt((I * R**2).sum() / (w**2 / 2))
    I = f(XX * s, YY * s); return I / I.sum()


def hg(m, k, x, y):
    return (eval_hermite(m, np.sqrt(2) * x) * eval_hermite(k, np.sqrt(2) * y))**2 * np.exp(-2 * (x * x + y * y))


profiles = {
    'Gaussian': lambda x, y: np.exp(-2 * (x * x + y * y)),
    'super-Gaussian (order 4)': lambda x, y: np.exp(-2 * (x * x + y * y)**2),
    'flat-top': lambda x, y: ((x * x + y * y) < 1).astype(float),
    'TEM00+TEM01+TEM10 (equal power)': lambda x, y: hg(0, 0, x, y) + hg(1, 0, x, y) / 4 + hg(0, 1, x, y) / 4,
    'TEM00 80% + TEM01* 20%': lambda x, y: 0.8 * hg(0, 0, x, y) + 0.2 * (hg(1, 0, x, y) + hg(0, 1, x, y)) / 8,
    'elliptical Gaussian (axes ratio 1.1)': lambda x, y: np.exp(-2 * (x * x * 1.1 + y * y / 1.1)),
}


def g0(I, a): return 1 / (I * B(R, a)).sum()


def gauss_inv(a, wf):
    r = np.linspace(0, a, 2001); return np.trapezoid(4 * r / wf**2 * np.exp(-2 * r * r / wf**2) * B(r, a), r)


aa = np.linspace(0.5, 3.0, 15)
print(f"{'profile':38s} a    g0      dg_same_m2%  w_fit  resid%  dg_fitted_w%")
for name, f in profiles.items():
    I = resc(f)
    y = np.array([1 / g0(I, a) for a in aa])
    model = lambda a, c, wf: c * np.array([gauss_inv(ai, wf) for ai in np.atleast_1d(a)])
    (c, wf), _ = curve_fit(model, aa, y, p0=[1, 2])
    res = 100 * np.max(np.abs(model(aa, c, wf) / y - 1))
    for a in (1.5, 2.0, 2.5):
        gt = g0(I, a)
        print(f"{name:38s} {a:.1f} {gt:.4f} {100*(1/gauss_inv(a, w)/gt-1):+8.2f} {wf:7.3f} {res:6.2f} "
              f"{100*(1/gauss_inv(a, wf)/gt-1):+8.2f}")
