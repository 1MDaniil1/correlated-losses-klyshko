"""Attainable uncertainty of g when w is found by fitting N_C(a) (Reviewer 1, major comment 4).

Thin-crystal model, Gaussian virtual beam w = 2 mm. The aperture is read at nominal radii a_i (15 values,
0.5-3 mm); the actual aperture has a zero offset delta0 of the radius scale, an ellipticity (axes ratio 1 + e)
and, optionally, a random setting error of each radius. Expected coincidence counts N_C(a_i) are proportional to
a1*a2/g0 (singles ~ aperture area) and are scaled to 10^4 counts per point; Poisson noise, 2000 replicas.
The model c * a^2 / g0(a/w) (circular aperture, free c and w) is fitted to each replica; the fitted w is then used
to compute g at the nominal radius a = 1.5, 2, 2.5 mm, and compared with the true g of the actual aperture.
Output: mean and standard deviation of g_est/g_true - 1, in %, and of the efficiency obtained directly as the fitted
amplitude c (the fit of n(a) = eta/g0(a/w) gives eta and w together), for 10^4 and 10^6 counts per point.
"""
import numpy as np
from scipy.optimize import curve_fit

w = 2.0


def B1(q):
    q = np.clip(q, 0, 1); return 2 / np.pi * (np.arccos(q) - q * np.sqrt(1 - q * q))


# 1/g0 for a circular aperture as a function of x = a/w (radial integral), tabulated
xg = np.linspace(0.1, 3.0, 2901)


def inv_g0_circ(x):
    t = np.linspace(0, 1, 2001)            # rho = t a
    return np.trapezoid(4 * x * x * t * np.exp(-2 * x * x * t * t) * B1(t), t)


IG = np.array([inv_g0_circ(x) for x in xg])
inv_g = lambda x: np.interp(x, xg, IG)

# 1/g0 for an elliptical aperture with semi-axes a1, a2 (2D grid)
n = 801; X = np.linspace(-4.5, 4.5, n); XX, YY = np.meshgrid(X, X)
I = np.exp(-2 * (XX**2 + YY**2) / w**2); I /= I.sum()


def inv_g_ell(a1, a2): return (I * B1(np.hypot(XX / a1, YY / a2))).sum()


a_nom = np.linspace(0.5, 3.0, 15)
A_EVAL = (1.5, 2.0, 2.5)


def scenario(d0, ell, rep_sd=0.0, nrep=2000, counts=1e4, seed=3):
    rng = np.random.default_rng(seed)
    out = {a: [] for a in A_EVAL}; eta = []
    # true g at the evaluation radii (actual aperture)
    gtrue = {}
    for a in A_EVAL:
        ae = a + d0; gtrue[a] = 1 / inv_g_ell(ae * (1 + ell / 2), ae * (1 - ell / 2))
    model = lambda a, c, wf: c * a * a * inv_g(a / wf)
    mean_curve = None; C = None
    for k in range(nrep):
        ai = a_nom + d0 + (rng.normal(0, rep_sd, a_nom.size) if rep_sd else 0)
        if rep_sd or mean_curve is None:
            mu = np.array([x * x * (1 + ell / 2) * (1 - ell / 2) * inv_g_ell(x * (1 + ell / 2), x * (1 - ell / 2))
                           for x in ai])
            C = counts / mu.max(); mu = mu * C
            if not rep_sd: mean_curve = mu
        else:
            mu = mean_curve
        y = rng.poisson(mu).astype(float)
        (c, wf), _ = curve_fit(model, a_nom, y, p0=[counts, w], sigma=np.sqrt(np.maximum(y, 1)))
        eta.append(c / C - 1)
        for a in A_EVAL:
            out[a].append((1 / inv_g(a / wf)) / gtrue[a] - 1)
    r = {a: (100 * np.mean(v), 100 * np.std(v)) for a, v in out.items()}
    r['eta'] = (100 * np.mean(eta), 100 * np.std(eta)); return r


if __name__ == '__main__':
    fmt = lambda r: '  '.join('a=%.1f: g %+.2f+-%.2f%%' % (a, *r[a]) for a in A_EVAL) + \
        '  | eta from fit (c): %+.3f+-%.3f%%' % r['eta']
    scen = {'Poisson only': (0, 0), 'zero offset 10 um': (0.010, 0), 'ellipticity 1%': (0, 0.01),
            'offset 10 um + ellipticity 1%': (0.010, 0.01)}
    for counts in (1e4, 1e6):
        print('counts per point %.0e' % counts)
        for name, (d0, e) in scen.items():
            print('  %-32s ' % name + fmt(scenario(d0, e, counts=counts)))
        print('  %-32s ' % '+ setting repeatability 5 um' + fmt(scenario(0.010, 0.01, rep_sd=0.005, nrep=300, counts=counts)))
    for a in A_EVAL:
        ae = a + 0.010; gt = 1 / inv_g_ell(ae * 1.005, ae * 0.995)
        print('no fit, w exact, offset 10 um + ell. 1%%, a=%.1f: %+.3f%%' % (a, 100 * ((1 / inv_g(a / w)) / gt - 1)))


def scenario_free_offset(d0, ell, counts, nrep=1000, seed=4):
    """Same, but the zero offset of the radius scale is a third free parameter of the fit."""
    rng = np.random.default_rng(seed)
    ai = a_nom + d0
    mu = np.array([x * x * (1 - ell**2 / 4) * inv_g_ell(x * (1 + ell / 2), x * (1 - ell / 2)) for x in ai])
    C = counts / mu.max(); mu *= C
    gt = {a: 1 / inv_g_ell((a + d0) * (1 + ell / 2), (a + d0) * (1 - ell / 2)) for a in A_EVAL}
    model = lambda a, c, wf, d: c * (a + d)**2 * inv_g((a + d) / wf)
    G = {a: [] for a in A_EVAL}; E = []; D = []
    for k in range(nrep):
        y = rng.poisson(mu).astype(float)
        (c, wf, d), _ = curve_fit(model, a_nom, y, p0=[counts, w, 0], sigma=np.sqrt(y))
        E.append(c / C - 1); D.append(d)
        for a in A_EVAL: G[a].append((1 / inv_g((a + d) / wf)) / gt[a] - 1)
    return ('  '.join('a=%.1f: g %+.2f+-%.2f%%' % (a, 100 * np.mean(v), 100 * np.std(v)) for a, v in G.items()) +
            '  | eta %+.3f+-%.3f%%, fitted offset %.1f+-%.1f um' % (100 * np.mean(E), 100 * np.std(E), 1e3 * np.mean(D), 1e3 * np.std(D)))


if __name__ == '__main__':
    for counts in (1e6, 1e7):
        print('offset fitted, true offset 10 um + ellipticity 1%%, %.0e counts/point: ' % counts +
              scenario_free_offset(0.010, 0.01, counts))
