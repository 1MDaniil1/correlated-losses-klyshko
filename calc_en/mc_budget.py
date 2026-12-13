"""Monte Carlo propagation of the parameter distributions of Sec. 4.2 (Reviewer 1, major comment 3).

Error of the efficiency estimate, eta_est/eta_true - 1, when the nominal corrections (full model at the nominal
parameters) are used and the actual parameters are random:
  a/w        relative error ~ N(0, s_aw)                 -> g0(a(1+e))/g0(a)          (thin crystal)
  centring   2D Gaussian offset, radial rms s_d          -> g0(a)/g0(a, d)            (thin crystal)
  angle      external crystal angle ~ N(0, s_th)         -> aperture factor (full model, quadratic interpolation
                                                            of out_detune.txt) and g_F
  filters    centres of the two filters, each ~ N(0, s_f) -> g_F (filters.err_pbs)
  rates      count-rate corrections ~ N(0, s_r)
External angle 0.005 deg corresponds to Dk0 L/2 = 0.33 (filters.py). Output: mean bias, standard deviation and
the central 95% interval of the error, in %.
"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import re
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from budget import g0d, w
from filters import spec, err_pbs

here = os.path.dirname(os.path.abspath(__file__))
src = next(f for f in (os.path.join(here, 'out_detune.txt'), os.path.join(here, 'reference_output', 'out_detune.txt'))
           if os.path.exists(f))
M3 = {(float(x), float(a)): float(v) / 100 for x, a, v in
      re.findall(r'Dk0L/2=([+-][\d.]+).*?a=([\d.]+): M1 [+-][\d.]+%\s+M3 ([+-][\d.]+)%', open(src).read())}
A = (1.5, 2.0, 2.5)
X33 = 0.33                                       # Dk0 L/2 per 0.005 deg external
# aperture factor vs Dk0 L/2 (quadratic through 0, +-0.33)
quadc = {a: np.polyfit([-X33, 0, X33], [1 + M3[(-0.33, a)], 1 + M3[(0.0, a)], 1 + M3[(0.33, a)]], 2) for a in A}
# g_F error on a grid of (Dk0 L/2, filter-1 shift, filter-2 shift)
xs = np.linspace(-1.2, 1.2, 13); fs = np.linspace(-6, 6, 25)
E = np.array([[[err_pbs(spec(x), 650 + s1, 650 + s2)[0] for s2 in fs] for s1 in fs] for x in xs])
Eint = RegularGridInterpolator((xs, fs, fs), E)
e0 = err_pbs(spec(0))[0]
# thin-crystal g0 versus a/w error and centring offset
eps = np.linspace(-0.03, 0.03, 61); ds = np.linspace(0, 0.6, 61)
G_eps = {a: np.array([g0d(a * (1 + e), w) for e in eps]) for a in A}
G_d = {a: np.array([g0d(a, w, d) for d in ds]) for a in A}


def run(s_aw, s_d, s_th, s_f, s_r, a, n=400_000, seed=1):
    rng = np.random.default_rng(seed)
    e = rng.normal(0, s_aw, n)
    d = np.hypot(*rng.normal(0, s_d / np.sqrt(2), (2, n)))
    x = rng.normal(0, s_th / 0.005 * X33, n)
    f1, f2 = rng.normal(0, s_f, (2, n))
    rr = rng.normal(0, s_r, n)
    g_nom = G_eps[a][30]
    r_aw = np.interp(e, eps, G_eps[a]) / g_nom                    # g used / g true
    r_cen = g_nom / np.interp(d, ds, G_d[a])
    r_ang = np.polyval(quadc[a], 0) / np.polyval(quadc[a], x)
    pts = np.clip(np.stack([x, f1, f2], 1), [xs[0], fs[0], fs[0]], [xs[-1], fs[-1], fs[-1]])
    r_spec = (1 + Eint(pts)) / (1 + e0)
    tot = r_aw * r_cen * r_ang * r_spec * (1 + rr) - 1
    q = np.percentile(tot, [2.5, 97.5])
    return 100 * tot.mean(), 100 * tot.std(), 100 * q


if __name__ == '__main__':
    print('aperture factor vs Dk0L/2 from', os.path.relpath(src, here))
    scen = {'base (a/w 0.3%, centring 0.1 mm rms, 0.005 deg, 1 nm, rates 0.1%)': (0.003, 0.1, 0.005, 1.0, 0.001),
            'tight (a/w 0.1%, 0.05 mm, 0.0025 deg, 0.5 nm, rates 0.1%)': (0.001, 0.05, 0.0025, 0.5, 0.001),
            'base with a/w 1%': (0.01, 0.1, 0.005, 1.0, 0.001)}
    for name, p in scen.items():
        print(name)
        for a in A:
            m, s, q = run(*p, a)
            print('   a=%.1f mm: mean %+.3f%%, std %.3f%%, 95%% interval [%+.3f, %+.3f]%%' % (a, m, s, q[0], q[1]))
        # one-at-a-time contributions (std, mean) at a = 2 mm
        names = ('a/w', 'centring', 'angle', 'filters', 'rates')
        out = []
        for i, nm in enumerate(names):
            pi = [0, 0, 0, 0, 0]; pi[i] = p[i]
            m, s, _ = run(*pi, 2.0)
            out.append('%s mean %+.3f std %.3f' % (nm, m, s))
        print('   a=2.0 mm, one at a time: ' + '; '.join(out))
