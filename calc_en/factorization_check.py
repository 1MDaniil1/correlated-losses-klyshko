"""Compare the factorized and exact estimates in the finite-length model (Supplementary S8)."""
import os, sys, itertools, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.stats import ncx2
from bbo import *
from spectra import thI, Om_b
from filters import F, Tmax

L, z, w = 5000., 2e6, 2000.                      # um
Om = np.linspace(-0.14, 0.14, 1401)              # rad/fs, covers 625-675 nm band shifted by +-5 nm
lam_a, lam_b = lam_of(Om)*1e3, lam_of(-Om)*1e3    # nm
ka, kb, kp = (w0+Om)/c, (w0-Om)/c, w_p/c

def S12(a, r):
    """S1(r)=P(|rho-r|<a), S2(r)=P(|rho+r|<a,|rho-r|<a) for rho ~ |W|^2 (gaussian, radius w)"""
    sig = w/2
    S1 = ncx2.cdf((a/sig)**2, 2, (r/sig)**2)
    rho = np.linspace(0, a, 900); phi = np.linspace(0, np.pi, 721)
    R, P = np.meshgrid(rho, phi, indexing='ij'); x, y = R*np.cos(P), R*np.sin(P)
    wgt = (2/(np.pi*w**2))*np.exp(-2*R**2/w**2)*R*2*(rho[1]-rho[0])*(phi[1]-phi[0])
    S2 = np.array([np.sum(wgt*(((x+rr)**2+y**2 < a*a) & ((x-rr)**2+y**2 < a*a))) for rr in r])
    return S1, S2

def deviation(a, x0, s1, s2, r, S1, S2):
    q = 2*ka[None, :]*kb[None, :]*r[:, None]/(z*kp)
    d = dk_I(q, 0*q, -q, 0*q, Om[None, :], thI)*L/2 + x0
    G = np.sinc(d/np.pi)**2                                    # (nr, nOm)
    F1, F2 = F(lam_a, 650+s1), F(lam_b, 650+s2)
    rect = (np.abs(Om) < Om_b).astype(float)
    I = lambda X, Sx: np.sum(Sx[:, None]*G*X[None, :]*r[:, None])
    exact = I(F1*F2, S2)/I(F2, S1)
    g = I(rect, S1)/I(rect, S2)
    G0 = G[0]; gF = Tmax*np.sum(F2*G0)/np.sum(F1*F2*G0)
    return exact*g*gF/Tmax - 1

if __name__ == '__main__':
    shifts = [-5, -2.5, 0, 2.5, 5]; dets = [-2, -1, -0.5, 0, 0.5, 1, 2]
    out = {}
    for a in [1500., 2000., 3000.]:
        r = np.linspace(0, a+4*w, 600); S1, S2 = S12(a, r)
        for x0, s1, s2 in itertools.product(dets, shifts, shifts):
            out[(a, x0, s1, s2)] = deviation(a, x0, s1, s2, r, S1, S2)
        print('a=%.1f mm done' % (a/1e3), flush=True)
    def worst(cond):
        k = max((k for k in out if cond(k)), key=lambda k: abs(out[k])); return k, out[k]
    print('nominal (dk0=0, no shifts): ' + ', '.join('a=%.1f: %+.4f%%' % (a/1e3, 100*out[(a, 0, 0, 0)]) for a in [1500., 2000., 3000.]))
    for lab, cond in [('|dk0L/2|<=0.5, |shifts|<=2.5 nm (budget tolerances)', lambda k: abs(k[1]) <= 0.5 and max(abs(k[2]), abs(k[3])) <= 2.5),
                      ('|dk0L/2|<=1, |shifts|<=2.5 nm', lambda k: abs(k[1]) <= 1 and max(abs(k[2]), abs(k[3])) <= 2.5),
                      ('|dk0L/2|<=1, |shifts|<=5 nm', lambda k: abs(k[1]) <= 1),
                      ('|dk0L/2|<=2, |shifts|<=5 nm', lambda k: True)]:
        k, v = worst(cond); print('max |dev| for %s: %+.3f%% at a=%.1f, dk0L/2=%+g, shifts (%+g,%+g)' % (lab, 100*v, k[0]/1e3, k[1], k[2], k[3]))
    json.dump([[*k, v] for k, v in out.items()], open('factorization.json', 'w'))
