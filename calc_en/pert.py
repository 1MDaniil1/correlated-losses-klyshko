import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from aperture import Setup, g0_exact
from quad import g_quad
def r2c(a, w, n=1500):
    """<r^2> over pairs with both photons in aperture (thin crystal)"""
    rho = np.linspace(0, a, n); r = np.linspace(0, a, n)
    R, P = np.meshgrid(r, rho)
    with np.errstate(divide='ignore', invalid='ignore'):
        cc = (a**2-P**2-R**2)/(2*P*R)
    f = np.where(cc >= 1, 1., np.where(cc <= 0, 0., 1-2/np.pi*np.arccos(np.clip(cc, 0, 1))))
    f = np.nan_to_num(f, nan=1.)
    Wr = np.exp(-2*rho**2/w**2)
    num = np.trapezoid(rho*Wr*np.trapezoid(r[None, :]**3*f, r, axis=1), rho)
    den = np.trapezoid(rho*Wr*np.trapezoid(r[None, :]*f, r, axis=1), rho)
    return num/den
def kappa2(S, rfit=5000.):
    r = np.linspace(0, rfit, 501)
    G = (np.sinc(S.Dof(r)*S.L/2/np.pi)**2*S.wq).sum(1)
    x = r/1000.                                  # mm, for conditioning
    A = np.vstack([np.ones_like(x), x**2, x**4]).T
    co = np.linalg.lstsq(A, G, rcond=None)[0]
    return co[1]/co[0]/1e6                       # per um^2
if __name__ == '__main__':
    S = Setup(); w = 2000.
    k2 = kappa2(S)
    print('kappa2 = %.3e mm^-2, kappa_theta = %.0f rad^-2'%(k2*1e6, k2*S.z**2))
    GM1 = lambda r: (np.sinc(S.Dof(np.atleast_1d(r).ravel())*S.L/2/np.pi)**2*S.wq).sum(1).reshape(np.shape(r))
    for a in [1500., 2000., 2500., 3000.]:
        D = (a**2+w**2)/2 - r2c(a, w)
        ex = g_quad(GM1, a, w)/g_quad(lambda r: np.ones_like(r), a, w)-1
        print('a=%.1f  D=%.2f mm^2  <r2>c=%.2f  k2*D=%+.3f%%  exact M1/M0-1=%+.3f%%'%(a/1e3, D/1e6, r2c(a, w)/1e6, 100*k2*D, 100*ex))
