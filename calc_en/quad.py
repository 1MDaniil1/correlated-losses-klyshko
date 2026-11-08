"""Deterministic radial quadrature for isotropic G(r) (models M0, M1) -- independent check of MC."""
import numpy as np
from scipy.special import i0e
def g_quad(Gfun, a, w, nr=1500, nrho=1500, rmax=None):
    rmax = rmax or (a + 6*w)
    # Pc
    rho = np.linspace(0, a, nrho); r = np.linspace(0, a, nr)
    R, P = np.meshgrid(r, rho)
    with np.errstate(divide='ignore', invalid='ignore'):
        cc = (a**2 - P**2 - R**2)/(2*P*R)
    f = np.where(cc >= 1, 1.0, np.where(cc <= 0, 0.0, 1 - 2/np.pi*np.arccos(np.clip(cc, 0, 1))))
    f = np.nan_to_num(f, nan=1.0)
    Wr = (2/(np.pi*w**2))*np.exp(-2*rho**2/w**2)
    inner = np.trapezoid(2*np.pi*r[None, :]*f*Gfun(r)[None, :], r, axis=1)
    Pc = np.trapezoid(2*np.pi*rho*Wr*inner, rho)
    # Ps
    rr = np.linspace(0, rmax, 4000); p1 = np.linspace(0, a, 1500)
    RR, P1 = np.meshgrid(rr, p1)
    Qint = (2/(np.pi*w**2))*2*np.pi*np.exp(-2*(P1-RR)**2/w**2)*i0e(4*P1*RR/w**2)
    Q = np.trapezoid(P1*Qint, p1, axis=0)
    Ps = np.trapezoid(2*np.pi*rr*Gfun(rr)*Q, rr)
    return Ps/Pc
