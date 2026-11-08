import numpy as np
from bbo import *
thI = theta_pm_I(); thII = theta_pm_II()
Om_b = 0.5*(Om_of_lam(0.625) - Om_of_lam(0.675))   # half-width of freq-symmetric band equal in width to 625-675 nm
def Omgrid(n=401, Omb=Om_b):
    x, wq = np.polynomial.legendre.leggauss(n)
    return x*Omb, wq*Omb
def G_theta(theta, L=5000., th=thI, dk=dk_I, Omb=Om_b, dth=0.0, n=201):
    """singles angular density vs external angle theta (rad), integrated over |Om|<Omb; dth = detuning (rad internal)"""
    Om, wq = Omgrid(n, Omb)
    T = np.atleast_1d(theta)[:, None]
    q = (w0+Om[None, :])/c*np.sin(T)
    d = dk(q, 0*q, -q, 0*q, Om[None, :], th+dth)*L/2
    return (np.sinc(d/np.pi)**2*wq).sum(1)
