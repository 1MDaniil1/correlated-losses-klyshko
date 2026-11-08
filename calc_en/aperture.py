"""Pair transmission through a common circular aperture: models M0..M3 (type I).
Positions in um. Common random numbers across models."""
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from bbo import *
from spectra import Om_b, thI

def w0_for(w, z, M2=1.0):
    """pump waist at crystal giving virtual-beam radius w at distance z (larger root)"""
    zr_fac = M2*lam_p/np.pi
    # w^2 = w0^2 + (zr_fac*z)^2 / w0^2
    b = (zr_fac*z)**2
    w0sq = (w**2 + np.sqrt(w**4 - 4*b))/2
    return np.sqrt(w0sq)

def g0_exact(a, w):
    rho = np.linspace(0, a, 20001)
    area = 2*a**2*np.arccos(np.clip(rho/a, -1, 1)) - 2*rho*np.sqrt(np.clip(a**2-rho**2, 0, None))
    Pc = np.trapezoid(2*np.pi*rho*(2/(np.pi*w**2))*np.exp(-2*rho**2/w**2)*area, rho)
    return np.pi*a**2/Pc

class Setup:
    def __init__(self, L=5000., z=2e6, w=2000., nOm=41, Omb=Om_b, M2=1.0, rmax=3e4, th=thI, rhop=None):
        self.L, self.z, self.w, self.M2 = L, z, w, M2
        x, wq = np.polynomial.legendre.leggauss(nOm)
        self.Om, self.wq = x*Omb, wq*Omb
        self.eps = self.Om/w0
        self.rg = np.linspace(0, rmax, 3001)
        ka = (w0+self.Om)/c; kb = (w0-self.Om)/c; kp = w_p/c
        q = 2*ka[None, :]*kb[None, :]*self.rg[:, None]/(z*kp)       # (nr, nOm)
        self.D = dk_I(q, 0*q, -q, 0*q, self.Om[None, :], th)         # exact plane-wave mismatch
        self.rhop = abs(walkoff(lam_p, th)) if rhop is None else rhop
        self.w0 = w0_for(w, z, M2)
        self._R = None
    def Dof(self, r):  # r: (N,) -> (N, nOm)
        return np.stack([np.interp(r, self.rg, self.D[:, k]) for k in range(len(self.Om))], 1)
    def Rtab(self, nX=161, nd=321, nQ=1201):
        """R(X,D) = |F(X,D)|^2/|W_x(X)|^2 with pump walk-off (amplitude level)"""
        w0_, z, L, rp = self.w0, self.z, self.L, self.rhop
        kp_eff = w_p/c/self.M2
        Xg = np.linspace(-5*self.w, 5*self.w, nX)
        dmax = np.abs(self.D*L/2).max() + 6
        nd = max(nd, int(2*dmax/0.06))
        dg = np.linspace(-dmax, dmax, nd)                   # L*D/2
        Q = np.linspace(-8/w0_, 8/w0_, nQ); dQ = Q[1]-Q[0]
        v = np.exp(-Q**2*w0_**2/4 - 1j*Q**2*z/(2*kp_eff))
        E = np.exp(1j*np.outer(Xg, Q))*v[None, :]            # (nX,nQ)
        Wx = E.sum(1)*dQ
        arg = dg[:, None] - rp*Q[None, :]*L/2               # (nd,nQ)
        S = np.sinc(arg/np.pi)
        F = (E @ S.T.astype(complex))*dQ                     # (nX,nd)
        R = np.abs(F)**2/np.abs(Wx[:, None])**2
        self._R = RegularGridInterpolator((Xg, dg), R, bounds_error=False, fill_value=None)
        self._Rgrid = (Xg, dg, R)
        return R
    def Rfast(self, X, d):
        Xg, dg, R = self._Rgrid
        fx = np.clip((X-Xg[0])/(Xg[1]-Xg[0]), 0, len(Xg)-1.000001); ix = fx.astype(int); tx = fx-ix
        fd = np.clip((d-dg[0])/(dg[1]-dg[0]), 0, len(dg)-1.000001); idd = fd.astype(int); td = fd-idd
        return ((1-tx)*(1-td)*R[ix, idd] + tx*(1-td)*R[ix+1, idd] + (1-tx)*td*R[ix, idd+1] + tx*td*R[ix+1, idd+1])

def samples(N, a, w, seed=1):
    rng = np.random.default_rng(seed)
    rho = rng.normal(0, w/2, (N, 2))
    def disk(n):
        rr = a*np.sqrt(rng.random(n)); ph = 2*np.pi*rng.random(n)
        return np.stack([rr*np.cos(ph), rr*np.sin(ph)], 1)
    return rho, disk(N), disk(N)

def kernel(S, model, rho, r):
    """K = T/|W(rho)|^2 integrated over Omega with weights -> (N,)"""
    if model == 'M0':
        return np.full(len(rho), S.wq.sum())
    rn = np.hypot(r[:, 0], r[:, 1])
    D = S.Dof(rn)                                   # (N,nOm)
    if model in ('M1', 'M1fix'):
        return (np.sinc(D*S.L/2/np.pi)**2*S.wq).sum(1)
    sh = rho[:, None, :] + S.eps[None, :, None]*r[:, None, :]   # (N,nOm,2)
    Wr = np.exp(-2*((sh**2).sum(2) - (rho**2).sum(1)[:, None])/S.w**2)
    if model == 'M2':
        return (Wr*np.sinc(D*S.L/2/np.pi)**2*S.wq).sum(1)
    if model == 'M3':
        if S._R is None: S.Rtab()
        R = S.Rfast(sh[:, :, 0], D*S.L/2)
        return (Wr*R*S.wq).sum(1)
    raise ValueError(model)

def gfac(S, a, models=('M0', 'M1', 'M2', 'M3'), N=1_000_000, seed=1, chunk=200_000, accept=None):
    """returns dict model -> (Ps, Pc, g). accept(rho, r, photon_sign) -> extra acceptance per photon"""
    rho_all, u_all, v_all = samples(N, a, S.w, seed)
    out = {m: [0., 0.] for m in models}
    for i in range(0, N, chunk):
        rho, u, v = rho_all[i:i+chunk], u_all[i:i+chunk], v_all[i:i+chunk]
        inc = (np.hypot(*(rho+u).T) < a) & (np.hypot(*(rho-u).T) < a)
        rs = v - rho                                 # photon a at v=rho+rs
        if accept is not None:
            inc = inc & accept(rho, u, +1) & accept(rho, u, -1)
            accs = accept(rho, rs, +1)
        else:
            accs = 1.0
        for m in models:
            out[m][1] += (inc*kernel(S, m, rho, u)).sum()
            out[m][0] += (accs*kernel(S, m, rho, rs)).sum()
    res = {}
    for m in models:
        Ps, Pc = np.pi*a**2*out[m][0]/N, np.pi*a**2*out[m][1]/N
        res[m] = (Ps, Pc, Ps/Pc)
    return res
