"""Full model (pump walk-off at the amplitude level + frequency nondegeneracy) for type-II phase matching
(Reviewer 1, major comment 2), compared with the incoherent-depth approximation of Section S7.

Same structure as model M3 of aperture.py, with two changes needed for type II (e -> oe, photon a extraordinary):
 * the phase mismatch of the difference variable is the exact vector dk_II(u, -u, Omega), which is not isotropic
   (it contains the term linear in u_x due to the walk-off of the e photon), so it is evaluated per sample;
 * the coefficient of the term linear in the sum variable Q_x, which sets the smearing of the generation region, is
   the effective walk-off rho_eff = -d(dk)/dQ_x (pump and e photon), found numerically (rho_p - rho_a/2 for type II).
The model is validated by running it for type I against M0/M1/M3 of aperture.py (reference_output/hier.json).
Outputs g_a (e photon, channel T), g_b (o photon, channel R) relative to the thin-crystal g0.
"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from bbo import dk_I, dk_II, walkoff, lam_p, w0, w_p, c
from spectra import Om_b, thI, thII
from aperture import Setup, samples

DK = {'I': (dk_I, thI), 'II': (dk_II, thII)}


def rho_eff(typ, h=1e-6):
    dk, th = DK[typ]
    return -(dk(h / 2, 0, h / 2, 0, 0., th) - dk(-h / 2, 0, -h / 2, 0, 0., th)) / (2 * h)


class SetupV(Setup):
    def __init__(self, typ, nOm, **kw):
        dk, th = DK[typ]
        super().__init__(nOm=nOm, th=th, rhop=rho_eff(typ), **kw)
        self.typ, self.dk, self.thv = typ, dk, th
        ka = (w0 + self.Om) / c; kb = (w0 - self.Om) / c
        self.ufac = 2 * ka * kb / (self.z * w_p / c)           # u = ufac * r, per node
        # range of L*D/2 for the R table: vector mismatch over the sampled r
        rr = np.linspace(-4 * 3000., 4 * 3000., 201)
        Dx = dk(self.ufac[None, :] * rr[:, None], 0, -self.ufac[None, :] * rr[:, None], 0, self.Om[None, :], th)
        self.D = Dx                                            # only used for dmax in Rtab

    def Dvec(self, r):                                         # r: (N,2) -> (N,nOm)
        ux = self.ufac[None, :] * r[:, :1]; uy = self.ufac[None, :] * r[:, 1:]
        return self.dk(ux, uy, -ux, -uy, self.Om[None, :], self.thv)


def kernel(S, model, rho, r):
    if model == 'M0':
        return np.full(len(rho), S.wq.sum())
    D = S.Dvec(r)
    if model == 'M1':
        return (np.sinc(D * S.L / 2 / np.pi)**2 * S.wq).sum(1)
    sh = rho[:, None, :] + S.eps[None, :, None] * r[:, None, :]
    Wr = np.exp(-2 * ((sh**2).sum(2) - (rho**2).sum(1)[:, None]) / S.w**2)
    if model == 'M3':
        return (Wr * S.Rfast(sh[:, :, 0], D * S.L / 2) * S.wq).sum(1)
    raise ValueError(model)


def gab(S, a, models=('M0', 'M1', 'M3'), N=400_000, seed=1, chunk=20_000):
    """g_a = P(photon a passes)/P(both pass), g_b likewise for photon b (common random numbers)."""
    rho_all, u_all, v_all = samples(N, a, S.w, seed)
    acc = {m: np.zeros(3) for m in models}
    for i in range(0, N, chunk):
        rho, u, v = rho_all[i:i + chunk], u_all[i:i + chunk], v_all[i:i + chunk]
        inc = (np.hypot(*(rho + u).T) < a) & (np.hypot(*(rho - u).T) < a)
        for m in models:
            acc[m] += [(inc * kernel(S, m, rho, u)).sum(),           # both photons, r = u
                       kernel(S, m, rho, v - rho).sum(),             # photon a at v
                       kernel(S, m, rho, rho - v).sum()]             # photon b at v
    return {m: (acc[m][1] / acc[m][0], acc[m][2] / acc[m][0]) for m in models}


if __name__ == '__main__':
    for typ in ('I', 'II'):
        print('type %s: effective walk-off rho_eff L = %+.3f mm (pump rho_p L = %.3f mm)'
              % (typ, rho_eff(typ) * 5, np.tan(abs(walkoff(lam_p, DK[typ][1]))) * 5))
    S1 = SetupV('I', 41); S1.Rtab()
    for a in (1500., 2500.):
        r = gab(S1, a)
        print('type I  a=%.1f: M1 %+.3f%%  M3 %+.3f%%  (M3: g_a/g_b-1 %+.4f%%)' % (
            a / 1e3, 100 * (r['M1'][0] / r['M0'][0] - 1), 100 * (r['M3'][0] / r['M0'][0] - 1),
            100 * (r['M3'][0] / r['M3'][1] - 1)), flush=True)
    for w in (2000., 1000.):
        S2 = SetupV('II', 241, w=w); S2.Rtab()
        for a in (1500., 2000., 2500., 3000.):
            r = gab(S2, a)
            print('type II w=%.0f a=%.1f: M1 %+.3f%%  M3 g_a %+.3f%%  g_b %+.3f%%  g_a/g_b-1 %+.4f%%' % (
                w / 1e3, a / 1e3, 100 * (r['M1'][0] / r['M0'][0] - 1), 100 * (r['M3'][0] / r['M0'][0] - 1),
                100 * (r['M3'][1] / r['M0'][1] - 1), 100 * (r['M3'][0] / r['M3'][1] - 1)), flush=True)
