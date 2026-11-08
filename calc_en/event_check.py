"""Monte Carlo check of Eqs. (5), (9), and the linear estimate in Eq. (11)."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from aperture import g0_exact

def simulate(a, w, tt, rr, kT, kR, N=200_000_000, Rmax=None, seed=11, chunk=4_000_000):
    """tt=(t_a,t_b), rr=(r_a,r_b); a, w in mm. Returns counts (N_T, N_R, N_C) per generated pair."""
    rng = np.random.default_rng(seed)
    Rmax = Rmax or (a + 2.5*w)  # Neglect the negligible Gaussian tail.
    NT = NR = NC = 0
    for i in range(0, N, chunk):
        n = min(chunk, N - i)
        rho = rng.normal(0, w/2, (n, 2))
        rr_ = Rmax*np.sqrt(rng.random(n)); ph = 2*np.pi*rng.random(n)
        r = np.stack([rr_*np.cos(ph), rr_*np.sin(ph)], 1)
        A = [np.hypot(*(rho + r).T) < a, np.hypot(*(rho - r).T) < a]           # photons a, b
        det = []
        for j in (0, 1):
            u = rng.random(n)
            toT = u < tt[j]; toR = (u >= tt[j]) & (u < tt[j] + rr[j])           # remainder: lost in splitter
            v = rng.random(n)
            dT = A[j] & toT & (v < kT); dR = A[j] & toR & (v < kR)
            det.append((dT, dR))
        cT = det[0][0] | det[1][0]; cR = det[0][1] | det[1][1]
        cC = (det[0][0] & det[1][1]) | (det[0][1] & det[1][0])
        NT += cT.sum(); NR += cR.sum(); NC += cC.sum()
    return NT, NR, NC

def solve(NT, NR, NC, tt, rr, g):
    ta, tb = tt; ra, rb = rr
    S = ta*rb + ra*tb; nT, nR = NT/NC, NR/NC
    den = ta*tb*ra*rb - S**2*nT*nR
    kT = g*((ta+tb)*ra*rb - S*nT*(ra+rb))/den
    kR = g*((ra+rb)*ta*tb - S*nR*(ta+tb))/den
    return kT, kR

if __name__ == '__main__':
    w = 2.0
    cases = [('NPBS T=R=0.5', (0.5, 0.5), (0.5, 0.5), 0.70, 0.60),
             ('NPBS T=0.55,R=0.45', (0.55, 0.55), (0.45, 0.45), 0.70, 0.60),
             ('PBS ideal', (1.0, 0.0), (0.0, 1.0), 0.70, 0.60),
             ('PBS leak [Gavrilov2026]', (0.35, 0.007), (0.06, 0.39), 0.810, 0.771)]
    for a in (1.5, 3.0):
        g = g0_exact(a*1e3, w*1e3)
        for name, tt, rr, kT, kR in cases:
            NT, NR, NC = simulate(a, w, tt, rr, kT, kR)
            eT, eR = solve(NT, NR, NC, tt, rr, g)
            sig = 1/np.sqrt(NC)
            line = '%-26s a=%.1f mm g0=%.4f: kT %.4f->%.4f (%+.3f%%), kR %.4f->%.4f (%+.3f%%), stat ~%.2f%%' % (
                name, a, g, kT, eT, 100*(eT/kT-1), kR, eR, 100*(eR/kR-1), 100*sig)
            if name.startswith('PBS leak'):
                (tT, dRT), (dTR, tR) = tt, rr                                  # t_a=tau_T, t_b=Delta_RT, r_a=Delta_TR, r_b=tau_R
                lin1 = g*NC/NR*(tR + dTR)/(tT*tR + dTR*dRT)
                lin2 = g*NC/NT*(tT + dRT)/(tT*tR + dTR*dRT)
                line += '; linear Eq.(11): %+.2f%%, %+.2f%%' % (100*(lin1/kT-1), 100*(lin2/kR-1))
            print(line, flush=True)
