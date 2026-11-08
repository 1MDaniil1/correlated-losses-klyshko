"""Compare factorized and exact estimates (Supplementary S8).
Run with: python factorization_full_check.py DK0L2 A_um N NOM [SHIFTS]
"""
import os, sys, itertools, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import brentq
from aperture import Setup, samples
from bbo import dk_I, lam_of, w0
from spectra import thI, Om_b
from filters import F, Tmax

L = 5000.
def dk0(th): return dk_I(0., 0., 0., 0., 0., th)*L/2
OMB = 0.14

def kern(S, model, rho, r, wv):
    rn = np.hypot(r[:, 0], r[:, 1]); D = S.Dof(rn)
    if model == 'M1':
        return (np.sinc(D*S.L/2/np.pi)**2*wv).sum(1)
    sh = rho[:, None, :] + S.eps[None, :, None]*r[:, None, :]
    Wr = np.exp(-2*((sh**2).sum(2) - (rho**2).sum(1)[:, None])/S.w**2)
    R = S.Rfast(sh[:, :, 0], D*S.L/2)
    return (Wr*R*wv).sum(1)

def run(x0, a, shifts, N=int(sys.argv[3]), seed=3, nOm=int(sys.argv[4]), models=('M1', 'M3')):
    th = thI if x0 == 0 else brentq(lambda t: dk0(t) - x0, thI - 0.01, thI + 0.01)
    S = Setup(th=th, nOm=nOm, Omb=OMB); S.Rtab()
    Om = S.Om
    lam_a = lam_of(Om)*1e3; lam_b = lam_of(-Om)*1e3
    rect = (np.abs(Om) < Om_b).astype(float)*S.wq
    rho_all, u_all, v_all = samples(N, a, S.w, seed)
    res = {}
    # Use the collinear spectrum for g_F.
    G0 = np.sinc((dk_I(0, 0, 0, 0, Om, th)*L/2)/np.pi)**2
    out = {}
    for m in models:
        acc = {}
        for i in range(0, N, 50_000):
            rho, u, v = rho_all[i:i+50_000], u_all[i:i+50_000], v_all[i:i+50_000]
            inc = (np.hypot(*(rho+u).T) < a) & (np.hypot(*(rho-u).T) < a)
            ra = v - rho          # Photon a coordinate.
            rb = rho - v          # Photon b coordinate.
            terms = {'Pc_rect': (inc, u, rect), 'Ps_rect': (1.0, ra, rect)}
            for (s1, s2) in shifts:
                F1 = F(lam_a, 650+s1); F2 = F(lam_b, 650+s2)
                terms[('Pc', s1, s2)] = (inc, u, F1*F2*S.wq)
                terms[('Pb', s1, s2)] = (1.0, rb, F2*S.wq)
            for k, (msk, r, wv) in terms.items():
                acc[k] = acc.get(k, 0.) + (msk*kern(S, m, rho, r, wv)).sum()
        g = acc['Ps_rect']/acc['Pc_rect']
        for (s1, s2) in shifts:
            F1 = F(lam_a, 650+s1); F2 = F(lam_b, 650+s2)
            exact = acc[('Pc', s1, s2)]/acc[('Pb', s1, s2)]
            gF = Tmax*np.sum(F2*G0*S.wq)/np.sum(F1*F2*G0*S.wq)
            out[(m, s1, s2)] = exact*g*gF/Tmax - 1
    return out

if __name__ == '__main__':
    x0 = float(sys.argv[1]); a = float(sys.argv[2])
    vals = [float(v) for v in sys.argv[5].split(',')] if len(sys.argv) > 5 else [-2.5, 0, 2.5]
    sh = [(s1, s2) for s1 in vals for s2 in vals]
    t = time.time()
    o = run(x0, a, sh)
    for (m, s1, s2), v in sorted(o.items()):
        print('x0=%+.2f a=%.1f %s shifts(%+.1f,%+.1f): %+.4f%%' % (x0, a/1e3, m, s1, s2, 100*v))
    print('time %.0fs' % (time.time()-t), flush=True)
