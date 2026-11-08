import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from bbo import *
from spectra import thI, thII
from splitter import solve
Tmax = 0.92
def F(lam_nm, lc=650., fw=50., N=20):
    return Tmax*np.exp(-np.log(2)*np.abs(2*(lam_nm-lc)/fw)**N)
Om = np.linspace(-0.25, 0.25, 20001)
la = lam_of(Om)*1e3; lb = lam_of(-Om)*1e3
def spec(dk0L2=0.0, L=5000., typ='I'):
    if typ == 'I':
        d = dk_I(0, 0, 0, 0, Om, thI)*L/2 + dk0L2
    else:
        d = dk_II(0, 0, 0, 0, Om, thII)*L/2 + dk0L2
    return np.sinc(d/np.pi)**2
def err_pbs(S, c1=650., c2=650.):
    """error of eta1 (photon a in ch1) when g_F ignored: <F1F2>/(Tmax <F2>) - 1 ; and eta2"""
    F1 = F(la, c1); F2 = F(lb, c2)
    m12 = np.trapezoid(S*F1*F2, Om); m1 = np.trapezoid(S*F1, Om); m2 = np.trapezoid(S*F2, Om)
    return m12/(Tmax*m2)-1, m12/(Tmax*m1)-1
def err_npbs(S, cT=650., cR=650., T=0.5, eT=0.6, eR=0.5):
    """exact master formula (g=1, aperture ignored), solve with constant coefficients and Tmax"""
    w = S/np.trapezoid(S, Om)
    FTa, FTb, FRa, FRb = F(la, cT), F(lb, cT), F(la, cR), F(lb, cR)
    R = 1-T
    av = lambda x: np.trapezoid(w*x, Om)
    NT = T*eT*av(FTa+FTb) - (T*eT)**2*av(FTa*FTb)
    NR = R*eR*av(FRa+FRb) - (R*eR)**2*av(FRa*FRb)
    NC = T*R*eT*eR*av(FTa*FRb + FRa*FTb)
    kT, kR = solve(T, R, T, R, NT, NR, NC, 1.0)
    return kT/(eT*Tmax)-1, kR/(eR*Tmax)-1
if __name__ == '__main__':
    x = np.linspace(600, 700, 100001); y = F(x)/Tmax
    print('edge 10-90%%: %.2f nm'%(x[(y > 0.1) & (x > 650)].max() - x[(y > 0.9) & (x > 650)].max()))
    print('partner of 675: %.2f, of 625: %.2f'%(1/(2/650-1/675), 1/(2/650-1/625)))
    S0 = spec()
    print('PBS-type formula, exact PM: eta err %+.3f%%'%(100*err_pbs(S0)[0]), ' NPBS master: %+.3f %+.3f %%'%tuple(100*np.array(err_npbs(S0))))
    sh = np.linspace(-8, 8, 321); e = [err_pbs(S0, 650+s, 650+s)[0] for s in sh]
    i = np.argmax(e); print('best common shift %+.2f nm -> %+.3f%%'%(sh[i], 100*e[i]))
    for s in [-6, -5, +5, +6]:
        print('both filters shifted %+d nm: %+.2f%% (NPBS %+.2f%%)'%(s, 100*err_pbs(S0, 650+s, 650+s)[0], 100*err_npbs(S0, 650+s, 650+s)[0]))
    for s in [+5, -5]:
        e1, e2 = err_pbs(S0, 650+s, 650.)
        n1, n2 = err_npbs(S0, 650+s, 650.)
        print('only filter 1 shifted %+d nm: eta1 %+.2f%%, eta2 %+.2f%% | NPBS kT %+.2f%% kR %+.2f%%'%(s, 100*e1, 100*e2, 100*n1, 100*n2))
    for d in [0, 0.5, 1, 1.5, 2, 3, 4, 4.4, 5, -1, -2, -4]:
        S = spec(d)
        print('dk0L/2=%+.1f: PBS-type %+.2f%%  NPBS %+.2f%%'%(d, 100*err_pbs(S)[0], 100*err_npbs(S)[0]))
    print('type II exact PM: %+.4f%%'%(100*err_pbs(spec(typ='II'))[0]))
    # crystal angle <-> dk0
    th = thI; h = 1e-7
    kp = lambda t: 2*np.pi*n_e_theta(lam_p, t)/lam_p
    dkdth = (kp(th+h)-kp(th-h))/(2*h)
    np_ = n_e_theta(lam_p, th)
    print('dk0 L/2 per 0.01 deg external: %.3f (n_p=%.3f)'%(abs(dkdth)*np.radians(0.01)/np_*2500, np_))
