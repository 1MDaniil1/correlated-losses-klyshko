import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from bbo import *
from spectra import Om_b, thI

def rates(ta, ra, tb, rb, kT, kR, g):
    """master formula with constant coefficients; p2=1, p1=g"""
    NT = g*kT*(ta+tb) - kT**2*ta*tb
    NR = g*kR*(ra+rb) - kR**2*ra*rb
    NC = kT*kR*(ta*rb+ra*tb)
    return NT, NR, NC
def solve(ta, ra, tb, rb, NT, NR, NC, g):
    S = ta*rb+ra*tb; nT, nR = NT/NC, NR/NC
    D = ta*tb*ra*rb - S**2*nT*nR
    return g*((ta+tb)*ra*rb - S*nT*(ra+rb))/D, g*((ra+rb)*ta*tb - S*nR*(ta+tb))/D

# --- PBS with leakage, Gavrilov notation: photon a -> ch1 tau1, ch2 D12 ; photon b -> ch2 tau2, ch1 D21
def pbs_errors(tau1, tau2, D21, D12, eta1, eta2, g):
    N1, N2, NC = rates(tau1, D12, D21, tau2, eta1, eta2, g)
    e1, e2 = solve(tau1, D12, D21, tau2, N1, N2, NC, g)
    S = tau1*tau2 + D12*D21
    lin1 = NC/N2*g*(tau2+D12)/S        # Gavrilov Eq.(13)
    lin2 = NC/N1*g*(tau1+D21)/S        # Eq.(14)
    an1 = eta2*tau2*D12/(g*(tau2+D12) - eta2*tau2*D12)
    an2 = eta1*tau1*D21/(g*(tau1+D21) - eta1*tau1*D21)
    return (e1/eta1-1, e2/eta2-1), (lin1/eta1-1, lin2/eta2-1), (an1, an2)

if __name__ == '__main__':
    p = dict(tau1=0.35, tau2=0.39, D21=0.007, D12=0.06, eta1=0.810, eta2=0.771)
    for g in [1, 1.5, 2, 3]:
        ex, lin, an = pbs_errors(**p, g=g)
        print('g=%.1f exact-check %.1e %.1e | linear error eta1 %+.2f%%  eta2 %+.2f%% | analytic %+.2f%% %+.2f%%'%(g, *ex, 100*lin[0], 100*lin[1], 100*an[0], 100*an[1]))
    # NPBS naive Klyshko
    T = 0.5; R = 0.5
    for kR in [0.1, 0.3, 0.6]:
        for g in [1, 3]:
            NT, NR, NC = rates(T, R, T, R, 0.5, kR, g)
            print('NPBS T=R=0.5 kR=%.1f g=%d: (NC/NR) g / kT = %.4f  (2T/(2-kR R/g)=%.4f)'%(kR, g, NC/NR*g/0.5, 2*T/(2-kR*R/g)))
    # --- NPBS dispersion: T = T0 + T1*Om/Om_b (linear), R = 1-T
    Om = np.linspace(-Om_b, Om_b, 4001)
    Sp = np.sinc(dk_I(0, 0, 0, 0, Om, thI)*5000/2/np.pi)**2
    Sp /= np.trapezoid(Sp, Om)
    m2 = np.trapezoid(Sp*(Om/Om_b)**2, Om)
    T0 = 0.5; kT, kR, g = 0.3, 0.25, 1.0
    for dT in [0.02, 0.05, 0.10]:
        TT = T0**2 - dT**2*m2; RR = (1-T0)**2 - dT**2*m2; TRs = 2*T0*(1-T0) + 2*dT**2*m2
        NT = g*kT*2*T0 - kT**2*TT; NR = g*kR*2*(1-T0) - kR**2*RR; NC = kT*kR*TRs
        eT, eR = solve(T0, 1-T0, T0, 1-T0, NT, NR, NC, g)
        print('dT=+-%.2f: error kT %+.3f%%, kR %+.3f%%  (<(Om/Omb)^2>=%.3f)'%(dT, 100*(eT/kT-1), 100*(eR/kR-1), m2))
