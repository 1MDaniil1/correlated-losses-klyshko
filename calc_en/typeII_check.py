"""Estimate walk-off effects using incoherent averaging over crystal depth (Supplementary S7)."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from bbo import walkoff, lam_p, lam0
from spectra import thI, thII

def B(rho, a):
    x = np.clip(rho/a, 0, 1); return 2/np.pi*(np.arccos(x) - x*np.sqrt(1 - x*x))
def p2(a, w, d, n=801, nph=361):
    r = np.linspace(0, a, n); ph = np.linspace(0, 2*np.pi, nph)
    R, P = np.meshgrid(r, ph, indexing='ij')
    W = 2/(np.pi*w*w)*np.exp(-2*((R*np.cos(P) - d)**2 + (R*np.sin(P))**2)/w**2)
    return np.trapezoid(np.trapezoid(W*B(R, a)*R, ph, axis=1), r)

L = 5.0                                                  # mm
def walk(typ):
    if typ == 'II':
        return np.tan(abs(walkoff(lam_p, thII))), np.tan(abs(walkoff(lam0, thII)))
    return np.tan(abs(walkoff(lam_p, thI))), 0.0

if __name__ == '__main__':
    zeta = (np.arange(64) + 0.5)/64*L                     # midpoint rule over depth
    for typ in ('II', 'I'):
        rp, ra = walk(typ)
        s = rp*zeta + 0.5*ra*(L - zeta); d = s - s.mean()
        print('type %s: rho_p L = %.3f mm, rho_a L = %.3f mm, spread of s = %.3f mm, s_bar - rho_p L = %+.3f mm'
              % (typ, rp*L, ra*L, s.max() - s.min() + (s[1] - s[0]), s.mean() - rp*L))
        for w in (2.0, 1.0):
            row = []
            for a in (1.5, 2.0, 2.5, 3.0):
                row.append('a=%.1f: %+.3f%%' % (a, 100*(p2(a, w, 0)/np.mean([p2(a, w, x) for x in d]) - 1)))
            print('   w=%.0f mm: ' % w + ', '.join(row), flush=True)
