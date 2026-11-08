import os, sys, json; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from aperture import *
def make_accept(z, f=16e3, rd=50., Ro=3000., dz=1.5e5, pupil=True, pad=True, dT=0.0):
    m = (z+dz)/z; Rd = z*rd/f
    def acc(rho, r, sgn):
        ok = np.ones(len(rho), bool)
        if pupil: ok &= np.hypot(*(rho + sgn*m*r).T) < Ro
        if pad:   ok &= np.hypot(*(r - sgn*np.array([z*dT/f, 0])).T) < Rd
        return ok
    return acc
if __name__ == '__main__':
    S = Setup(L=5000., z=2e6, w=2000.)
    out = {}
    # (A) pads only, several f
    for f in [16e3, 25e3, 35e3, 50e3]:
        rows = []
        for a in [500., 750., 1000., 1500., 2000., 2500., 3000.]:
            r0 = gfac(S, a, models=('M0',), N=400_000, seed=3)
            r1 = gfac(S, a, models=('M0',), N=400_000, seed=3, accept=make_accept(S.z, f=f, pupil=False))
            rows.append((a, r1['M0'][2]/r0['M0'][2]-1))
        out['pad_f%d' % (f/1e3)] = rows
        print('f=%d mm  Rd=%.2f mm :' % (f/1e3, S.z*50/f/1e3), ' '.join('a=%.2f:%+.2f%%' % (a/1e3, 100*d) for a, d in rows), flush=True)
    # detector offset 10 um, f=16
    for a in [1500., 3000.]:
        r0 = gfac(S, a, models=('M0',), N=400_000, seed=3)
        r1 = gfac(S, a, models=('M0',), N=400_000, seed=3, accept=make_accept(S.z, pupil=False, dT=10.))
        print('offset 10um a=%.1f: %+.3f%%' % (a/1e3, 100*(r1['M0'][2]/r0['M0'][2]-1)))
    # (B) pupils, f=16
    rows = []
    for a in [1000., 2000., 2500., 2750., 3000., 3500., 4000., 4500.]:
        r0 = gfac(S, a, models=('M0',), N=400_000, seed=4)
        r1 = gfac(S, a, models=('M0',), N=400_000, seed=4, accept=make_accept(S.z))
        rows.append((a, r0['M0'][0], r0['M0'][1], r1['M0'][0], r1['M0'][1]))
        print('pupil a=%.2f: singles %.1f%%, coinc %.1f%%, g change %+.2f%%' % (a/1e3, 100*r1['M0'][0]/r0['M0'][0], 100*r1['M0'][1]/r0['M0'][1], 100*(r1['M0'][2]/r0['M0'][2]-1)), flush=True)
    out['pupil'] = rows
    print('R_o/m = %.3f mm' % (3.0/((2e6+1.5e5)/2e6)))
    json.dump(out, open('accept.json', 'w'))
