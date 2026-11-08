"""Estimate geometric and spectral contributions to the accuracy budget (Sec. 4.2)."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from filters import spec, err_pbs

def B(rho, a):
    x = np.clip(rho/a, 0, 1); return 2/np.pi*(np.arccos(x) - x*np.sqrt(1 - x*x))
def g0d(a, w, d=0.0, n=1201, nph=721):
    r = np.linspace(0, a, n); ph = np.linspace(0, 2*np.pi, nph)
    R, P = np.meshgrid(r, ph, indexing='ij')
    W = 2/(np.pi*w*w)*np.exp(-2*((R*np.cos(P) - d)**2 + (R*np.sin(P))**2)/w**2)
    return 1/np.trapezoid(np.trapezoid(W*B(R, a)*R, ph, axis=1), r)

w = 2.0
# Crystal rotation by 0.005 deg toward the single-band spectrum.
import re
def read_detune():
    here = os.path.dirname(os.path.abspath(__file__))
    for f in (os.path.join(here, 'out_detune.txt'), os.path.join(here, 'reference_output', 'out_detune.txt')):
        if os.path.exists(f):
            m3 = {(float(x), float(a)): float(v) for x, a, v in
                  re.findall(r'Dk0L/2=([+-][\d.]+).*?a=([\d.]+): M1 [+-][\d.]+%\s+M3 ([+-][\d.]+)%', open(f).read())}
            # Convert the tabulated correction to the relative change in g.
            return {a: 100*((1 + m3[(-0.33, a)]/100)/(1 + m3[(0.0, a)]/100) - 1) for (x, a) in m3 if x == 0.0 and (-0.33, a) in m3}, f
    raise FileNotFoundError('run run_detune.py > out_detune.txt first')
ANG_G, ANG_SRC = read_detune()
S0 = spec(0); e0 = err_pbs(S0)[0]
# Include the corresponding change in g_F.
e_rot = err_pbs(spec(-0.33))[0]
DGF = 100*((1 + e0)/(1 + e_rot) - 1)          # g_F change for Dk0L/2: 0 -> -0.33
ANG = {a: 100*((1 + v/100)*(1 + DGF/100) - 1) for a, v in ANG_G.items()}
def filt(s):  # Maximum change for a common filter shift of +/-s nm.
    return max(abs(100*(err_pbs(S0, 650 + x, 650 + x)[0] - e0)) for x in (s, -s))
RATES = 0.1

def contrib(a, aw, d, ang_frac, fs):
    sa = abs((np.log(g0d(a*1.01, w)) - np.log(g0d(a*0.99, w)))/np.log(1.01/0.99))
    return dict(aw=sa*aw, cen=100*(g0d(a, w, d)/g0d(a, w) - 1), ang=ANG[a]*ang_frac, filt=filt(fs), rates=RATES), sa

def quad(c, keys=('aw', 'cen', 'ang', 'filt', 'rates')): return np.sqrt(sum(c[k]**2 for k in keys))

if __name__ == '__main__':
    print('crystal-angle term: g from', os.path.relpath(ANG_SRC), {a: round(v, 3) for a, v in sorted(ANG_G.items())},
          '; g_F change %+.4f%%; combined g*g_F' % DGF, {a: round(v, 3) for a, v in sorted(ANG.items())})
    print('centring g(d)/g(0)-1, %:')
    for a in (1.5, 2.0, 2.5, 3.0):
        print('  a=%.1f: ' % a + ' '.join('d=%.2f mm %+.3f' % (d, 100*(g0d(a, w, d)/g0d(a, w) - 1)) for d in (0.05, 0.1, 0.25)))
    print('filter shift +-0.5/1/2 nm: %.3f %.3f %.3f %%' % (filt(0.5), filt(1), filt(2)))
    scen = {'base (a/w 0.3%, 0.1 mm, 0.005 deg, +-1 nm)': (0.3, 0.1, 1.0, 1.0),
            'a, w independent, 0.3% each':                (0.3*np.sqrt(2), 0.1, 1.0, 1.0),
            'a/w 1%':                                     (1.0, 0.1, 1.0, 1.0),
            'tight (0.1%, 0.05 mm, 0.0025 deg, +-0.5 nm)': (0.1, 0.05, 0.5, 0.5)}
    for name, (aw, d, af, fs) in scen.items():
        out = []
        for a in (1.5, 2.0, 2.5):
            c, sa = contrib(a, aw, d, af, fs)
            q = quad(c); cons = c['cen'] + c['ang'] + quad(c, ('aw', 'filt', 'rates'))
            out.append('a=%.1f: %s -> quad %.2f%%, conservative %.2f%%' % (a, ' '.join('%s %.3f' % kv for kv in c.items()), q, cons))
        print(name); [print('   ', o) for o in out]
    sens = lambda a: abs((np.log(g0d(a*1.01, w)) - np.log(g0d(a*0.99, w)))/np.log(1.01/0.99))
    print('dln g/dln a (thin crystal, no pupils):', ' '.join('a=%.1f %.3f' % (a, sens(a)) for a in (1.5, 2.0, 2.5, 3.0)))
