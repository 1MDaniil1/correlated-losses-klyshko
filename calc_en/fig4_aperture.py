import os, sys, json; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from figstyle import *
FIG = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'fig_en')
from aperture import Setup
from quad import g_quad
from pert import kappa2, r2c
h = {float(k): v for k, v in json.load(open('hier2.json')).items()}
A = np.array(sorted(h)); 
S = Setup(); k2 = kappa2(S); w = 2000.
GM1 = lambda r: (np.sinc(S.Dof(np.atleast_1d(r).ravel())*S.L/2/np.pi)**2*S.wq).sum(1).reshape(np.shape(r))
ac = np.linspace(500, 3200, 12)
m1q = np.array([g_quad(GM1, a, w)/g_quad(lambda r: np.ones_like(r), a, w)-1 for a in ac])
pert = np.array([k2*((a**2+w**2)/2 - r2c(a, w)) for a in ac])
sL = json.load(open('scan_L.json')); sz = json.load(open('scan_z.json'))
fig, axs = plt.subplots(1, 3, figsize=(16*CM, 5.6*CM))
ax = axs[0]
ax.plot(ac/1e3, 100*m1q, color=C1, label='finite length')
ax.plot(ac/1e3, 100*pert, color=INK, ls='--', lw=1.0, label=r'estimate (16)')
ax.plot(A/1e3, [100*h[a]['M3'] for a in A], color=C2, ls='-.', label='full model')
ax.set_xlabel(r'$a$, mm'); ax.set_ylabel(r'$g/g_0-1$, %'); ax.set_xlim(0.5, 3.2); ax.set_ylim(0, 1.3)
ax.legend(loc='upper left', fontsize=7, handlelength=1.6, borderaxespad=0.3); comma(ax); letter(ax, 'a')
for ax, data, key, xl, xs in [(axs[1], sL, 'L', r'$L$, mm', 1e3), (axs[2], sz, 'z', r'$z$, m', 1e6)]:
    x = np.array([d[key] for d in data])/xs
    for a, col, ls_full, ls_fin in [(1500, C1, '-', ':'), (3000, C2, '--', '-.')]:
        ax.plot(x, [100*d['a%d' % a]['M3'] for d in data], color=col, ls=ls_full, label=r'full, $a=%s$ mm' % ('1.5' if a == 1500 else '3'))
        ax.plot(x, [100*d['a%d' % a]['M1'] for d in data], color=col, ls=ls_fin, lw=1.2, label=r'finite length, $a=%s$ mm' % ('1.5' if a == 1500 else '3'))
    ax.set_xlabel(xl); ax.set_ylabel(r'$g/g_0-1$, %'); comma(ax)
axs[1].set_xlim(0, 21); axs[1].set_ylim(0, 9.2); letter(axs[1], 'b')
axs[2].set_xlim(0.4, 4.1); axs[2].set_ylim(0, None); letter(axs[2], 'c', x=0.86)
axs[1].legend(loc='upper left', bbox_to_anchor=(0.0, 1.0), fontsize=6.8, handlelength=2.4)
fig.tight_layout(w_pad=1.0)
fig.savefig(FIG+'/fig4_aperture.pdf'); fig.savefig(FIG+'/fig4_aperture.png', dpi=300)
