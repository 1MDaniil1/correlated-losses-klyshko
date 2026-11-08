import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from figstyle import *
FIG = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'fig_en')
p = dict(tau1=0.35, tau2=0.39, eta1=0.810, eta2=0.771)
def d1(D12, g): t2, e2 = p['tau2'], p['eta2']; return e2*t2*D12/(g*(t2+D12) - e2*t2*D12)
def d2(D21, g): t1, e1 = p['tau1'], p['eta1']; return e1*t1*D21/(g*(t1+D21) - e1*t1*D21)
fig, axs = plt.subplots(1, 2, figsize=(16*CM, 6*CM))
x1 = np.linspace(0, 0.12, 200); x2 = np.linspace(0, 0.03, 200)
st = [(1, C1, '-', 'o'), (2, C2, '--', 's'), (3, C3, '-.', '^')]
for ax, x, fn, xl, x0 in [(axs[0], x1, d1, r'$\Delta_{TR}$', 0.06), (axs[1], x2, fn2 := d2, r'$\Delta_{RT}$', 0.007)]:
    for g, col, ls, mk in st:
        ax.plot(x, 100*fn(x, g), color=col, ls=ls, label=r'$g=%d$' % g)
        ax.plot([x0], [100*fn(x0, g)], marker=mk, color=col, ls='none', mec='white', mew=0.6)
    ax.axvline(x0, color=GRAY, lw=0.7, ls=':')
    ax.set_xlabel(xl); ax.set_xlim(x[0], x[-1]); ax.set_ylim(0, None)
    comma(ax)
axs[0].set_ylabel(r'$\delta\eta_T/\eta_T$, %'); axs[1].set_ylabel(r'$\delta\eta_R/\eta_R$, %')
axs[0].legend(loc='upper left', bbox_to_anchor=(0.06, 0.86))
letter(axs[0], 'a'); letter(axs[1], 'b')
fig.tight_layout(w_pad=2.5)
fig.savefig(FIG+'/fig2_splitter.pdf'); fig.savefig(FIG+'/fig2_splitter.png', dpi=300)
for g in (1, 2, 3): print(g, round(100*d1(0.06, g), 2), round(100*d2(0.007, g), 2))
