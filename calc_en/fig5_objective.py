import os, sys, json; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from figstyle import *
FIG = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'fig_en')
d = json.load(open('pad_scan.json')); x = np.array(d['x']); m = x <= 1.751
fig, ax = plt.subplots(1, 1, figsize=(9*CM, 6.2*CM))
for a, col, ls, mk in [('1500.0', C1, '-', 'o'), ('2000.0', C2, '--', 's'), ('3000.0', C3, '-.', '^')]:
    y = -100*np.array(d[a])
    ax.plot(x[m], y[m], color=col, ls=ls, label=r'$a=%s$ mm' % {'1500.0': '1.5', '2000.0': '2', '3000.0': '3'}[a])
ax.set_yscale('log'); ax.set_ylim(1e-3, 50); ax.set_xlim(0.2, 1.8)
ax.axvline(1.5, color=INK, lw=0.8, ls=(0, (1, 2.5))); ax.text(1.53, 2, r'$R_d=a+1.5\,w$', fontsize=7.5, rotation=90, va='center')
ax.set_xlabel(r'$(R_d-a)/w$'); ax.set_ylabel(r'$|\delta g/g|$, %')
ax.yaxis.set_major_formatter(FuncFormatter(lambda v, p: '{:g}'.format(v)))
ax.legend(loc='lower left', fontsize=7.5); comma(ax)
fig.tight_layout()
fig.savefig(FIG+'/fig5_objective.pdf'); fig.savefig(FIG+'/fig5_objective.png', dpi=300)
