import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from figstyle import *
FIG = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'fig_en')
# (label, lower %, upper %, category)
# Category 1: modeled effects; category 2: setup tolerances and corrections.
# Contributions below 0.2% are discussed in Sec. 4.1, not plotted.
items = [
 ('Finite crystal length ($L=5$ mm, $z=2$ m)', 0.37, 0.53, 1),
 ('Pump walk-off ($L=5$ mm, $w=1$–$2$ mm)', 0.17, 0.67, 1),
 ('Full correction for $L=10$–$20$ mm or $z=0.5$–$1$ m', 1.8, 6.9, 1),
 ('Polarizing beam splitter leakage ($g=1$–$4.6$)', 0.9, 4.2, 1),
 ('Active areas for $f=25$–$50$ mm', 0.4, 45, 1),
 ('Ratio $a/w$ (1% uncertainty)', 1.04, 1.53, 2),
 ('Beam centering (0.1–0.25 mm)', 0.26, 2.4, 2),
 ('Crystal angle (0.005–0.03°)', 0.19, 5.1, 2),
 ('Filter center ($\\pm2$–$6$ nm)', 0.035, 3.3, 2),
 ('Dead time ($N_T=10^4$–$10^5$ s$^{-1}$)', 0.043, 0.43, 2),
 ('Afterpulsing ($p_{\\rm ap}\\approx1\\%$)', 0.8, 1.2, 2),
 ('Dark counts ($N^{\\mathrm{d}}_R=250$ s$^{-1}$, $N_R=10^5$–$10^4$ s$^{-1}$)', 0.25, 2.5, 2),
 ('Accidental coincidences ($\\tau_w=100$ ns)', 0.03, 10, 2),
]
cols = {1: C1, 2: C2}
fig, ax = plt.subplots(figsize=(16*CM, 8.2*CM))
y = np.arange(len(items))[::-1]
for yi, (lab, lo, hi, cat) in zip(y, items):
    ax.plot([lo, hi], [yi, yi], color=cols[cat], lw=6, solid_capstyle='butt')
ax.set_yticks(y); ax.set_yticklabels([it[0] for it in items], fontsize=8)
ax.set_xscale('log'); ax.set_xlim(0.02, 60)
ax.axvline(0.5, color=INK, lw=0.7, ls='--')
ax.set_xlabel('relative contribution to the efficiency estimate, %')
ax.grid(axis='y', visible=False)
ax.xaxis.set_major_formatter(FuncFormatter(lambda v, p: '{:g}'.format(v) if v >= 0.001 else r'$10^{%d}$' % round(np.log10(v))))
from matplotlib.lines import Line2D
h = [Line2D([], [], color=cols[k], lw=6) for k in (1, 2)]
ax.legend(h, ['accounted for by the model', 'requires control or measurement-based correction'],
          loc='upper center', bbox_to_anchor=(0.3, -0.17), ncol=2, fontsize=7.5, handlelength=1.6, columnspacing=1.0)
ax.tick_params(axis='y', which='both', right=False, left=False)
fig.tight_layout()
fig.savefig(FIG+'/fig7_budget.pdf'); fig.savefig(FIG+'/fig7_budget.png', dpi=300)
