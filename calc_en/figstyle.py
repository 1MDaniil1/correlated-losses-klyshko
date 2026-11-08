import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
C1, C2, C3 = '#2a78d6', '#eb6834', '#1baf7a'
INK, GRAY, LIGHT = '#1a1a1a', '#8a8986', '#d9d8d4'
plt.rcParams.update({
    'font.family': 'FreeSerif', 'mathtext.fontset': 'stix', 'font.size': 9,
    'axes.labelsize': 9, 'xtick.labelsize': 8.5, 'ytick.labelsize': 8.5, 'legend.fontsize': 8,
    'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
    'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
    'lines.linewidth': 1.4, 'lines.markersize': 4.5, 'axes.grid': True,
    'grid.color': '#ecebe8', 'grid.linewidth': 0.5, 'legend.frameon': False,
    'savefig.dpi': 600, 'savefig.bbox': 'tight', 'savefig.pad_inches': 0.03,
    'axes.unicode_minus': True,
})
CM = 1/2.54
def comma(ax, x=True, y=True, fmt='{:g}'):
    f = FuncFormatter(lambda v, p: fmt.format(v).replace('-', '−'))
    if x: ax.xaxis.set_major_formatter(f)
    if y: ax.yaxis.set_major_formatter(f)
def letter(ax, s, x=None, y=None):
    ax.annotate(s, xy=(0, 1), xycoords='axes fraction', xytext=(-30, 5), textcoords='offset points',
                ha='left', va='bottom', fontsize=10, style='italic')
