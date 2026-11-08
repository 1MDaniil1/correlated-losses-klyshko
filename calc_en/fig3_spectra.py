import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from figstyle import *
FIG = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'fig_en')
from bbo import *
from spectra import thI, thII, Om_b, Omgrid
from filters import F, Tmax
L = 5000.
# (a) collinear spectra
lam = np.linspace(600, 700, 4001)
Om = 2*np.pi*c/(lam*1e-3) - w0
SI = np.sinc(dk_I(0, 0, 0, 0, Om, thI)*L/2/np.pi)**2
SII = np.sinc(dk_II(0, 0, 0, 0, Om, thII)*L/2/np.pi)**2
# (b) angular distribution, band-integrated, azimuthal average
Omq, wq = Omgrid(401)
def Gaz(theta, typ, nphi=24):
    out = []
    for t in theta:
        acc = 0
        for ph in np.linspace(0, 2*np.pi, nphi, endpoint=False):
            tx, ty = t*np.cos(ph), t*np.sin(ph)
            qx = (w0+Omq)/c*tx; qy = (w0+Omq)/c*ty
            f = dk_I if typ == 'I' else dk_II
            d = f(qx, qy, -qx, -qy, Omq, thI if typ == 'I' else thII)*L/2
            acc += (np.sinc(d/np.pi)**2*wq).sum()
        out.append(acc/nphi)
    return np.array(out)
th = np.linspace(0, 0.025, 126)
GI = Gaz(th, 'I', 1); GII = Gaz(th, 'II')
GI /= GI[0]; GII /= GII[0]
print('type I max at %.2f mrad, value %.3f; half at %.2f'%(1e3*th[np.argmax(GI)], GI.max(), 1e3*th[np.argmax(GI)+np.argmax(GI[np.argmax(GI):] < GI.max()/2)]))
print('type II max dev in 0..3 mrad: %.4f, at 25 mrad %.3f'%(np.abs(GII[th <= 0.003]-1).max(), GII[-1]))
fig, axs = plt.subplots(1, 2, figsize=(16*CM, 6*CM))
ax = axs[0]
ax.fill_between(lam, 0, F(lam)/Tmax, color=LIGHT, lw=0, label='filter')
ax.plot(lam, SI, color=C1, label='type I')
ax.plot(lam, SII, color=C2, ls='--', label='type II')
ax.set_xlim(600, 700); ax.set_ylim(0, 1.08); ax.set_xlabel(r'$\lambda$, nm'); ax.set_ylabel('spectral density, arb. units')
comma(ax); letter(ax, 'a')
ax.legend(loc='upper left', bbox_to_anchor=(0.02, 0.86), handlelength=1.6)
ax = axs[1]
ax.axvspan(0, 1.5, color=LIGHT, lw=0)
ax.plot(1e3*th, GI, color=C1, label='type I')
ax.plot(1e3*th, GII, color=C2, ls='--', label='type II')
ax.set_xlim(0, 25); ax.set_ylim(0, None)
ax.set_xlabel(r'$\theta$, mrad'); ax.set_ylabel(r'$\bar G(\theta)/\bar G(0)$')
comma(ax); letter(ax, 'b'); ax.legend(loc='lower left', bbox_to_anchor=(0.02, 0.02))
fig.tight_layout(w_pad=2.5)
fig.savefig(FIG+'/fig3_spectra.pdf'); fig.savefig(FIG+'/fig3_spectra.png', dpi=300)
