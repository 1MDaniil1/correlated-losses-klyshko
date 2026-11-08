"""BBO dispersion and exact phase mismatch for collinear degenerate SPDC.
Units: lengths in um, time in fs, k in 1/um, Omega in rad/fs."""
import numpy as np
from scipy.optimize import brentq
c = 0.299792458  # um/fs

def no2(lam):  # Kato 1986 (IEEE JQE 22, 1013), lam in um
    l2 = lam**2
    return 2.7359 + 0.01878/(l2-0.01822) - 0.01354*l2
def ne2(lam):
    l2 = lam**2
    return 2.3753 + 0.01224/(l2-0.01667) - 0.01516*l2
def n_o(lam): return np.sqrt(no2(lam))
def n_e_theta(lam, th):
    return 1/np.sqrt(np.cos(th)**2/no2(lam) + np.sin(th)**2/ne2(lam))

lam_p = 0.325; lam0 = 2*lam_p
w_p = 2*np.pi*c/lam_p; w0 = w_p/2

def theta_pm_I(lam_p=lam_p):
    return brentq(lambda th: n_e_theta(lam_p, th) - n_o(2*lam_p), 0.1, 1.5)
def theta_pm_II(lam_p=lam_p):
    l0 = 2*lam_p
    return brentq(lambda th: n_e_theta(lam_p, th)/lam_p - (n_e_theta(l0, th)+n_o(l0))/l0, 0.3, 1.5)

def kz_e(Qx, Qy, lam, th):
    """exact longitudinal k of extraordinary wave, optic axis in xz plane at angle th to z"""
    k0 = 2*np.pi/lam
    a = 1/no2(lam) - 1/ne2(lam)
    s, cth = np.sin(th), np.cos(th)
    A = cth**2*a + 1/ne2(lam)
    B = 2*Qx*s*cth*a
    C = Qx**2*s**2*a + (Qx**2+Qy**2)/ne2(lam) - k0**2
    return (-B + np.sqrt(B**2 - 4*A*C))/(2*A)

def kz_o(qx, qy, lam):
    k = 2*np.pi*n_o(lam)/lam
    return np.sqrt(k**2 - qx**2 - qy**2)

def lam_of(Om):  # wavelength of photon with frequency w0+Om
    return 2*np.pi*c/(w0+Om)

def dk_I(qax, qay, qbx, qby, Om, th):
    """exact Delta k_z, type I e->oo; photon a at w0+Om, b at w0-Om"""
    return (kz_e(qax+qbx, qay+qby, lam_p, th)
            - kz_o(qax, qay, lam_of(Om)) - kz_o(qbx, qby, lam_of(-Om)))

def dk_II(qax, qay, qbx, qby, Om, th):
    """type II e->oe: photon a extraordinary (w0+Om), b ordinary (w0-Om)"""
    return (kz_e(qax+qbx, qay+qby, lam_p, th)
            - kz_e(qax, qay, lam_of(Om), th) - kz_o(qbx, qby, lam_of(-Om)))

def walkoff(lam, th):
    ne_, no_ = np.sqrt(ne2(lam)), np.sqrt(no2(lam))
    n = n_e_theta(lam, th)
    return np.arctan(0.5*n**2*(1/ne_**2 - 1/no_**2)*np.sin(2*th))

def Om_of_lam(lam):  # lam in um -> Omega rad/fs
    return 2*np.pi*c/lam - w0

if __name__ == '__main__':          # Table A1
    L = 5000.
    def kz_om(Om, typ, th):          # collinear k(omega) of signal-like wave at w0+Om, 1/um
        lam = lam_of(Om)
        return kz_e(0., 0., lam, th) if typ == 'e' else kz_o(0., 0., lam)
    h = 1e-3
    for name, th, pairs in [('I (e->oo)', theta_pm_I(), ('o', 'o')), ('II (e->oe)', theta_pm_II(), ('e', 'o'))]:
        print('type %s: theta0 = %.2f deg, pump walk-off = %.2f deg (rho_p L = %.3f mm)'
              % (name, np.degrees(th), np.degrees(abs(walkoff(lam_p, th))), np.tan(abs(walkoff(lam_p, th)))*L/1e3))
        if pairs[0] == 'e':
            print('   e-photon walk-off = %.2f deg' % np.degrees(abs(walkoff(lam0, th))))
            d1 = lambda t: (kz_om(h, t, th)-kz_om(-h, t, th))/(2*h)
            print("   k'_e - k'_o = %.1f fs/mm" % ((d1('e')-d1('o'))*1e3))
    ko = lambda Om: kz_o(0., 0., lam_of(Om))
    print("k''_o(650 nm) = %.1f fs^2/mm" % ((ko(h)-2*ko(0.)+ko(-h))/h**2*1e3))
