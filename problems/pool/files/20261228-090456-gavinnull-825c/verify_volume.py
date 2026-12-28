"""Independent check of comoving-volume ratio, dVc/dz/dOmega peak and flux-limit
thresholds for flat LCDM with H0=67.3, Om=0.315, OL=0.685 (Manzoni et al. 2025, Sec 1).
Uses scipy.integrate.quad (adaptive) and scipy.optimize; prints results."""
import math
from scipy.integrate import quad
from scipy.optimize import minimize_scalar, brentq

H0, OM, OL = 67.3, 0.315, 0.685
C = 299792.458
DH = C / H0  # Mpc


def E(z):
    return math.sqrt(OM * (1 + z) ** 3 + OL)


def Dc(z):
    return DH * quad(lambda t: 1 / E(t), 0, z, epsabs=0, epsrel=1e-12)[0]


def dVdzdO(z):  # Mpc^3 per sr per unit z
    return DH * Dc(z) ** 2 / E(z)


def mlim_abs(z, mlim=28.0, ratio=1.0):
    # m = M + DM + K, K = -2.5 log10(1+z) - 2.5 log10(L_nu/L_nu0)
    DL = (1 + z) * Dc(z)
    DM = 5 * math.log10(DL * 1e6 / 10)
    K = -2.5 * math.log10(1 + z) - 2.5 * math.log10(ratio)
    return mlim - DM - K


deg2 = (math.pi / 180) ** 2
d1, d2 = Dc(1.0), Dc(2.0)
V1 = d1 ** 3 / 3 * deg2
V2 = (d2 ** 3 - d1 ** 3) / 3 * deg2
print("Dc(1)=%.3f Mpc  Dc(2)=%.3f Mpc" % (d1, d2))
print("Vc per deg2: (0,1]=%.6e  (1,2]=%.6e Mpc^3  ratio=%.6f" % (V1, V2, V2 / V1))
# cross-check: integrate dV/dz directly
V1b = quad(dVdzdO, 0, 1, epsrel=1e-11)[0] * deg2
V2b = quad(dVdzdO, 1, 2, epsrel=1e-11)[0] * deg2
print("direct dV/dz integration ratio=%.6f" % (V2b / V1b))
# H0 independence and Om sensitivity
for om in (0.30, 0.315, 0.33):
    f = lambda t, om=om: 1 / math.sqrt(om * (1 + t) ** 3 + 1 - om)
    a, b = quad(f, 0, 1)[0], quad(f, 0, 2)[0]
    print(" Om=%.3f ratio=%.4f" % (om, (b ** 3 - a ** 3) / a ** 3))
res = minimize_scalar(lambda z: -dVdzdO(z), bounds=(0.5, 5), method="bounded",
                      options={"xatol": 1e-8})
print("peak of dVc/dz/dOmega at z=%.4f" % res.x)
for z in (0.5, 1.0, 2.0):
    print(" M_lim(z=%.1f, m=28, flat) = %.5f" % (z, mlim_abs(z)))
print(" M_lim(z=1.5, ratio=0.1) = %.5f" % mlim_abs(1.5, ratio=0.1))
print(" M_lim(z=1.5, ratio=1)   = %.5f" % mlim_abs(1.5))
# Schechter n(M<-21) with paper mean parameters (Sec 3.2): phi*=9.7e-3, M*=-20.5, alpha=-1.05
phi, Ms, al = 9.7e-3, -20.5, -1.05
sch = lambda M: 0.4 * math.log(10) * phi * 10 ** (0.4 * (al + 1) * (Ms - M)) * math.exp(-10 ** (0.4 * (Ms - M)))
n21 = quad(sch, -40, -21, epsrel=1e-12)[0]
print("n(M<-21)=%.6e Mpc^-3  N per deg2: (0,1]=%.1f  (1,2]=%.1f  ratio=%.4f" % (n21, n21 * V1, n21 * V2, V2 / V1))
# K(z=9) flat spectrum
print("K(z=9, flat)=%.6f" % (-2.5 * math.log10(10)))
# Knee from Table 1 slopes needs intercepts (not in text) -> not computed
tbl = {"F070W": (0.556, 0.192), "F090W": (0.551, 0.190), "F115W": (0.554, 0.189), "F150W": (0.560, 0.190),
       "F200W": (0.575, 0.190), "F277W": (0.640, 0.191), "F356W": (0.649, 0.194), "F444W": (0.656, 0.195)}
print("Table1 faint all <0.4:", all(v[1] < 0.4 for v in tbl.values()),
      " bright all >0.4:", all(v[0] > 0.4 for v in tbl.values()))
