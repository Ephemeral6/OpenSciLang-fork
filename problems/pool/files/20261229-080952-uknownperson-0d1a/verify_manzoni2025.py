"""Independent verification script for legacy-4306d4331ac1 (Manzoni et al., 2025).

Uses scipy.integrate.quad, closed-form flat-LCDM comoving volume, and
scipy.optimize.minimize_scalar rather than the original Simpson / 0.01-grid script.
"""

from __future__ import annotations

from fractions import Fraction as F
import math
import warnings

from scipy.integrate import quad
from scipy.optimize import minimize_scalar

warnings.filterwarnings("ignore")

H0 = 67.3
OM = 0.315
OL = 0.685
C_KM_S = 299792.458
DH = C_KM_S / H0
DEG2 = (math.pi / 180.0) ** 2


def e_z(z: float) -> float:
    return math.sqrt(OM * (1.0 + z) ** 3 + OL)


def d_c(z: float) -> float:
    if z <= 0.0:
        return 0.0
    val, _ = quad(lambda t: 1.0 / e_z(t), 0.0, z, epsabs=1e-13, epsrel=1e-13)
    return DH * val


def dm(z: float) -> float:
    return 5.0 * math.log10((1.0 + z) * d_c(z) * 1e6 / 10.0)


def kcorr(z: float, ratio: float) -> float:
    return -2.5 * math.log10(1.0 + z) - 2.5 * math.log10(ratio)


def dvdz_sr(z: float) -> float:
    dc = d_c(z)
    return DH * dc * dc / e_z(z)


def schechter(m_abs: float, phi: float, m_star: float, alpha: float) -> float:
    x = 10.0 ** (0.4 * (m_star - m_abs))
    return 0.4 * math.log(10.0) * phi * (x ** (alpha + 1.0)) * math.exp(-x)


def main() -> None:
    print("== 1. K-correction ==")
    print(f"  K(0,1)={kcorr(0.0, 1.0):.6f}, K(9,1)={kcorr(9.0, 1.0):.6f}, K(0.268,1)={kcorr(0.268, 1.0):.6f}")
    print(f"  K(1,2)={kcorr(1.0, 2.0):.6f}, -5*log10(2)={-5.0*math.log10(2.0):.6f}")

    print("== 2. Schechter LF (phi*=9.7e-3, M*=-20.5, alpha=-1.05) ==")
    phi, m_star, alpha = 9.7e-3, -20.5, -1.05
    print(f"  Phi(M*)={schechter(m_star, phi, m_star, alpha):.17g}, exact={0.4*math.log(10.0)*phi/math.e:.17g}")
    n_m21, _ = quad(lambda m: schechter(m, phi, m_star, alpha), -40.0, -21.0, epsabs=1e-15, epsrel=1e-13)
    n_m21_30, _ = quad(lambda m: schechter(m, phi, m_star, alpha), -30.0, -21.0, epsabs=1e-15, epsrel=1e-13)
    n_a0, _ = quad(lambda m: schechter(m, phi, m_star, 0.0), -40.0, -21.0, epsabs=1e-15, epsrel=1e-13)
    print(f"  n(M<-21, -40..-21)={n_m21:.15e}, (-30..-21)={n_m21_30:.15e} Mpc^-3")
    print(f"  alpha=0: quad={n_a0:.15e}, exact={phi*math.exp(-10.0**0.2):.15e}")

    print("== 3. Knee & EBL Tail ==")
    ab, sb, af, sf = F(-8), F(3, 5), F(2, 5), F(1, 5)
    m_knee = (af - ab) / (sb - sf)
    print(f"  knee={m_knee}, bright={ab+sb*m_knee}, faint={af+sf*m_knee}")
    s, m0 = 0.2, 28.0
    tail_closed = 10.0 ** ((s - 0.4) * m0) / ((0.4 - s) * math.log(10.0))
    tail_quad, _ = quad(lambda m: 10.0 ** ((s - 0.4) * m), m0, math.inf, epsabs=1e-16, epsrel=1e-13)
    print(f"  EBL tail (s=0.2, m0=28): closed={tail_closed:.15e}, quad={tail_quad:.15e}")

    print("== 4. Flat-spectrum m_lim=28 Limits & Interior Counterexample ==")
    for z in (0.5, 1.0, 2.0):
        print(f"  z={z:.1f}: D_C={d_c(z):.4f} Mpc, DM={dm(z):.5f}, K_flat={kcorr(z, 1.0):.5f}, M_lim={28.0-dm(z)-kcorr(z,1.0):.5f}")
    m_th = min(28.0 - dm(1.0) - kcorr(1.0, 1.0), 28.0 - dm(2.0) - kcorr(2.0, 1.0))

    def mlim_ce(z: float) -> float:
        r = 1.0 - 0.9 * (math.sin(math.pi * (z - 1.0)) ** 2)
        return 28.0 - dm(z) - kcorr(z, r)

    res_ce = minimize_scalar(mlim_ce, bounds=(1.0, 2.0), method="bounded")
    print(f"  m_th(flat)={m_th:.5f}; ce(1.5)={mlim_ce(1.5):.5f}; true_min(z={res_ce.x:.5f})={res_ce.fun:.5f}")

    print("== 5. Comoving Volume (flat LCDM, closed-form vs quad) ==")
    dc1, dc2 = d_c(1.0), d_c(2.0)
    v1_cf = (dc1**3) / 3.0 * DEG2
    v2_cf = ((dc2**3) - (dc1**3)) / 3.0 * DEG2
    v1_q, _ = quad(dvdz_sr, 0.0, 1.0, epsabs=1e-5, epsrel=1e-13)
    v2_q, _ = quad(dvdz_sr, 1.0, 2.0, epsabs=1e-5, epsrel=1e-13)
    v1_q *= DEG2
    v2_q *= DEG2
    ratio_cf = (dc2 / dc1) ** 3 - 1.0
    res_pk = minimize_scalar(lambda z: -dvdz_sr(z), bounds=(0.5, 4.0), method="bounded")
    print(f"  D_C(1)={dc1:.6f} Mpc, D_C(2)={dc2:.6f} Mpc")
    print(f"  V(0,1]/deg2: closed={v1_cf:.6e}, quad={v1_q:.6e}")
    print(f"  V(1,2]/deg2: closed={v2_cf:.6e}, quad={v2_q:.6e}")
    print(f"  ratio={ratio_cf:.6f} (quad={v2_q/v1_q:.6f})")
    print(f"  N(M<-21)/deg2: (0,1]={n_m21*v1_cf:.2f}, (1,2]={n_m21*v2_cf:.2f}")
    print(f"  dVc/dz/dOmega peak z={res_pk.x:.6f}")


if __name__ == "__main__":
    main()
