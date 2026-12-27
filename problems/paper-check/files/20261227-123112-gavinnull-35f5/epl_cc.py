"""Independent check of Eq. (18)/(11) of arXiv:2403.16253v1.

kappa(R) = (3-g)/(1+q) * (RE/R)^(g-1),  R = sqrt(x^2 + (y/q)^2)  (frame aligned with the major axis).
1. mean kappa inside the ellipse R < RE  (analytic 2/(1+q); numeric polar quadrature)
2. tangential critical curve: deflection from the homoeoidal integral (Keeton 2001 form,
   xi^2 = u (x^2 + y^2/(1-(1-q^2)u))), Jacobian by central differences, root along rays,
   equal-area radius sqrt(A/pi).  Controls: div(alpha) = 2 kappa; SIE analytic 2 sqrt(q)/(1+q) RE.
Deps: numpy, scipy.  Run: python epl_cc.py
"""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad

# Gauss-Legendre in s with u = s^4 (removes the u^(-t/2) endpoint singularity)
S, W = np.polynomial.legendre.leggauss(400)
S = 0.5 * (S + 1); W = 0.5 * W
U = S**4; DU = 4 * S**3 * W


def kappa(x, y, RE, q, g):
    R = np.sqrt(x**2 + (y / q)**2)
    return (3 - g) / (1 + q) * (RE / R)**(g - 1)


def alpha(x, y, RE, q, g):
    x = np.asarray(x, float)[..., None]; y = np.asarray(y, float)[..., None]
    d = 1 - (1 - q**2) * U
    xi2 = U * (x**2 + y**2 / d)
    k = (3 - g) / (1 + q) * (RE**2 / xi2)**((g - 1) / 2)
    ax = q * x[..., 0] * np.sum(k / d**0.5 * DU, -1)
    ay = q * y[..., 0] * np.sum(k / d**1.5 * DU, -1)
    return ax, ay


def jac(x, y, RE, q, g, h=1e-5):
    axp, ayp = alpha(x + h, y, RE, q, g); axm, aym = alpha(x - h, y, RE, q, g)
    bxp, byp = alpha(x, y + h, RE, q, g); bxm, bym = alpha(x, y - h, RE, q, g)
    a11 = (axp - axm) / (2 * h); a21 = (ayp - aym) / (2 * h)
    a12 = (bxp - bxm) / (2 * h); a22 = (byp - bym) / (2 * h)
    return a11, a12, a21, a22


def lam_t(r, th, RE, q, g):
    x, y = r * np.cos(th), r * np.sin(th)
    a11, a12, a21, a22 = jac(x, y, RE, q, g)
    k = 0.5 * (a11 + a22)
    gam = np.hypot(0.5 * (a11 - a22), 0.5 * (a12 + a21))
    return 1 - k - gam


def critical_curve(RE, q, g, n=720):
    th = (np.arange(n) + 0.5) * 2 * np.pi / n
    r = np.array([brentq(lam_t, 0.3 * RE, 3 * RE, args=(t, RE, q, g), xtol=1e-12) for t in th])
    area = 0.5 * np.sum(r**2) * 2 * np.pi / n
    # mean kappa inside the critical curve: M = int dth int_0^r(th) kappa r' dr'
    # kappa = k0(th) r^-(g-1)  =>  inner integral = k0 r^(3-g)/(3-g)
    k0 = kappa(np.cos(th), np.sin(th), RE, q, g)
    mass = np.sum(k0 * r**(3 - g) / (3 - g)) * 2 * np.pi / n
    return np.sqrt(area / np.pi), mass / area


def mean_kappa_ellipse(RE, q, g):
    # x = R cos p, y = q R sin p, dA = q R dR dp ; kappa depends on R only
    m, _ = quad(lambda R: kappa(R, 0.0, RE, q, g) * R, 0, RE)
    return 2 * np.pi * q * m / (np.pi * q * RE**2)


def main():
    print("controls")
    for (q, g) in [(0.8, 2.1), (0.6, 1.8)]:
        x, y = 0.7, -0.4
        a11, a12, a21, a22 = jac(x, y, 1.0, q, g)
        print(f"  q={q} g={g}: div(alpha)/2 = {(a11 + a22) / 2:.8f}  kappa = {kappa(x, y, 1.0, q, g):.8f}  curl = {a12 - a21:.2e}")
    for q in [0.8, 0.5]:
        req, _ = critical_curve(1.0, q, 2.0, n=360)
        print(f"  SIE q={q}: numeric r_eq/RE = {req:.6f}  analytic 2sqrt(q)/(1+q) = {2 * np.sqrt(q) / (1 + q):.6f}")

    print("mean kappa inside R<RE ellipse")
    for (q, g) in [(0.8, 2.1), (0.77, 1.9), (0.75, 2.0), (0.5, 2.0)]:
        print(f"  q={q} g={g}: numeric {mean_kappa_ellipse(1.0, q, g):.8f}  2/(1+q) = {2 / (1 + q):.8f}")

    print("Table 3 mocks (RE [arcsec], q, gamma); also q=0.5 cases")
    cases = [("M1", 1.2, 0.8, 2.1), ("M2", 1.0, 0.77, 1.9), ("M3", 1.1, 0.75, 2.0),
             ("q0.5,g2.0", 1.0, 0.5, 2.0), ("q0.5,g2.1", 1.0, 0.5, 2.1), ("q0.5,g1.9", 1.0, 0.5, 1.9),
             ("q0.5,g2.2", 1.0, 0.5, 2.2)]
    for name, RE, q, g in cases:
        req, mk = critical_curve(RE, q, g)
        rint = np.sqrt(q) * RE * (2 / (1 + q))**(1 / (g - 1))
        print(f"  {name}: r_eq = {req:.5f}  r_eq/RE-1 = {100 * (req / RE - 1):+.3f}%  "
              f"mean kappa inside CC = {mk:.5f}  intermediate-axis mean-kappa=1 radius = {rint:.5f} ({100 * (rint / RE - 1):+.3f}%)")


if __name__ == "__main__":
    main()
