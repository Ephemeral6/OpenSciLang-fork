"""Independent check of Eq. (48)-(49), Olivar-Romero & Rosas-Ortiz, Symmetry 2018, 10, 524.

Run: python check_eq48.py   (needs mpmath; tested with mpmath 1.3.0, Python 3.12)
All quantities are dimensionless: z = kappa t^2/|x|, u_C = mu F(z)/(pi |x|).
"""
from fractions import Fraction
from math import factorial
import mpmath as mp

mp.mp.dps = 50
W = mp.exp(-1j * mp.pi / 4)


def F_closed(z):
    """Own closed form (derived by hand, see record):
    F(z) = int_0^oo cos s cos sqrt(z s) ds (Abel) = sqrt(pi z)/2 Re[e^{i(pi/4 - z/4)} erf(e^{-i pi/4} sqrt z / 2)]."""
    z = mp.mpf(z)
    return mp.sqrt(mp.pi * z) / 2 * mp.re(mp.exp(1j * (mp.pi / 4 - z / 4)) * mp.erf(W * mp.sqrt(z) / 2))


def F_damped(z, eps):
    """Direct integral with Abel damping e^{-eps s}, s = r^2 (no series, no erf)."""
    b = mp.sqrt(z)
    f = lambda r: 2 * r * mp.exp(-eps * r * r) * mp.cos(r * r) * mp.cos(b * r)
    return mp.quad(f, mp.linspace(0, mp.sqrt(60 / eps), 400))


def F_eq48(z, terms=80, inj=None):
    """Eq. (48) as printed, divided by mu/(pi|x|):
    u_C = -(2 mu kappa/sqrt(pi)) (t/|x|)^2 sum Gamma(n+1)/[Gamma(4n+3) Gamma(-n-1/2)] (2 kappa t^2/|x|)^{2n}
    => F = -2 sqrt(pi) z sum ... (2z)^{2n}."""
    z = mp.mpf(z)
    pref, g43, a, ex, gh = 2, 3, 2, 2, mp.mpf(-0.5)
    if inj == "gamma4n2": g43 = 2
    if inj == "kappa": a = 1
    if inj == "pref": pref = 1
    if inj == "exp_n": ex = 1
    if inj == "gamma_half": gh = mp.mpf(0.5)
    s = mp.mpf(0)
    for n in range(terms):
        s += mp.gamma(n + 1) / (mp.gamma(4 * n + g43) * mp.gamma(-n + gh)) * (a * z) ** (ex * n)
    return -pref * mp.sqrt(mp.pi) * z * s


def F_eq24(z, kmax=160):
    """Eq. (24) with alpha=2, beta=1, divided by mu/(pi|x|): F = sqrt(pi) sum_{k>=1} G((1+k)/2)/[G(1+2k) G(-k/2)] (-2z)^k.
    Even k: Gamma(-k/2) has a pole, term = 0 (rgamma)."""
    z = mp.mpf(z)
    s = mp.mpf(0)
    for k in range(1, kmax):
        s += mp.gamma(mp.mpf(1 + k) / 2) * mp.rgamma(1 + 2 * k) * mp.rgamma(-mp.mpf(k) / 2) * (-2 * z) ** k
    return mp.sqrt(mp.pi) * s


def own_coeff(n):
    """Own series from term-by-term Abel integration: F = sum (-1)^n (2n+1)!/(4n+2)! z^{2n+1}."""
    return Fraction((-1) ** n * factorial(2 * n + 1), factorial(4 * n + 2))


def eq48_coeff(n):
    """Coefficient of z^{2n+1} in Eq.(48)/(mu/(pi|x|)), exact: uses Gamma(-n-1/2) = (-1)^{n+1} 4^{n+1} (n+1)! sqrt(pi)/(2n+2)!.
    -2 sqrt(pi) * n!/((4n+2)! Gamma(-n-1/2)) * 2^{2n}; the sqrt(pi) cancels."""
    g = Fraction((-1) ** (n + 1) * 4 ** (n + 1) * factorial(n + 1), factorial(2 * n + 2))  # Gamma(-n-1/2)/sqrt(pi)
    return Fraction(-2 * factorial(n) * 4 ** n, factorial(4 * n + 2)) / g


def main():
    print("1) exact coefficients, n = 0..30")
    bad = [n for n in range(31) if own_coeff(n) != eq48_coeff(n)]
    print("   mismatches:", bad, "| c0 =", eq48_coeff(0), "c1 =", eq48_coeff(1))
    # sanity of the Gamma(-n-1/2) identity
    print("   Gamma(-n-1/2) identity max rel err (n<=10):",
          mp.nstr(max(abs(mp.gamma(-n - 0.5) / (mp.mpf((-1) ** (n + 1) * 4 ** (n + 1) * factorial(n + 1)) * mp.sqrt(mp.pi) / factorial(2 * n + 2)) - 1) for n in range(11)), 3))

    zs = [0.01, 0.3, 1, 3, 7.5, 9.0, 12, 20, 30, 40]
    print("\n2) Eq.(48) vs own closed form vs Eq.(24); damped direct integral (eps=1e-3, 5e-4, Richardson)")
    worst = 0
    for z in zs:
        a, c, e24 = F_eq48(z), F_closed(z), F_eq24(z)
        r = abs(a - c) / max(abs(c), mp.mpf("1e-30"))
        worst = max(worst, r, abs(e24 - c) / abs(c))
        line = f"   z={z:6}: F48={mp.nstr(a, 15):>22} Fclosed={mp.nstr(c, 15):>22} rel48={mp.nstr(r, 2):>8} rel24={mp.nstr(abs(e24 - c) / abs(c), 2):>8}"
        if z in (0.3, 3, 12):
            d1, d2 = F_damped(z, mp.mpf("1e-3")), F_damped(z, mp.mpf("5e-4"))
            rich = 2 * d2 - d1  # O(eps) error removed
            line += f" damped-Rich={mp.nstr(rich, 10)} (rel {mp.nstr(abs(rich - c) / abs(c), 2)})"
        print(line)
    print("   worst rel diff (48 and 24 vs closed):", mp.nstr(worst, 3))

    print("\n3) Eq.(49): F(z)/(z/2) for small z")
    for z in ["1e-1", "1e-2", "1e-4"]:
        print(f"   z={z}: {mp.nstr(F_closed(mp.mpf(z)) / (mp.mpf(z) / 2), 12)}")

    print("\n4) positive controls")
    # (a) transport alpha=beta=1: u_hat = mu exp(-k1|k|t); same inversion (1/pi) int_0^oo cos(kx) u_hat dk  -> Eq.(45)
    k1t = mp.mpf("0.7")
    for x in [0.2, 1.0, 3.0]:
        num = mp.quadosc(lambda k: mp.cos(k * x) * mp.exp(-k1t * k), [0, mp.inf], omega=x) / mp.pi
        ref = k1t / (mp.pi * (x * x + k1t * k1t))
        print(f"   transport x={x}: numeric={mp.nstr(num, 15)} Eq45={mp.nstr(ref, 15)} rel={mp.nstr(abs(num / ref - 1), 2)}")
    # (b) mass: int u_C dx = (2 mu/pi) int_0^oo F(z)/z dz should be mu  <=> int_0^oo F(z)/z dz = pi/2
    # split [0,Z] numerically and use asymptotics? use quadosc with period 8 pi in z (cos(z/4)).
    m = mp.quadosc(lambda z: F_closed(z) / z, [0, mp.inf], period=8 * mp.pi)
    print(f"   int_0^oo F(z)/z dz = {mp.nstr(m, 15)}  pi/2 = {mp.nstr(mp.pi / 2, 15)}")

    print("\n5) error injection into Eq.(48) (must give rel diff > 1e-3 somewhere in z-grid)")
    for inj in ["gamma4n2", "kappa", "pref", "exp_n", "gamma_half"]:
        md = max(abs(F_eq48(z, inj=inj) - F_closed(z)) / abs(F_closed(z)) for z in zs)
        print(f"   {inj:11s}: max rel diff = {mp.nstr(md, 3)} -> {'DETECTED' if md > 1e-3 else 'MISSED'}")
    wrong = lambda z: mp.sqrt(mp.pi * z) / 2 * mp.re(mp.exp(1j * (-mp.pi / 4 - z / 4)) * mp.erf(W * mp.sqrt(z) / 2))
    md = max(abs(wrong(z) - F_eq48(z)) / abs(F_eq48(z)) for z in zs)
    print(f"   closed-form phase +pi/4 -> -pi/4: max rel diff vs Eq.48 = {mp.nstr(md, 3)} -> {'DETECTED' if md > 1e-3 else 'MISSED'}")

    print("\n6) sign changes of F on (0, 60], compared with asymptotic zeros 3pi + 4pi m")
    roots, step, z = [], mp.mpf("0.05"), mp.mpf("0.05")
    prev = F_closed(z)
    while z < 60:
        zn = z + step
        cur = F_closed(zn)
        if prev * cur < 0:
            roots.append(mp.findroot(F_closed, (z, zn), solver="anderson"))
        z, prev = zn, cur
    for m_, r in enumerate(roots):
        print(f"   zero {m_ + 1}: z = {mp.nstr(r, 8)}   asymptotic 3pi+4pi*{m_} = {mp.nstr(3 * mp.pi + 4 * mp.pi * m_, 8)}   Eq48 there = {mp.nstr(F_eq48(r), 3)}")
    print(f"   two-term truncation z/2 - z^3/120 = 0 at z = sqrt(60) = {mp.nstr(mp.sqrt(60), 8)}")
    print(f"   F at z=40,50,60 (sqrt growth): " + ", ".join(mp.nstr(F_closed(v), 6) for v in (40, 50, 60)))


if __name__ == "__main__":
    main()
