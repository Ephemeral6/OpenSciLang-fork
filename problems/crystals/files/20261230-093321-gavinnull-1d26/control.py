"""Floating-point end-to-end control (not part of any proof) for section 3 of
Dambock's pressure.md at P = 0.  For random ideal-registry words (signs eps_i),
random reduced spacings t_i in [0.95,1.05] and side a with y = a^6 >= 0.14,
compute the true energy per atom by Fourier-Bessel layer sums and compare with
the local-mixture bound (3):
    E >= < (1-m_i) E_H(a,t_i) + m_i E_F(a,t_i) > + 7e-8 a^-6 rho.
Negative control: the one-sided weights m_i' = b_i (instead of (b_{i-1}+b_i)/2),
with spacings chosen adversarially, must violate the analogous inequality.
Usage: python3 control.py NSAMP
"""
import sys
import numpy as np
from scipy.special import kv, zeta
from math import pi, sqrt, factorial

A = sqrt(3) / 2
DEL = sqrt(2 / 3)
K0 = 4 * pi / sqrt(3)
R = 14
ks, cws = [], []
for m in range(-R, R + 1):
    for l in range(-R, R + 1):
        if (m, l) == (0, 0) or max(abs(m), abs(l), abs(m - l)) > R:
            continue
        ks.append(K0 * sqrt(m * m - m * l + l * l))
        cws.append(1.0 if (m + l) % 3 == 0 else -0.5)
ks, cws = np.array(ks), np.array(cws)


def Losc(n, Z, like):
    F = 2 * pi / factorial(n - 1) * (ks / (2 * Z)) ** (n - 1) * kv(n - 1, ks * Z)
    w = 1.0 if like else cws
    return float(np.sum(w * F)) / A


def Lfull(n, Z, like):
    return pi * Z ** (2 - 2 * n) / (A * (n - 1)) + Losc(n, Z, like)


def Rn(n):
    L = (zeta(n, 1 / 3) - zeta(n, 2 / 3)) / 3 ** n
    return 3 * zeta(n) * L


R6, R3 = Rn(6), Rn(3)
JOSC = 12      # oscillatory parts for j > 12 are below exp(-60)
JZERO = 20000  # zero modes summed exactly per string up to this separation


def G(j, Z, like, y):
    return Lfull(6, Z, like) - 2 * y * Lfull(3, Z, like)


def Gosc(Z, like, y):
    return Losc(6, Z, like) - 2 * y * Losc(3, Z, like)


def zero_sum(Z, y):
    """sum of zero modes over an array of separations Z, plus the tail beyond JZERO."""
    s = float(np.sum(pi * Z ** -10 / (5 * A) - 2 * y * pi * Z ** -4 / (2 * A)))
    Zl = Z[-1]
    s += -2 * y * pi / (2 * A) * Zl ** -4 * len(Z) / 3  # ~ integral of the attractive tail
    return s


def energy(eps, t, a):
    """true per-atom energy of the ideal-registry stack."""
    p = len(eps)
    y = a ** 6
    tt = np.array(t * (JZERO // p + 2))
    ee = np.array(eps * (JZERO // p + 2))
    tot = 0.0
    for k in range(p):
        Z = DEL * np.cumsum(tt[k:k + JZERO])
        S = np.cumsum(ee[k:k + JZERO])
        tot += zero_sum(Z, y)
        for j in range(1, JOSC + 1):
            tot += Gosc(Z[j - 1], S[j - 1] % 3 == 0, y)
    return (R6 - 2 * y * R3 + tot / p) / a ** 12


def pure(t, a, period):
    y = a ** 6
    Z = DEL * t * np.arange(1, JZERO + 1)
    s = zero_sum(Z, y) + sum(Gosc(j * DEL * t, j % period == 0, y) for j in range(1, JOSC + 1))
    return (R6 - 2 * y * R3 + s) / a ** 12


def bound(eps, t, a, weights):
    p = len(eps)
    b = [1 if eps[i] == eps[(i + 1) % p] else 0 for i in range(p)]
    rho = sum(abs(b[i] - b[i - 1]) for i in range(p)) / p
    if weights == "sym":
        m = [(b[i - 1] + b[i]) / 2 for i in range(p)]
        extra = 7e-8 * a ** -6 * rho
    else:
        m = [b[i] for i in range(p)]
        extra = 0.0
    val = np.mean([(1 - m[i]) * pure(t[i], a, 2) + m[i] * pure(t[i], a, 3) for i in range(p)])
    return val + extra, rho


def main():
    N = int(sys.argv[1])
    rnd = np.random.default_rng(20261230)
    eH = min(pure(t, a, 2) for t in (1.0, 1.000005) for a in np.linspace(0.9705, 0.9720, 31))
    print("float HCP-branch reference (grid min) %.9f" % eH)
    worst = (1e9, None)
    worst_rel = 1e9
    minexcess = 1e9
    for s in range(N):
        p = int(rnd.integers(2, 13))
        eps = [int(x) for x in rnd.choice([1, -1], size=p)]
        t = list(rnd.uniform(0.95, 1.05, size=p))
        a = float(rnd.uniform(0.75, 0.99)) if s % 2 else float(rnd.uniform(0.965, 0.975))
        E = energy(eps, t, a)
        Bd, rho = bound(eps, t, a, "sym")
        d = E - Bd
        if d < worst[0]:
            worst = (d, (p, a, rho))
        if rho > 0:
            worst_rel = min(worst_rel, d / rho)
        minexcess = min(minexcess, E - eH)
    print("symmetric weights: %d samples, min E - bound(3) = %.3e (at p, a, rho = %s)" % (N, worst[0], worst[1]))
    print("  min (E - bound)/rho over rho>0 = %.3e ; min E - e_HCP(float) = %.3e" % (worst_rel, minexcess))
    # negative control: one-sided weights, adversarial spacings
    viol = 0
    best = 1e9
    for s in range(40):
        p = int(rnd.integers(4, 13))
        eps = [int(x) for x in rnd.choice([1, -1], size=p)]
        b = [1 if eps[i] == eps[(i + 1) % p] else 0 for i in range(p)]
        a = float(rnd.uniform(0.95, 0.99))
        y = a ** 6
        # D_2 = unlike - like at separation 2; choose t_i to make <(m_i - b_i) D_2(t_i)> negative
        t = []
        for i in range(p):
            dm = (b[i - 1] - b[i]) / 2  # m_i - b_i
            D2lo = G(2, 2 * DEL * 0.95, False, y) - G(2, 2 * DEL * 0.95, True, y)
            D2hi = G(2, 2 * DEL * 1.05, False, y) - G(2, 2 * DEL * 1.05, True, y)
            # small correlated deviations: the one-sided error is linear in eta,
            # the Jensen slack only quadratic
            eta = 3e-4
            t.append(1 - eta if dm * (D2lo - D2hi) < 0 else 1 + eta)
        E = energy(eps, t, a)
        Bd, rho = bound(eps, t, a, "one")
        best = min(best, E - Bd)
        if E < Bd:
            viol += 1
    print("one-sided weights m_i = b_i (negative control): %d of 40 adversarial samples violate, min E - bound' = %.3e" % (viol, best))


if __name__ == "__main__":
    main()
