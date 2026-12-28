"""Eq. (29) at the record's parameters (mu=3/2, eta=1/2, chi2=chimu=1, t=1): a=|k|^{5/2}, b=|k|^2."""
import mpmath as mp

mp.mp.dps = 30


def ml_deriv(n, g, w):
    return mp.nsum(lambda k: mp.factorial(k + n) / mp.factorial(k) * w**k / mp.gamma(1 + g * (k + n)), [0, mp.inf])


def fox_H1112(z, a1, b2, g):
    return mp.nsum(lambda k: (-1) ** k / mp.factorial(k) * mp.gamma(1 - a1 + k) / mp.gamma(1 - b2 + g * k) * z**k, [0, mp.inf])


for g, K in [(mp.mpf(1), 1), (mp.mpf("0.5"), 1), (mp.mpf("0.5"), 2)]:
    a, b = mp.mpf(K) ** mp.mpf("2.5"), mp.mpf(K) ** 2
    exact = mp.nsum(lambda k: (-(a + b)) ** k / mp.gamma(1 + g * k), [0, mp.inf])
    N = 80
    line2 = mp.fsum((-b) ** n / mp.factorial(n) * fox_H1112(a, 0, -g * n, g) for n in range(N))
    out = f"gamma={g} |k|={K}: exact={mp.nstr(exact, 12)} line2(H,(0,1))={mp.nstr(line2, 12)}"
    if K == 1:
        line1 = mp.fsum((-b) ** n / mp.factorial(n) * ml_deriv(n, g, a) for n in range(N))
        out += f" line1(E^(n)(+a))={mp.nstr(line1, 12)}"
    out += f" E_g(a-b)={mp.nstr(mp.nsum(lambda k: (a - b) ** k / mp.gamma(1 + g * k), [0, mp.inf]), 12)}"
    print(out)
