"""Independent pure-stdlib verification for legacy-72a84cdb18cd.

Checks Mondal et al. (2025, Phys. Rev. Fluids 10, 064602; arXiv:2405.02259):
  - Eq. (6) vs Eq. (47) dissipation discrepancy (factor of 2 and (-1)^m sign)
  - Exact rational STFT case (g(t)=t, f=1, rect, omega=0, alpha=0)
  - Single-mode forced-damped STFT budget (Eqs. 22, 24, Leibniz endpoint flux)
  - Negative controls (dropping D1, using literal Eq. 47)
  - Truncated-subtraction (monus) and u8/u16/u32 integer bounds
  - Pure-Python 2D periodic box Jacobian redistribution check (16x16 x 32).
Uses Python standard library only (cmath, math, fractions, random).
"""

import cmath
from fractions import Fraction
import math
import random


def monus(a: int, b: int) -> int:
    return a - b if a > b else 0


# 8-point Gauss-Legendre nodes/weights on [-1, 1] (exact to >15 digits)
GL_X = [
    -0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
    0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363,
]
GL_W = [
    0.10122853629037626, 0.22238103445337447, 0.31370664587788729, 0.36268378337836198,
    0.36268378337836198, 0.31370664587788729, 0.22238103445337447, 0.10122853629037626,
]


def quad_c(fn, a: float, b: float, panels: int = 32) -> complex:
    h = (b - a) / panels
    total = 0j
    for i in range(panels):
        lo = a + i * h
        mid = lo + 0.5 * h
        half = 0.5 * h
        acc = 0j
        for x, w in zip(GL_X, GL_W):
            acc += w * fn(mid + half * x)
        total += half * acc
    return total


def tukey(s: float, T: float, r: float = 0.2) -> float:
    x = s / T + 0.5
    if x < 0.0 or x > 1.0:
        return 0.0
    a = r / 2.0
    if x < a:
        return 0.5 * (1.0 - math.cos(math.pi * x / a))
    if x > 1.0 - a:
        return 0.5 * (1.0 - math.cos(math.pi * (1.0 - x) / a))
    return 1.0


def rect(s: float, T: float) -> float:
    return 1.0 if abs(s) <= 0.5 * T else 0.0


def dtau5(fn, tau: float, h: float = 1e-3):
    return (-fn(tau + 2 * h) + 8 * fn(tau + h) - 8 * fn(tau - h) + fn(tau - 2 * h)) / (12 * h)


def fft1d(vec: list[complex], invert: bool = False) -> list[complex]:
    n = len(vec)
    a = list(vec)
    j = 0
    for i in range(1, n):
        bit = n >> 1
        while j & bit:
            j ^= bit
            bit >>= 1
        j |= bit
        if i < j:
            a[i], a[j] = a[j], a[i]
    length = 2
    sign = 1.0 if invert else -1.0
    while length <= n:
        ang = sign * 2.0 * math.pi / length
        wlen = cmath.exp(1j * ang)
        half = length >> 1
        for i in range(0, n, length):
            w = 1.0 + 0j
            for k in range(half):
                u = a[i + k]
                v = a[i + k + half] * w
                a[i + k] = u + v
                a[i + k + half] = u - v
                w *= wlen
        length <<= 1
    if invert:
        a = [z / n for z in a]
    return a


def fft2d(grid: list[list[complex]], invert: bool = False) -> list[list[complex]]:
    rows = [fft1d(r, invert) for r in grid]
    n = len(rows)
    cols = [fft1d([rows[i][j] for i in range(n)], invert) for j in range(n)]
    return [[cols[j][i] for j in range(n)] for i in range(n)]


def main() -> None:
    print("== 1. Exact rational STFT case (g(t)=t, f=1, rect, omega=0, alpha=0) ==")
    for tau, T in [(Fraction(3), Fraction(2)), (Fraction(1, 2), Fraction(5)), (Fraction(-2), Fraction(3))]:
        ghat = ((tau + T / 2) ** 2 - (tau - T / 2) ** 2) / 2
        fhat = T
        E = ghat * ghat / 2
        dE = ghat * T
        rhs = ghat * fhat
        edge = (tau + T / 2) - (tau - T / 2)
        assert dE == rhs and edge == fhat
        print(f"  tau={tau}, T={T}: ghat={ghat}, E={E}, dE/dtau={dE}, Re[ghat* fhat]={rhs}, edge={edge}")

    print("\n== 2. Exact rational Eq. (6)/(25) vs printed Eq. (47) comparison ==")
    k_r, nu0_r, nu1_r, E_r = Fraction(2), Fraction(1, 4), Fraction(1, 16), Fraction(1)
    d0_drv, d0_p47 = -2 * nu0_r * E_r, -nu0_r * E_r
    d1_drv, d1_p47 = -2 * nu1_r * (k_r**2) * E_r, -nu1_r * (-(k_r**2)) * E_r
    assert d0_drv == Fraction(-1, 2) and d0_p47 == Fraction(-1, 4)
    assert d1_drv == Fraction(-1, 2) and d1_p47 == Fraction(1, 4)
    print(f"  k=2, E=1, nu0=1/4: derived D0={d0_drv}, printed Eq.(47) D0={d0_p47} (ratio={d0_drv/d0_p47})")
    print(f"  k=2, E=1, nu1=1/16: derived D1={d1_drv}, printed Eq.(47) D1={d1_p47} (ratio={d1_drv/d1_p47})")

    print("\n== 3. Single-mode forced-damped STFT budget (Eqs. 22, 24 & endpoint flux) ==")
    F0, Om, nu0, nu1, k = 1.0, 2.0, 0.25, 0.0625, 2.0
    gam = nu0 + nu1 * k * k
    coef = F0 / complex(gam, Om)

    def u(t: float) -> float:
        return (coef * (cmath.exp(1j * Om * t) - cmath.exp(-gam * t))).real

    def stft(fun, om: float, tau: float, T: float, alpha: int, taper: str) -> complex:
        a, b = tau - 0.5 * T, tau + 0.5 * T
        pts = [a, b] if taper == "rect" else [a, a + 0.1 * T, b - 0.1 * T, b]
        w = rect if taper == "rect" else tukey
        s = 0j
        for lo, hi in zip(pts[:-1], pts[1:]):
            s += quad_c(lambda t: w(t - tau, T) * fun(t) * cmath.exp(-1j * om * (t - alpha * tau)), lo, hi, 24)
        return s

    T, tau0 = 8.0, 6.0
    worst22 = 0.0
    worst24 = 0.0
    worst_edge = 0.0
    for taper in ("rect", "tukey"):
        for alpha in (0, 1):
            for om in (0.0, 1.0, 2.0, 3.5):
                gh = stft(u, om, tau0, T, alpha, taper)
                Fh = stft(lambda t: F0 * math.cos(Om * t), om, tau0, T, alpha, taper)
                D0h = -nu0 * gh
                D1h = -nu1 * k * k * gh
                E = 0.5 * abs(gh) ** 2
                lhs = dtau5(lambda tt: 0.5 * abs(stft(u, om, tt, T, alpha, taper)) ** 2, tau0)
                Ft = (gh.conjugate() * Fh).real
                D0 = (gh.conjugate() * D0h).real
                D1 = (gh.conjugate() * D1h).real
                res24 = lhs - (Ft + D0 + D1)
                dgh = dtau5(lambda tt: stft(u, om, tt, T, alpha, taper), tau0)
                res22 = abs(dgh + (1 - alpha) * 1j * om * gh - (Fh + D0h + D1h))
                worst22 = max(worst22, res22)
                worst24 = max(worst24, abs(res24))
                assert abs(D0 - (-2 * nu0 * E)) < 1e-13
                assert abs(D1 - (-2 * nu1 * k * k * E)) < 1e-13
                if taper == "rect" and alpha == 0:
                    edge = u(tau0 + 0.5 * T) * cmath.exp(-1j * om * (tau0 + 0.5 * T)) - u(
                        tau0 - 0.5 * T
                    ) * cmath.exp(-1j * om * (tau0 - 0.5 * T))
                    worst_edge = max(worst_edge, abs(dgh - edge))
                if taper == "tukey" and alpha == 0 and om == 2.0:
                    print(
                        f"  tukey a=0 om=2.0: E={E:.6e}, dE/dtau={lhs:+.6e}, F={Ft:+.6e}, "
                        f"D0={D0:+.6e}, D1={D1:+.6e}, p47_D1={-nu1*(-k*k)*E:+.6e}"
                    )
                    print(f"    neg control (drop D1): resid={lhs - (Ft + D0):+.6e}")
                    print(
                        f"    neg control (literal Eq.47): "
                        f"resid={lhs - (Ft - nu0 * E + nu1 * k * k * E):+.6e}"
                    )
    print(f"  max |Eq.22 resid| = {worst22:.2e} m/s, max |Eq.24 resid| = {worst24:.2e} m^2/s")
    print(f"  max |rect a=0 endpoint flux resid| = {worst_edge:.2e} m/s")
    assert worst22 < 1e-10 and worst24 < 1e-10 and worst_edge < 1e-10

    print("\n== 4. Rattle/AnTT monus & integer-bound check ==")
    assert 255**3 == 16_581_375 and 2 * 255**3 == 33_162_750 < (1 << 32)
    assert 2 * 65_535 == 131_070 < (1 << 32)
    for tau2, tw in [(6, 2), (1, 3), (4, 4), (10, 3)]:
        e4 = (tau2 * tw) * monus(tau2 + tw, monus(tau2, tw))
        f2 = 2 * (tau2 * tw * tw)
        print(f"  (tau2={tau2}, T={tw}): edge_rate4={e4}, 2*forcing_transfer2={f2}, equal={e4 == f2}")
        assert (e4 == f2) == (tau2 >= tw)

    print("\n== 5. Pure-Python 2D periodic box Jacobian check (16x16 x 32) ==")
    N, K, Nt, dt = 16, 4, 32, 0.1
    rng = random.Random(20261229)
    modes = [
        (a, b, rng.gauss(0, 1), rng.uniform(0, 2 * math.pi), rng.uniform(0.2, 3.0), rng.uniform(0, 2 * math.pi))
        for a in range(-K, K + 1)
        for b in range(0, K + 1)
        if (b > 0 or a > 0) and a * a + b * b <= K * K
    ]
    kk = [i if i < N // 2 else i - N for i in range(N)]
    xs = [2.0 * math.pi * i / N for i in range(N)]
    t_mean = 0.5 * (Nt - 1) * dt
    psih = []
    Jh = []
    max_spatial = 0.0
    max_point = 0.0
    for it in range(Nt):
        t = it * dt
        psi = [[0.0] * N for _ in range(N)]
        for a, b, A, p, f, p2 in modes:
            ct = A * math.cos(f * t + p2)
            for ix, x in enumerate(xs):
                for iy, y in enumerate(xs):
                    psi[ix][iy] += ct * math.cos(a * x + b * y + p)
        ph = fft2d([[complex(psi[ix][iy]) for iy in range(N)] for ix in range(N)])
        px = fft2d([[1j * kk[ix] * ph[ix][iy] for iy in range(N)] for ix in range(N)], True)
        py = fft2d([[1j * kk[iy] * ph[ix][iy] for iy in range(N)] for ix in range(N)], True)
        zeta_h = [[-(kk[ix] ** 2 + kk[iy] ** 2) * ph[ix][iy] for iy in range(N)] for ix in range(N)]
        zx = fft2d([[1j * kk[ix] * zeta_h[ix][iy] for iy in range(N)] for ix in range(N)], True)
        zy = fft2d([[1j * kk[iy] * zeta_h[ix][iy] for iy in range(N)] for ix in range(N)], True)
        J = [[(px[ix][iy].real * zy[ix][iy].real - py[ix][iy].real * zx[ix][iy].real) for iy in range(N)] for ix in range(N)]
        sp = sum(psi[ix][iy] * J[ix][iy] for ix in range(N) for iy in range(N))
        max_spatial = max(max_spatial, abs(sp))
        max_point = max(max_point, max(abs(psi[ix][iy] * J[ix][iy]) for ix in range(N) for iy in range(N)))
        psih.append(ph)
        Jh.append(fft2d([[complex(J[ix][iy]) for iy in range(N)] for ix in range(N)]))
    sig = [tukey(it * dt - t_mean, Nt * dt) for it in range(Nt)]
    Nk = [[[0.0] * N for _ in range(N)] for _ in range(Nt)]
    max_N = 0.0
    total_N = 0.0
    for ix in range(N):
        for iy in range(N):
            pt = fft1d([sig[it] * psih[it][ix][iy] for it in range(Nt)])
            jt = fft1d([sig[it] * Jh[it][ix][iy] for it in range(Nt)])
            for iw in range(Nt):
                val = (pt[iw].conjugate() * jt[iw]).real
                Nk[iw][ix][iy] = val
                max_N = max(max_N, abs(val))
                total_N += val
    max_sum_om = max(abs(sum(Nk[iw][ix][iy] for iw in range(Nt))) for ix in range(N) for iy in range(N))
    max_sum_k = max(abs(sum(Nk[iw][ix][iy] for ix in range(N) for iy in range(N))) for iw in range(Nt))
    print(f"  max_t |sum_x psi*J| = {max_spatial:.2e} (point scale ~ {max_point:.2e})")
    print(f"  max |N(k,om)| = {max_N:.3e}; sum_{{k,om}} N = {total_N:+.3e} (rel={abs(total_N)/max_N:.2e})")
    print(f"  max_k |sum_om N| = {max_sum_om:.3e}; max_om |sum_k N| = {max_sum_k:.3e}")
    assert abs(total_N) / max_N < 1e-12
    print("  ALL INDEPENDENT CHECKS PASSED")


if __name__ == "__main__":
    main()
