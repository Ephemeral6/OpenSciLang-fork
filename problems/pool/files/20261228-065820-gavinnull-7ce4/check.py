# Independent check: tail truncation of a piecewise-constant-u'' Caputo scheme, 1<nu<2.
# D_n = tau^(2-nu)/Gamma(3-nu) * sum_{k=0}^{n-1} a_k g_{n-1-k},  a_k=(k+1)^(2-nu)-k^(2-nu),
# g_j = value of u'' on [t_j, t_{j+1}].  Window M keeps k<M; tail E_n = the k>=M part.
from mpmath import mp, mpf, gamma, floor, nsum, inf
import numpy as np

mp.dps = 40
tau = mpf(1)  # error scales as tau^(2-nu); set tau=1, G=1


def a(k, nu):
    return mpf(k + 1) ** (2 - nu) - mpf(k) ** (2 - nu)


def worst_tail(n, M, nu):  # sup_{|g|<=1} |E_n| = sum_{k=M}^{n-1} a_k (telescoping)
    return (mpf(n) ** (2 - nu) - mpf(M) ** (2 - nu)) / gamma(3 - nu)


def alt_tail_np(n, M, nu):  # g_j=(-1)^j, direct float sum
    k = np.arange(M, n, dtype=np.float64)
    ak = (k + 1) ** (2 - nu) - k ** (2 - nu)
    sgn = np.where(((n - 1 - k).astype(np.int64) % 2) == 0, 1.0, -1.0)
    return float(np.sum(ak * sgn)) / float(gamma(3 - nu))


print("== C0: telescoping check sum_{k=M}^{n-1} a_k vs closed form (mpmath) ==")
for nu in (mpf("1.1"), mpf("1.5"), mpf("1.9")):
    M, n = 10, 2000
    direct = sum(a(k, nu) for k in range(M, n)) / gamma(3 - nu)
    print(f"nu={nu} M={M} n={n} direct={mp.nstr(direct, 15)} closed={mp.nstr(worst_tail(n, M, nu), 15)}")

print("\n== C1: worst-case tail (|u''|<=1, tau=1) grows like n^(2-nu)/Gamma(3-nu) ==")
for nu in (mpf("1.1"), mpf("1.5"), mpf("1.9")):
    for M in (10, 100, 1000):
        row = [mp.nstr(worst_tail(n, M, nu), 8) for n in (10**4, 10**6, 10**8, 10**12)]
        print(f"nu={nu} M={M}: n=1e4,1e6,1e8,1e12 ->", row)
# constant u''=1 (u=t^2/2): exact Caputo t^(2-nu)/Gamma(3-nu); scheme exact for this u; tail = worst case
nu = mpf("1.5"); n = 10**6; M = 100
print(f"u=t^2/2, nu=1.5, n=1e6: exact={mp.nstr(mpf(n)**(2-nu)/gamma(3-nu),12)} "
      f"window M=100 keeps {mp.nstr(mpf(M)**(2-nu)/gamma(3-nu),12)}")

print("\n== Alternating history g_j=(-1)^j: |tail| <= a_M/Gamma(3-nu), bounded in n ==")
for nu in (1.1, 1.5, 1.9):
    for M in (10, 100):
        bound = float(a(M, mpf(nu)) / gamma(3 - mpf(nu)))
        vals = [alt_tail_np(n, M, nu) for n in (10**3, 10**3 + 1, 10**5, 10**5 + 1, 10**7, 10**7 + 1)]
        mx = max(abs(v) for v in vals)
        print(f"nu={nu} M={M} bound a_M/G={bound:.6e} tails={['%.6e' % v for v in vals]} max<=bound:{mx <= bound*(1+1e-9)}")

print("\n== Boundary controls ==")
print("nu=2: a_0=1, a_k=0 (k>=1) -> tail 0:", [a(k, mpf(2)) for k in range(4)])
print("nu=1: a_k=1 -> worst tail n-M (linear):", mp.nstr(worst_tail(10**6, 10, mpf(1)), 10))

print("\n== C2: pulse outside window: g_j=1 only at j=n-1-K, K>=M ==")
nu = mpf("1.5"); M = 50
for K in (49, 50, 500):
    true = a(K, nu) / gamma(3 - nu); kept = true if K < M else 0
    print(f"K={K}: full={mp.nstr(true,10)} windowed={mp.nstr(kept,10)}")

print("\n== C3: weights floored to F fractional bits; tail of floored weights ==")
for nu in (mpf("1.5"), mpf("1.9")):
    for F in (16, 24):
        q = mpf(2) ** -F
        # last k with a_k >= q  (a_k decreasing)
        lo, hi = 0, 10**15
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if a(mid, nu) >= q: lo = mid
            else: hi = mid
        kstar = lo
        if kstar + 1 >= 10**12:
            print(f"nu={nu} F={F}: floor(a_k*2^F)=0 only for k>{kstar} (beyond n=1e12)"); continue
        print(f"nu={nu} F={F}: floor(a_k*2^F)=0 for all k>{kstar}; true tail beyond that to n=1e12: "
              f"{mp.nstr(worst_tail(10**12, kstar+1, nu)*gamma(3-nu),8)} (in units tau^(2-nu)*G, before 1/Gamma)")

print("\n== C4: u=t^3, g_j = u'' at midpoint 6(t_j+tau/2), vs exact Caputo 6 t^(3-nu)/Gamma(4-nu) ==")
for nu in (mpf("1.5"),):
    for n in (1, 10, 100):
        disc = sum(a(k, nu) * 6 * (mpf(n - 1 - k) + mpf(1) / 2) for k in range(n)) / gamma(3 - nu)
        exact = 6 * mpf(n) ** (3 - nu) / gamma(4 - nu)
        print(f"nu=1.5 tau=1 n={n}: discrete={mp.nstr(disc,15)} exact={mp.nstr(exact,15)} diff={mp.nstr(disc-exact,6)}")

# ---- Specific cases (chosen after the blind pass, to compare with the target record) ----
from math import isqrt
nu = mpf(3) / 2; G = gamma(3 - nu)  # = sqrt(pi)/2
print("\n== Specific cases, nu=3/2, h=1 ==")
print("C1 n=16 M=4: full", mp.nstr(mpf(16) ** (2 - nu) / G, 16), "trunc", mp.nstr(mpf(4) ** (2 - nu) / G, 16),
      "rel", mp.nstr(1 - (mpf(4) / 16) ** (2 - nu), 16))
print("C1 n=10000 M=100: full", mp.nstr(mpf(10000) ** (2 - nu) / G, 17), "trunc", mp.nstr(mpf(100) ** (2 - nu) / G, 17),
      "worst tail", mp.nstr(worst_tail(10000, 100, nu), 17), "rel", mp.nstr(1 - (mpf(100) / 10000) ** (2 - nu), 10))
n, M = 10000, 100  # D2_j = (-1)^j, j=1..n, lag k=n-j
alt = sum(a(k, nu) * (-1) ** (n - k) for k in range(M, n)) / G
print("alt n=10000 M=100: |tail| =", mp.nstr(abs(alt), 17), " Leibniz a_M/G =", mp.nstr(a(M, nu) / G, 17))
print("C2 n=5 M=4 D2_1=1: full =", mp.nstr(a(4, nu) / G, 16), "(2(sqrt5-2)/sqrt(pi))")
Sw, M, n = 100, 2500, 10000
fl = lambda k: int(floor(Sw * a(k, nu)))
print("C3 S_w=100: floor(100 b_2499) =", fl(2499), " floor(100 b_2500) =", fl(2500),
      " sum_{k=2500}^{9999} floor =", sum(fl(k) for k in range(M, n)), " exact scaled tail =", mp.nstr(Sw * (mpf(n).sqrt() - mpf(M).sqrt()), 12))
disc = sum(a(k, nu) * (4 - k) for k in range(4)) / G  # u=t^3/6, right endpoint D2_j=j
exact = mpf(4) ** (3 - nu) / gamma(4 - nu)
print("C4 right-endpoint n=4: discrete", mp.nstr(disc, 16), "exact", mp.nstr(exact, 16), "gap", mp.nstr(disc - exact, 15),
      "rel", mp.nstr((disc - exact) / exact, 6))
# fixed-point stress: n=M=1, d=10, S_c=10, S_w=1000, c_hat=C_hi=12, w_0=floor(1000*b_0)=1000, W_hi=1000, T_hi=0
c = 1 / G; Sc, Sw, d = 10, 1000, 10
chat = int(mp.ceil(Sc * c)); w0 = int(floor(Sw * a(0, nu)))
actual = abs(Sc * c * Sw * a(0, nu) * d - chat * w0 * d)
print("stress: c_hat", chat, "w0", w0, "actual scaled err", mp.nstr(actual, 16),
      "bound w/o last term", chat * (0 + 1 * d), "full bound", chat * (0 + 1 * d) + 1000 * d)
print("u16^6 max:", 65535 * (2 * 65535 ** 2) + 65535 ** 2, "< 2^64-1:", 65535 * (2 * 65535 ** 2) + 65535 ** 2 < 2 ** 64 - 1)
# integer criterion for nu=3/2: q <= Sw(sqrt(k+1)-sqrt(k)) <=> q<=Sw and 4 q^2 Sw^2 k <= (Sw^2-q^2)^2
bad = 0
for Sw in (1, 7, 100, 1000):
    for k in range(0, 3000):
        for q in range(0, Sw + 2):
            lhs = mpf(q) <= Sw * a(k, nu)
            rhs = q <= Sw and 4 * q * q * Sw * Sw * k <= (Sw * Sw - q * q) ** 2
            bad += lhs != rhs
        if Sw > 100 and k > 300: break
print("isqrt criterion mismatches:", bad)
bad = sum(isqrt(S * S * m - 1) + 1 != int(mp.ceil(S * mpf(m).sqrt())) or isqrt(S * S * m) != int(floor(S * mpf(m).sqrt()))
          for S in (1, 3, 100, 1000) for m in range(1, 5000))
print("ceil/floor isqrt mismatches:", bad)
