import math
import time
from fractions import Fraction as F
import mpmath as mp
import sympy as sp

mp.mp.dps = 50


def part_a_q2_exact():
    print("=== PART A: Exact q=2 rational moments (independent SymPy + Fraction) ===")
    m_s, n_s = sp.symbols("m n", positive=True, integer=True)
    a_s, b_s = sp.symbols("a b", nonnegative=True, integer=True)
    d_s = m_s * n_s
    # Independent symbolic check of cleared-denominator identity
    p60 = m_s**2 * n_s**2 - m_s * n_s**2 - m_s**2 * n_s + 5 * d_s - 4 * m_s - 4 * n_s + 8
    ET_s = (m_s - 1) * (n_s - 1) / (d_s + 1)
    ET2_s = (m_s - 1) * (n_s - 1) * p60 / ((d_s + 1) * (d_s + 2) * (d_s + 3))
    VT_s = 2 * (m_s - 1) * (m_s + 1) * (n_s - 1) * (n_s + 1) / ((d_s + 1) ** 2 * (d_s + 2) * (d_s + 3))
    id_diff = sp.simplify(ET2_s - ET_s**2 - VT_s)
    print(f"  Symbolic ET2 - ET^2 - VT = {id_diff}")
    assert id_diff == 0

    # Independent Beta-integral check for m=2 via exact rational polynomials
    def exact_m2_q2(n):
        # f(x) = C * (1-2x)^2 * (x(1-x))^(n-2) on [0, 1/2], symmetric on [0, 1] with factor 1/2
        x = sp.Symbol("x", real=True)
        dens = (1 - 2 * x) ** 2 * (x * (1 - x)) ** (n - 2)
        norm = sp.Rational(1, 1) / sp.integrate(dens, (x, 0, sp.Rational(1, 2)))
        T = x**2 + (1 - x) ** 2  # 1 - T_2
        ET = sp.Rational(1, 1) - sp.integrate(norm * T * dens, (x, 0, sp.Rational(1, 2)))
        ET2 = sp.integrate(norm * (1 - T) ** 2 * dens, (x, 0, sp.Rational(1, 2)))
        return F(int(ET.p), int(ET.q)), F(int((ET2 - ET**2).p), int((ET2 - ET**2).q))

    for m, n in [(1, 1), (2, 2), (2, 3), (2, 4), (3, 3), (3, 4)]:
        d = m * n
        a, b = m - 1, n - 1
        ET = F(a * b, d + 1)
        VT = F(2 * a * (a + 2) * b * (b + 2), (d + 1) ** 2 * (d + 2) * (d + 3))
        if m == 2:
            e2, v2 = exact_m2_q2(n)
            assert ET == e2 and VT == v2
        print(f"  q=2 m={m} n={n}: E[T]={str(ET):>4} ({float(ET):.6f})  V[T]={str(VT):>6} ({float(VT):.8f})")

    den15 = (15 * 15 + 1) ** 2 * (15 * 15 + 2) * (15 * 15 + 3)
    den16 = (16 * 16 + 1) ** 2 * (16 * 16 + 2) * (16 * 16 + 3)
    assert den15 < 2**32 < den16
    print(f"  u32 bound: m=n=15 den={den15} < 2^32 < {den16} (m=n=16)")


def laguerre_eg_l2_direct(m, n, q):
    # Direct exact multi-dimensional/2D or orthogonal-polynomial Laguerre evaluation using mpmath (50 dps)
    # Using exact Christoffel-Darboux kernel K(x,x) = sum_{k=0}^{m-1} c_k x^(n-m) e^{-x} (L_k^{n-m}(x))^2
    # Wait: E_g[L^2] = (E_g[L])^2 + I1 - I2 with I1 = int_0^oo x^{2q} K(x,x) dx, I2 = sum_{i,j} A_{i,j}^2
    # Evaluate I1 and A_{i,j} directly by mpmath.quad on generalized Laguerre polynomials!
    # Also note this computes the TRUE integral (converges iff n-m+2q > -1)!
    alpha = n - m

    def lag_norm(k):
        return mp.factorial(k) / mp.factorial(k + alpha)

    def K_xx(x):
        s = mp.mpf(0)
        for k in range(m):
            lk = mp.laguerre(k, alpha, x)
            s += lag_norm(k) * lk * lk
        return s * (x**alpha) * mp.exp(-x)

    def A_ij(i, j):
        # int_0^oo x^{alpha+q} e^{-x} L_i^alpha(x) L_j^alpha(x) dx
        return mp.sqrt(lag_norm(i) * lag_norm(j)) * mp.quad(
            lambda x: (x ** (alpha + q)) * mp.exp(-x) * mp.laguerre(i, alpha, x) * mp.laguerre(j, alpha, x),
            [0, 1, 10, mp.inf],
        )

    EgL = mp.quad(lambda x: (x**q) * K_xx(x), [0, 1, 10, mp.inf])
    I1 = mp.quad(lambda x: (x ** (2 * q)) * K_xx(x), [0, 1, 10, mp.inf])
    I2 = mp.mpf(0)
    for i in range(m):
        for j in range(m):
            I2 += A_ij(i, j) ** 2
    return EgL, EgL**2 + I1 - I2


def eq54_mp(m, n, q):
    # High-precision mpmath evaluation of Wei's Eq. (54) (analytic continuation when q <= (m-n-1)/2)
    q = mp.mpf(q)

    def f32(a1, a2, a3, b1, b2, N):
        s = mp.mpf(0)
        for k in range(N):
            num = mp.rf(a1, k) * mp.rf(a2, k) * mp.rf(a3, k)
            den = mp.rf(b1, k) * mp.rf(b2, k) * mp.factorial(k)
            s += num / den
        return s

    t1 = (m * mp.gamma(n + q) / mp.factorial(n - 1) * f32(1 - m, -q, 1 - q, 1 - n - q, 2, m)) ** 2
    t2 = m * mp.gamma(n + 2 * q) / mp.factorial(n - 1) * f32(1 - m, -2 * q, 1 - 2 * q, 1 - n - 2 * q, 2, m)

    def Lij(i, j):
        return f32(-i, -j, n - m + q + 1, q - i + 1, q - j + 1, min(i, j) + 1) / (
            mp.gamma(q - i + 1)
            * mp.gamma(q - j + 1)
            * mp.sqrt(mp.factorial(i) * mp.factorial(j) * mp.factorial(n - m + i) * mp.factorial(n - m + j))
        )

    s = sum(Lij(i, j) ** 2 for i in range(m) for j in range(m))
    EgL = m * mp.gamma(n + q) / mp.factorial(n - 1) * f32(1 - m, -q, 1 - q, 1 - n - q, 2, m)
    EgL2 = t1 + t2 - (mp.gamma(q + 1) ** 4) * (mp.gamma(n - m + q + 1) ** 2) * s
    return EgL, EgL2


def part_b_domain_counterexample():
    print("\n=== PART B: Domain counterexample & Laguerre direct quadrature (mpmath 50 dps) ===")
    cases = [
        (2, 2, mp.mpf(-3) / 4, False),
        (2, 2, mp.mpf(-1) / 2, False),
        (2, 2, mp.mpf(-1) / 4, True),
        (2, 3, mp.mpf(-3) / 4, True),
        (3, 3, mp.mpf(-3) / 4, False),
        (3, 4, mp.mpf(-3) / 4, True),
    ]
    for m, n, q, conv in cases:
        margin = n - m + 2 * q + 1
        if n - m + 2 * q == -1:
            print(f"  m={m} n={n} q={mp.nstr(q,4)}: conv={conv} margin={mp.nstr(margin,3)} -> Gamma(0) pole, true V[T]=+inf")
            continue
        EgL, EgL2 = eq54_mp(m, n, q)
        pET = (1 - mp.gamma(m * n) / mp.gamma(m * n + q) * EgL) / (q - 1)
        pET2 = (1 - 2 * mp.gamma(m * n) / mp.gamma(m * n + q) * EgL + mp.gamma(m * n) / mp.gamma(m * n + 2 * q) * EgL2) / (q - 1) ** 2
        pVT = pET2 - pET**2
        msg = f"  m={m} n={n} q={mp.nstr(q,4)}: conv={str(conv):5s} margin={mp.nstr(margin,3)} | Eq54 Eg[L^2]={mp.nstr(EgL2,10)}  paper_ET2={mp.nstr(pET2,10)}  paper_VT={mp.nstr(pVT,10)}"
        if conv:
            dEgL, dEgL2 = laguerre_eg_l2_direct(m, n, q)
            diff = abs(dEgL2 - EgL2)
            assert diff < mp.mpf("1e-25"), f"mismatch {diff}"
            msg += f" | Laguerre_diff={mp.nstr(diff,3)}"
        print(msg)

    # Exact closed form for m=n=2, q=-3/4
    cf = mp.mpf("0.5") * mp.gamma(mp.mpf(1) / 4) ** 2 - mp.mpf("5.5") * mp.sqrt(mp.pi)
    _, EgL2_22 = eq54_mp(2, 2, mp.mpf(-3) / 4)
    assert abs(cf - EgL2_22) < mp.mpf("1e-40")
    print(f"  Closed form (1/2)Gamma(1/4)^2 - (11/2)sqrt(pi) = {mp.nstr(cf, 14)} (diff={mp.nstr(abs(cf-EgL2_22),3)})")

    # Direct m=2 Beta-quadrature confirmation at n=2, q=-3/4 vs n=3, q=-3/4 & n=2, q=-1/4
    for n, q, conv in [(2, mp.mpf(-1) / 4, True), (3, mp.mpf(-3) / 4, True)]:
        norm = mp.factorial(2 * n - 1) / (mp.factorial(n - 1) * mp.factorial(n - 2))
        dens = lambda x, nn=n, nr=norm: nr * (1 - 2 * x) ** 2 * (x * (1 - x)) ** (nn - 2)
        T = lambda x, qq=q: (1 - x**qq - (1 - x) ** qq) / (qq - 1)
        ET = mp.quad(lambda x: T(x) * dens(x), [0, mp.mpf("0.01"), mp.mpf("0.5")])
        ET2 = mp.quad(lambda x: T(x) ** 2 * dens(x), [0, mp.mpf("0.01"), mp.mpf("0.5")])
        VT = ET2 - ET**2
        print(f"  Direct Beta quad m=2 n={n} q={mp.nstr(q,4)}: V[T]={mp.nstr(VT, 12)}")

    # Verify direct divergence growth as eps -> 0+ for m=n=2, q=-3/4 and m=n=3, q=-3/4
    print("  Cutoff divergence check (m=n=2, q=-3/4, lower cutoff eps -> 0+):")
    norm22 = 6
    for eps in [1e-2, 1e-4, 1e-6, 1e-8]:
        val = mp.quad(lambda x: ((1 - x ** (-0.75) - (1 - x) ** (-0.75)) / (-1.75)) ** 2 * norm22 * (1 - 2 * x) ** 2, [eps, 0.5])
        print(f"    eps={eps:<6g}: truncated E[T^2] = {mp.nstr(val, 8)}")


def part_c_secondary_and_appendix():
    print("\n=== PART C: Secondary defects, monotonicity, Appendix A & AHK25 ===")
    # 1. Dropped Gamma^2(q+1) in Eqs. (51)-(53): m=n=2, q=2, i=j=0
    A00_50 = mp.gamma(3) ** 2 * mp.gamma(3) / (mp.gamma(3) ** 2)
    A00_52 = mp.gamma(3) / (mp.gamma(3) ** 2)
    assert A00_50 == 2 and A00_52 == mp.mpf("0.5")
    print(f"  Eq(48)/(50) A_00={A00_50} vs literal Eq(51)-(53) A_00={A00_52} (ratio={A00_50/A00_52})")

    # 2. Eq. (55) pole at m=n=4, q=2, i=j=3 regularized via direct Laguerre integral
    _, EgL2_44 = laguerre_eg_l2_direct(4, 4, 2)
    print(f"  m=n=4, q=2 direct Laguerre E_g[L^2] = {mp.nstr(EgL2_44, 12)} (expected exact 21024)")
    assert abs(EgL2_44 - 21024) < mp.mpf("1e-25")

    # 3. q < 0 unboundedness & reversed monotonicity (m=2, q=-1/2)
    T_min = (1 - 2 * (mp.mpf("0.5") ** (-mp.mpf("0.5")))) / (-mp.mpf("1.5"))
    print(f"  m=2, q=-1/2: T_min(max-ent)={mp.nstr(T_min, 8)}")
    for k in [4, 8, 12]:
        l2 = mp.mpf(10) ** (-k)
        T = (1 - (1 - l2) ** (-mp.mpf("0.5")) - l2 ** (-mp.mpf("0.5"))) / (-mp.mpf("1.5"))
        print(f"    lam2=1e-{k:<2d}: T={mp.nstr(T, 10)}")

    # 4. Appendix A (q->1 von Neumann) via mpmath.quad (50 dps)
    for n in [2, 3]:
        norm = mp.factorial(2 * n - 1) / (mp.factorial(n - 1) * mp.factorial(n - 2))
        dens = lambda x, nn=n, nr=norm: nr * (1 - 2 * x) ** 2 * (x * (1 - x)) ** (nn - 2)
        Sfn = lambda x: -x * mp.log(x) - (1 - x) * mp.log(1 - x)
        ES = mp.quad(lambda x: Sfn(x) * dens(x), [0, mp.mpf("0.01"), mp.mpf("0.5")])
        VS = mp.quad(lambda x: (Sfn(x) ** 2) * dens(x), [0, mp.mpf("0.01"), mp.mpf("0.5")]) - ES**2
        ES_A24 = mp.digamma(2 * n + 1) - mp.digamma(n) - mp.mpf(3) / (2 * n)
        VS_A1 = -mp.polygamma(1, 2 * n + 1) + mp.mpf(2 + n) / (2 * n + 1) * mp.polygamma(1, n) - mp.mpf(3 * (2 * n + 3)) / (4 * n * n * (2 * n + 1))
        print(f"  Appendix A m=2, n={n}: E[S]={mp.nstr(ES_A24, 12)} (diff={mp.nstr(abs(ES-ES_A24),3)}), V[S]={mp.nstr(VS_A1, 12)} (diff={mp.nstr(abs(VS-VS_A1),3)})")
        assert abs(ES - ES_A24) < mp.mpf("1e-25") and abs(VS - VS_A1) < mp.mpf("1e-25")

    # 5. AHK25 symplectic eigenvalue lam=3
    lam = mp.mpf(3)
    tr2 = 4 / ((lam + 1) ** 2 - (lam - 1) ** 2)
    S_g = -mp.log(2) + 0.5 * (lam + 1) * mp.log(lam + 1) - 0.5 * (lam - 1) * mp.log(lam - 1)
    assert abs(tr2 - mp.mpf(1) / 3) < mp.mpf("1e-40")
    assert abs(S_g - 2 * mp.log(2)) < mp.mpf("1e-40")
    print(f"  AHK25 lam=3: Tr(rho^2)={mp.nstr(tr2, 10)}, S={mp.nstr(S_g, 12)} (=2 ln 2)")


if __name__ == "__main__":
    t0 = time.perf_counter()
    part_a_q2_exact()
    part_b_domain_counterexample()
    part_c_secondary_and_appendix()
    print(f"\nElapsed: {time.perf_counter() - t0:.2f} s")
