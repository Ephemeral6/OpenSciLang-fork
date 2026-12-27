# Independent interval certificate for kelvin-n-cap Theorems B / C (OpenSciLang verification).
# g(S) = min{S^2/3, (2/3)S^2 - (pi/18) c S^2/(u_c - 1)},  u_c = (S(1+c^2/6)/s0)^(3/2),  V = 1.
# Box endpoints are exact rationals; each box is evaluated as one mpmath interval (iv),
# so no monotonicity argument is used. c is picked per box by float optimisation and
# rounded to k/10^6 (the choice affects only whether a box passes, not soundness).
import sys, math, time
from fractions import Fraction as F
import mpmath
from mpmath import iv, mp
from scipy.optimize import minimize_scalar

iv.dps = 45
PI = iv.pi
S0 = (36 * PI) ** (iv.mpf(1) / 3)
s0f = (36 * math.pi) ** (1 / 3)

def Q(fr):                      # interval enclosing a rational
    return iv.mpf(fr.numerator) / fr.denominator

S0_LO = F(48359758, 10**7)
assert Q(S0_LO).b < S0.a        # start point is below s0

def best_c(S):
    f = lambda c: -c / ((S * (1 + c * c / 6) / s0f) ** 1.5 - 1)
    return F(round(minimize_scalar(f, bounds=(1e-4, 6), method='bounded',
                                   options={'xatol': 1e-10}).x * 10**6), 10**6)

def g_up(a, b):                 # rigorous upper bound of g on [a,b], a,b rationals
    S = iv.mpf([Q(a).a, Q(b).b])
    up = (S * S / 3).b
    C = Q(best_c(float(a + b) / 2))
    den = (S * (1 + C * C / 6) / S0) ** (iv.mpf(3) / 2) - 1
    if den.a > 0:
        up = min(up, (S * S * (iv.mpf(2) / 3 - PI / 18 * C / den)).b)
    return up

def certify(test, lo, hi, nbox=400, maxdepth=60):
    stack =[(lo + (hi - lo) * F(k, nbox), lo + (hi - lo) * F(k + 1, nbox), 0) for k in range(nbox)][::-1]
    n, upto = 0, lo
    while stack:
        a, b, d = stack.pop()
        if test(a, b):
            assert a == upto     # boxes are accepted left to right without gaps
            upto, n = b, n + 1
        elif d >= maxdepth:
            return False, n, float(a)
        else:
            m = (a + b) / 2
            stack += [(m, b, d + 1), (a, m, d + 1)]
    assert upto == hi
    return True, n, None

def line_test(z, q):
    Z, Qq = Q(z), Q(q)
    return lambda a, b: g_up(a, b) < (Qq * (Q(a) - Z)).a

def n_cap(z, T):
    r = (Q(T) - S0) / (Q(z) - S0)
    N = int(mp.floor(r.a))
    assert N == int(mp.floor(r.b))
    assert (S0 + N * (Q(z) - S0)).b <= Q(T).a
    return N, r

ROWS = [("5.0393", "47.6", "137.5"), ("5.03", "66.7", "194.5"), ("5.0", "115.7", "341.5"),
        ("4.95", "264.7", "788.5"), ("4.9", "784", "2346.5")]
NEG = [("5.0393", "47.6", "139"), ("5.0393", "50", "137.5"), ("5.0396", "47.6", "137.5"),
       ("5.0393", "47.6", "137.7")]

if __name__ == "__main__":
    print("python", sys.version.split()[0], "mpmath", mpmath.__version__)
    print("s0 in", S0)
    neg = len(sys.argv) > 1 and sys.argv[1] == "neg"
    for z, q, T in (NEG if neg else ROWS):
        t0 = time.time()
        ok, nb, fp = certify(line_test(F(z), F(q)), S0_LO, F(T), maxdepth=40 if neg else 60)
        msg = f"z={z} q={q} T={T}: proved={ok} boxes={nb} first_fail_box_at={fp}"
        if not neg:
            N, r = n_cap(F(z), F(T))
            msg += f" N={N} ((T-s0)/(z-s0) in [{float(r.a):.6f},{float(r.b):.6f}])"
        print(msg, f"{time.time() - t0:.1f}s")
    if not neg:
        hi = F("4.935975863")
        assert Q(hi).a >= (S0 + iv.mpf(1) / 10).b
        ok, nb, fp = certify(lambda a, b: g_up(a, b) < -7.4, S0_LO, hi)
        print(f"g < -7.4 on [{float(S0_LO)}, {float(hi)}] (covers [s0, s0+0.1]): proved={ok} boxes={nb}")
        ok, nb, fp = certify(lambda a, b: g_up(a, b) < -7.6, S0_LO, hi, maxdepth=40)
        print(f"control g < -7.6 on same range: proved={ok} first_fail_box_at={fp}")
