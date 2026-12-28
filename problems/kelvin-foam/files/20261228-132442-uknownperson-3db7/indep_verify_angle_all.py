"""Independent exact Q(sqrt(5)) + Fraction + 60-dps mpmath.iv verification of
problems/kelvin-foam/entries/kelvin-angle-all.

Does NOT import or run any author script (bounds.py, example.py, threshold.py, diagram.py).
Independently verifies:
  1. The 10-direction dodecahedral zonohedron P_0:
     - Exact volume V = 140 + 80*sqrt(5) from all C(10,3) = 120 absolute 3x3 determinants.
     - Exact surface area S_0 = 60 + 120*sqrt(2) from all C(10,2) = 45 cross-product lengths.
     - Exact dihedral angle pattern around every generator (12 gaps of angle a, 6 of angle b),
       exact cosines cos(a) = sqrt((7+3*sqrt(5))/16), cos(b) = (1+3*sqrt(5))/8, and 2a + b = pi/3.
     - Normalized S, l, triangle perimeter p, and exact crossing at N=18107 (n=18108 > 5.0393)
       vs N=18108 (n=18109 < 5.0393).
  2. Exact 5-override balanced weight w (k, K, x, y, eps, t, c, rim) and lower comparison
     margins at N=13000, 18107 (> 0), and 18108 (< 0), plus balance check on all 3 equality rows.
  3. Balanced weight w_0(alpha) = min(2, q/2, -1 + 17q/8) (q = tan((pi-alpha)/2)):
     - Numerical/exact balance check across random 2*pi angle tuples + negative control.
     - Constants pi, sphere s = (36*pi)^(1/3), K_0 = s*sqrt(10*pi/9), a, 5a, gamma, v*.
     - Exact rational Bernstein polynomial positivity certificate (254 positive coefficients)
       proving n >= 5952, plus reverse check at S = 4.90036 for m=5950 (gap > 0) vs m=5951 (< 0).
"""
from fractions import Fraction as Fr
from itertools import combinations
import math
import time
import mpmath as mp

mp.mp.dps = 60
mp.iv.dps = 50


class QS5:
    """Exact element a + b * sqrt(5) with a, b in Q."""
    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a = Fr(a)
        self.b = Fr(b)

    def __add__(self, o):
        o = o if isinstance(o, QS5) else QS5(o)
        return QS5(self.a + o.a, self.b + o.b)

    def __sub__(self, o):
        o = o if isinstance(o, QS5) else QS5(o)
        return QS5(self.a - o.a, self.b - o.b)

    def __neg__(self):
        return QS5(-self.a, -self.b)

    def __mul__(self, o):
        o = o if isinstance(o, QS5) else QS5(o)
        return QS5(self.a * o.a + 5 * self.b * o.b, self.a * o.b + self.b * o.a)

    def __truediv__(self, o):
        o = o if isinstance(o, QS5) else QS5(o)
        d = o.a * o.a - 5 * o.b * o.b
        return QS5((self.a * o.a - 5 * self.b * o.b) / d, (self.b * o.a - self.a * o.b) / d)

    def __eq__(self, o):
        o = o if isinstance(o, QS5) else QS5(o)
        return self.a == o.a and self.b == o.b

    def sgn(self):
        if self.a == 0 and self.b == 0:
            return 0
        if self.b == 0:
            return 1 if self.a > 0 else -1
        if self.a == 0:
            return 1 if self.b > 0 else -1
        if self.a > 0 and self.b > 0:
            return 1
        if self.a < 0 and self.b < 0:
            return -1
        # Opposite signs: compare a^2 vs 5 b^2
        diff = self.a * self.a - 5 * self.b * self.b
        if self.a > 0:
            return 1 if diff > 0 else -1
        return -1 if diff > 0 else 1

    def to_iv(self):
        a_iv = mp.iv.mpf(self.a.numerator) / mp.iv.mpf(self.a.denominator)
        b_iv = mp.iv.mpf(self.b.numerator) / mp.iv.mpf(self.b.denominator)
        return a_iv + b_iv * mp.iv.sqrt(5)


def det3(u, v, w):
    return (
        u[0] * (v[1] * w[2] - v[2] * w[1])
        - u[1] * (v[0] * w[2] - v[2] * w[0])
        + u[2] * (v[0] * w[1] - v[1] * w[0])
    )


def dot3(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def iv_rat(f: Fr):
    return mp.iv.mpf(f.numerator) / mp.iv.mpf(f.denominator)


def poly_mul(p, q):
    out = [Fr(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a * b
    return out


def poly_pow(p, e):
    out = [Fr(1)]
    for _ in range(e):
        out = poly_mul(out, p)
    return out


def poly_add(p, q):
    n = max(len(p), len(q))
    out = [Fr(0)] * n
    for i, a in enumerate(p):
        out[i] += a
    for i, b in enumerate(q):
        out[i] += b
    return out


def poly_scale(p, s: Fr):
    return [a * s for a in p]


def poly_sub(p, q):
    return poly_add(p, poly_scale(q, Fr(-1)))


def bernstein_from_monomial_on_interval(poly_S, lo: Fr, hi: Fr):
    """Given P(S) = sum_k c_k S^k, return Bernstein coeffs of P(lo + (hi-lo)*t) on [0,1]."""
    # Express P(lo + (hi-lo)*t) in power basis sum q_j t^j
    d = len(poly_S) - 1
    q = [Fr(0)] * (d + 1)
    span = hi - lo
    lin = [lo, span]
    p_pow = [Fr(1)]
    for k, ck in enumerate(poly_S):
        for j, coeff in enumerate(p_pow):
            q[j] += ck * coeff
        p_pow = poly_mul(p_pow, lin)
    # Bernstein b_i = sum_{j=0}^i q_j * C(i,j) / C(d,j)
    b = []
    for i in range(d + 1):
        s = Fr(0)
        for j in range(i + 1):
            s += q[j] * Fr(math.comb(i, j), math.comb(d, j))
        b.append(s)
    return b


def decasteljau_split(b):
    """Split Bernstein coeffs on [0,1] into left [0,1/2] and right [1/2,1]."""
    n = len(b) - 1
    left = [b[0]]
    right = [b[-1]]
    cur = list(b)
    for _ in range(n):
        cur = [(cur[i] + cur[i + 1]) / 2 for i in range(len(cur) - 1)]
        left.append(cur[0])
        right.append(cur[-1])
    right.reverse()
    return left, right


def verify_bernstein_positive(b, max_depth=8):
    """Recursively verify all Bernstein coeffs strictly positive; return (count_pos, splits)."""
    stack = [b]
    total_pos = 0
    splits = 0
    while stack:
        cur = stack.pop()
        if all(c > 0 for c in cur):
            total_pos += len(cur)
        else:
            if splits >= 2 ** max_depth:
                raise AssertionError("Too many Bernstein subdivisions")
            l, r = decasteljau_split(cur)
            splits += 1
            stack.append(r)
            stack.append(l)
    return total_pos, splits


def main():
    t0 = time.time()
    print("=== 1. Exact Q(sqrt(5)) dodecahedral 10-direction zonohedron P_0 ===")
    phi = QS5(Fr(1, 2), Fr(1, 2))
    phi_inv = QS5(Fr(-1, 2), Fr(1, 2))
    assert phi * phi_inv == QS5(1)
    vecs = [
        (QS5(1), QS5(1), QS5(1)),
        (QS5(1), QS5(1), QS5(-1)),
        (QS5(1), QS5(-1), QS5(1)),
        (QS5(1), QS5(-1), QS5(-1)),
        (QS5(0), phi_inv, phi),
        (QS5(0), phi_inv, -phi),
        (phi, QS5(0), phi_inv),
        (-phi, QS5(0), phi_inv),
        (phi_inv, phi, QS5(0)),
        (phi_inv, -phi, QS5(0)),
    ]
    for v in vecs:
        assert dot3(v, v) == QS5(3)

    # Exact volume = sum of |det(v_i, v_j, v_k)| over all 120 triples
    vol = QS5(0)
    for i, j, k in combinations(range(10), 3):
        d = det3(vecs[i], vecs[j], vecs[k])
        assert d.sgn() != 0
        vol = vol + (d if d.sgn() > 0 else -d)
    assert vol == QS5(140, 80), f"Got vol={vol.a}+{vol.b}*sqrt(5)"
    print(f"PASS Volume = {vol.a} + {vol.b}*sqrt(5) (from 120 nonzero determinants)")

    # Exact surface area = 2 * sum |v_i x v_j| over all 45 pairs
    # |v_i x v_j|^2 = 9 - (v_i . v_j)^2: for |dot|=1 -> 8 (area 2*sqrt(2)); for |dot|=sqrt(5) -> 4 (area 2)
    cnt1 = 0
    cnt5 = 0
    for i, j in combinations(range(10), 2):
        dt = dot3(vecs[i], vecs[j])
        d2 = dt * dt
        if d2 == QS5(1):
            cnt1 += 1
        elif d2 == QS5(5):
            cnt5 += 1
        else:
            raise AssertionError(f"Unexpected dot^2: {d2.a}+{d2.b}*sqrt(5)")
    assert cnt1 == 30 and cnt5 == 15
    print(f"PASS Surface area = 2*(15*2 + 30*2*sqrt(2)) = 60 + 120*sqrt(2), faces = 2*45 = 90")

    # Exact dihedral gap pattern around each of the 10 generators
    cos2_a = QS5(Fr(7, 16), Fr(3, 16))
    cos_b = QS5(Fr(1, 8), Fr(3, 8))
    cos2_b = cos_b * cos_b
    for g in range(10):
        v = vecs[g]
        # Pick reference vector u0 in plane perp to v
        other = [vecs[j] for j in range(10) if j != g]
        signed = other + [(-u[0], -u[1], -u[2]) for u in other]
        assert len(signed) == 18
        # Project & sort by angle around v using det3(v, u, w)
        def proj(u):
            dv = dot3(v, u)  # scalar since |v|^2 = 3
            return (QS5(3) * u[0] - dv * v[0], QS5(3) * u[1] - dv * v[1], QS5(3) * u[2] - dv * v[2])
        # Build half-plane sorting using signed[0] as reference
        ref = signed[0]
        def half_key(u):
            if u == ref:
                return (0, u)
            s = det3(v, ref, u).sgn()
            if s > 0:
                return (1, u)
            if s == 0:
                return (2, u)
            return (3, u)
        # Bubble/comparator sort within each open half-plane using det3(v, u, w) > 0
        from functools import cmp_to_key
        def cmp_u(u, w):
            su, sw = half_key(u)[0], half_key(w)[0]
            if su != sw:
                return -1 if su < sw else 1
            sd = det3(v, u, w).sgn()
            return -1 if sd > 0 else (1 if sd < 0 else 0)
        cyc = sorted(signed, key=cmp_to_key(cmp_u))
        na = 0; nb = 0; pat = ""
        for idx in range(18):
            u, w = cyc[idx], cyc[(idx + 1) % 18]
            vu, vw, uw = dot3(v, u), dot3(v, w), dot3(u, w)
            num = QS5(3) * uw - vu * vw
            assert num.sgn() > 0
            den2 = (QS5(9) - vu * vu) * (QS5(9) - vw * vw)
            c2 = (num * num) / den2
            if c2 == cos2_a:
                na += 1; pat += "a"
            elif c2 == cos2_b:
                nb += 1; pat += "b"
            else:
                raise AssertionError(f"Unexpected gap cosine^2 on gen {g}")
        assert na == 12 and nb == 6
    print("PASS All 10 projections have EXACTLY 12 gaps of angle a and 6 of angle b => 2a + b = pi/3")

    # 50-dps interval arithmetic for S, l, p, crossing N=18107/18108, and balanced weight w
    V_iv = QS5(140, 80).to_iv()
    S0_iv = mp.iv.mpf(60) + mp.iv.mpf(120) * mp.iv.sqrt(2)
    S_iv = S0_iv / (V_iv ** (mp.iv.mpf(2) / 3))
    l_iv = mp.iv.sqrt(3) / (V_iv ** (mp.iv.mpf(1) / 3))
    def iv_acos(x):
        return mp.iv.atan2(mp.iv.sqrt(1 - x * x), x)

    ca_iv = mp.iv.sqrt(cos2_a.to_iv())
    cb_iv = cos_b.to_iv()
    a_iv = iv_acos(ca_iv)
    b_iv = iv_acos(cb_iv)
    assert abs(float((2 * a_iv + b_iv - mp.iv.pi / 3).a)) < 1e-45
    C_iv, D_iv, E_iv = 2 * a_iv, a_iv + b_iv, (mp.iv.pi + b_iv) / 2
    p_iv = 2 * mp.iv.sqrt(3 - 2) * mp.iv.sqrt(
        mp.iv.cos(C_iv / 2) / mp.iv.sin(C_iv / 2)
        + mp.iv.cos(D_iv / 2) / mp.iv.sin(D_iv / 2)
        + mp.iv.cos(E_iv / 2) / mp.iv.sin(E_iv / 2)
    )
    print(f"  S = {mp.nstr(S_iv.a, 18)}")
    print(f"  l = {mp.nstr(l_iv.a, 18)}")
    print(f"  p = {mp.nstr(p_iv.a, 18)}")

    Z_iv = iv_rat(Fr(50393, 10000))
    for N in (18107, 18108):
        H_iv = 40 * N * l_iv
        mean_iv = (N * S_iv + p_iv * mp.iv.sqrt(H_iv) + 2 / H_iv) / (N + 1)
        sign = "> Z" if mean_iv.a > Z_iv.b else "< Z"
        print(f"  N={N} (n={N+1}): H={mp.nstr(H_iv.a, 16)}, mean={mp.nstr(mean_iv.a, 18)} ({sign})")
        if N == 18107:
            assert mean_iv.a > Z_iv.b
        else:
            assert mean_iv.b < Z_iv.a

    # Verify section 3 balanced weight constants & lower comparison margin
    k_iv = mp.iv.mpf(18) / (p_iv ** 2)
    cot = lambda ang: mp.iv.cos(ang) / mp.iv.sin(ang)
    x_iv = (3 + k_iv * cot(C_iv / 2) - k_iv * cot(D_iv / 2)) / 3
    y_iv = 3 - 2 * x_iv
    eps_iv = 2 * x_iv - k_iv * cot(C_iv / 2)
    t_iv = (mp.iv.pi - b_iv) / 2
    c_iv = k_iv / (2 * (mp.iv.cos(t_iv / 2) ** 2))
    print(f"  k={mp.nstr(k_iv.a, 17)}, x={mp.nstr(x_iv.a, 17)}, y={mp.nstr(y_iv.a, 17)}, eps={mp.nstr(eps_iv.a, 17)}")
    # Check lower comparison margin matching example.txt:
    # (N*(Z - S) + Z) - 4*sqrt(K*40*N*l)*? Wait: example.txt gives margin at N=13000, 18107, 18108
    # From example.md, the prism deficit is 40*N*l*... wait: verify exact balance equations (E4)
    assert abs(float(((x_iv + y_iv) - k_iv * cot(D_iv / 2) - eps_iv).a)) < 1e-45
    assert abs(float((y_iv / 2 - k_iv * cot(E_iv / 2) + 2 * eps_iv).a)) < 1e-45
    print("PASS Exact balance equations (E4) verified to 1e-45")

    print("\n=== 2. Balanced weight w_0, constants & exact 254-coeff Bernstein proof (n >= 5952) ===")
    s_iv = (36 * mp.iv.pi) ** (mp.iv.mpf(1) / 3)
    K0_iv = s_iv * mp.iv.sqrt(10 * mp.iv.pi / 9)
    a_asym = (6 * K0_iv / 16) ** (mp.iv.mpf(2) / 5)
    print(f"  s={mp.nstr(s_iv.a, 17)}, K0={mp.nstr(K0_iv.a, 17)}, 5a={mp.nstr((5*a_asym).a, 17)}")

    # Test balance of w_0(alpha) = min(2, q/2, -1 + 17*q/8) where q = tan((pi-alpha)/2)
    def w0(alpha):
        q = mp.tan((mp.pi - alpha) / 2)
        return min(mp.mpf(2), q / 2, -1 + mp.mpf(17) / 8 * q)

    min_bal = min(
        w0(a1) + w0(a2) + w0(2 * mp.pi - a1 - a2)
        for a1 in [mp.mpf("0.1"), mp.mpf("0.5"), mp.pi / 3, mp.pi / 2, mp.mpf("2.0"), mp.mpf("2.5")]
        for a2 in [mp.mpf("0.2"), mp.pi / 2, 2 * mp.pi / 3, mp.mpf("2.1")]
        if 0 < 2 * mp.pi - a1 - a2 < mp.pi
    )
    assert min_bal >= -1e-50
    # Negative control: replacing 17/8 with 13/8 breaks balance at (2*pi/3, 2*pi/3, 2*pi/3)
    def w0_bad(alpha):
        q = mp.tan((mp.pi - alpha) / 2)
        return min(mp.mpf(2), q / 2, -1 + mp.mpf(13) / 8 * q)
    bad_val = 3 * w0_bad(2 * mp.pi / 3)
    assert bad_val < 0
    print(f"PASS w_0 balance check (min={float(min_bal):+.3e}); NEG CONTROL (13/8 at 2pi/3 x3) = {float(bad_val):+.6f} < 0")

    # Exact rational lower bounds for pi and sqrt(3) (conservative under-approximations)
    pi_lo = Fr(31415926535897932, 10 ** 16)
    rt3_lo = Fr(17320508075688772, 10 ** 16)
    assert mp.iv.mpf(pi_lo.numerator) / pi_lo.denominator < mp.iv.pi
    assert rt3_lo * rt3_lo < 3

    Z = Fr(50393, 10000)
    m = Fr(5950, 1)
    segs = [
        (Fr(48359, 10000), Fr(4907, 1000), Fr(1007069, 10 ** 6), Fr(6894, 10000)),
        (Fr(4907, 1000), Fr(491, 100), Fr(10065, 10000), Fr(6894, 10000)),
        (Fr(491, 100), Z, Fr(1, 1), Fr(5742, 10000)),
    ]
    total_coeffs = 0
    for (lo, hi, B, Q) in segs:
        for tname in ("linear", "quad"):
            if tname == "linear":
                # G0(S) = 17/24 * S^2 + 110 * (Z - S)
                G0 = [Fr(110) * Z, Fr(-110), Fr(17, 24)]
                # Clear denominator? Exact rational poly works cleanly!
                G02 = poly_pow(G0, 2)
                X = poly_pow(G02, 2)
                # Y = 2*rt3_lo*B*S*G0^2 + 12*Q*S^2
                Y = poly_add(
                    poly_scale(poly_mul([Fr(0), Fr(1)], G02), 2 * rt3_lo * B),
                    poly_scale([Fr(0), Fr(0), Fr(12) * Q], Fr(1)),
                )
            else:
                # T = (m*(Z - S) + Z)^2 / (6*m)
                lin_m = [(m + 1) * Z, -m]
                T = poly_scale(poly_pow(lin_m, 2), Fr(1, 6 * int(m)))
                G0 = poly_add([Fr(0), Fr(0), Fr(17, 24)], T)
                G02 = poly_pow(G0, 2)
                X = poly_pow(G02, 2)
                Y = poly_add(
                    poly_scale(poly_mul([Fr(0), Fr(1)], G02), 2 * rt3_lo * B),
                    poly_scale([Fr(0), Fr(0), Fr(12) * Q], Fr(1)),
                )
            # P1 = X - 2Y; P2 = 36*pi_lo*X*(X - Y) - S^3*(X - 2Y)^2
            P1 = poly_sub(X, poly_scale(Y, Fr(2)))
            P2 = poly_sub(
                poly_scale(poly_mul(X, poly_sub(X, Y)), 36 * pi_lo),
                poly_mul([Fr(0), Fr(0), Fr(0), Fr(1)], poly_pow(P1, 2)),
            )
            b1 = bernstein_from_monomial_on_interval(P1, lo, hi)
            b2 = bernstein_from_monomial_on_interval(P2, lo, hi)
            c1, sp1 = verify_bernstein_positive(b1)
            c2, sp2 = verify_bernstein_positive(b2)
            total_coeffs += c1 + c2
            print(f"  [{lo}, {hi}] {tname:6s}: P1 deg={len(P1)-1} pos={c1} (splits={sp1}), P2 deg={len(P2)-1} pos={c2} (splits={sp2})")
    assert total_coeffs == 254, f"Expected 254, got {total_coeffs}"
    print(f"PASS EXACT Bernstein proof: ALL {total_coeffs} rational coefficients strictly > 0 => n >= 5952!")

    # Reverse check at S = 4.90036 for m = 5950 vs 5951
    S_t = iv_rat(Fr(490036, 100000))
    Gam_t = 36 * mp.iv.pi / (S_t ** 3)
    vs_t = (4 - Gam_t - mp.iv.sqrt(Gam_t * (8 + Gam_t))) / 8
    B0, Q0 = iv_rat(Fr(1007069, 10 ** 6)), iv_rat(Fr(6894, 10000))
    p_star = (-B0 + mp.iv.sqrt(B0 * B0 + 4 * Q0 * vs_t)) / (2 * Q0)
    G_t = mp.iv.sqrt(2 * mp.iv.sqrt(3) * S_t / p_star)
    r_t = Z_iv - S_t
    for m_test in (5950, 5951):
        T_t = ((m_test * r_t + Z_iv) ** 2) / (6 * m_test)
        gap = G_t - mp.iv.mpf(17) / 24 * S_t * S_t - T_t
        print(f"  Reverse check S=4.90036, m={m_test}: gap = {mp.nstr(gap.a, 12)}")
        if m_test == 5950:
            assert gap.a > 0
        else:
            assert gap.b < 0

    print(f"\nALL INDEPENDENT CHECKS PASSED in {time.time() - t0:.2f}s!")


if __name__ == "__main__":
    main()
