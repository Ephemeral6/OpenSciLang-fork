"""Independent verification of crystals/20261226-112017-gavinnull-d223.

Reads ONLY rational data from problems/crystals/files/lj-neighbor-shell/data.json
(never executes author code). Checks:
  1. Exact spectral positivity p(k) > 0 on [0, inf) via exact integer Mobius/subdivision.
  2. Exact space inequality K(y) >= 0 on all 181 pieces of (0, inf) (y = (r/2)^2),
     plus continuity at breakpoints (G(bp) >= min(G_left, G_right)).
  3. Exact bound value h(0)/2 + 5*sum(lambda) <= 9.115582910 and slack.
  4. Exact closed-form vs mpmath quadrature cross-check at v = 0.3, 0.4875, 0.7.
  5. Exact rational counterexamples for shrink_w, no_shells, drop_one, plus scale_p / 1.001.
  6. mpmath.iv interval-arithmetic verification of Legendre lemma, azimuth lemma,
     and all 36 shell rows' geometric inequalities (incl. b(b-a) < b^2 - a^2 < delta^2).
"""
import json
import math
import sys
import time
from fractions import Fraction as F
import mpmath as mp

DELTA = F(91, 100)
C_SPLIT = F(132, 100)
BOUND_TARGET = F(9115582910, 10**9)


def poly_add(a, b):
    n = max(len(a), len(b))
    res = [0] * n
    for i, x in enumerate(a):
        res[i] += x
    for i, x in enumerate(b):
        res[i] += x
    return res


def poly_mul(a, b):
    res = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                res[i + j] += x * y
    return res


def poly_pow(a, e):
    res = [1]
    base = a
    while e > 0:
        if e & 1:
            res = poly_mul(res, base)
        base = poly_mul(base, base)
        e >>= 1
    return res


def poly_eval(a, x):
    acc = 0
    for c in reversed(a):
        acc = acc * x + c
    return acc


def clear_denoms(fracs):
    den = 1
    for q in fracs:
        den = math.lcm(den, q.denominator)
    return [int(q * den) for q in fracs], den


def mobius_to_unit_pos_int(coeffs, lo, hi):
    """Map x in [lo, hi] to t in [0, 1] via x = lo + (hi-lo)*t (exact ints)."""
    # Exact Horner shift and scale with Fraction -> cleared integer list
    # To stay fast, convert coefficients to common denominator once.
    n = len(coeffs) - 1
    num_l, den_l = lo.numerator, lo.denominator
    dx = hi - lo
    num_d, den_d = dx.numerator, dx.denominator
    # Substitute x = (num_l*den_d + num_d*den_l*t) / (den_l*den_d)
    D = den_l * den_d
    # Horner: acc = acc * (A + B*t) + c_k * D^(n-k)
    A = num_l * den_d
    B = num_d * den_l
    acc = [coeffs[n]]
    d_pow = 1
    for k in range(n - 1, -1, -1):
        d_pow *= D
        new_acc = [0] * (len(acc) + 1)
        for i, v in enumerate(acc):
            new_acc[i] += v * A
            new_acc[i + 1] += v * B
        new_acc[0] += coeffs[k] * d_pow
        acc = new_acc
    return acc


def mobius_inf_to_unit_int(coeffs, lo):
    """Map x in [lo, inf) to t in (0, 1] via x = lo + (1-t)/t, multiplying by t^n."""
    n = len(coeffs) - 1
    a, b = lo.numerator, lo.denominator
    # x = ((a-b)*t + b) / (b*t)
    # Horner from high to low: acc = acc * ((a-b)*t + b) + c_k * (b*t)^(n-k)
    p = a - b
    acc = [coeffs[n]]
    for k in range(n - 1, -1, -1):
        shift = n - k
        new_acc = [0] * (len(acc) + 1)
        for i, v in enumerate(acc):
            new_acc[i] += v * b
            new_acc[i + 1] += v * p
        new_acc[shift] += coeffs[k] * (b ** shift)
        acc = new_acc
    return acc


def bernstein_from_power_exact(c):
    """Compute scaled Bernstein coefficients n!/(i!(n-i)!) omitted? No, exact
    via u = t/(1-t): (1+u)^n * c(u/(1+u)) has coefficients B_i * C(n, i).
    All >= 0 with at least one > 0 iff Bernstein control net proves > 0 on (0,1).
    """
    n = len(c) - 1
    # Direct Horner with t = u/(1+u): acc = acc*u + c_k*(1+u)^(n-k)
    # Equivalent to binomial matrix; fast with DP using exact Python ints!
    # Keep track of a(u) = sum c_k u^k (1+u)^(n-k)
    acc = [c[n]]
    one_plus_u = [1, 1]
    pow_1u = [1]
    for k in range(n - 1, -1, -1):
        pow_1u = poly_mul(pow_1u, one_plus_u)
        # acc = acc * u + c[k] * pow_1u
        nxt = [0] * (len(acc) + 1)
        for i, v in enumerate(acc):
            nxt[i + 1] += v
        ck = c[k]
        if ck:
            for i, v in enumerate(pow_1u):
                nxt[i] += ck * v
        acc = nxt
    return acc


def split_half_int(c):
    """Split Q(t) on [0,1] into Q(u/2)*2^n and Q((1+u)/2)*2^n (exact ints)."""
    n = len(c) - 1
    left = [c[i] * (1 << (n - i)) for i in range(n + 1)]
    # Right: Q((1+u)/2) * 2^n -> Horner with (1+u) and *2 on c_k
    right = [c[n]]
    p2 = 1
    for k in range(n - 1, -1, -1):
        p2 <<= 1
        nxt = [0] * (len(right) + 1)
        for i, v in enumerate(right):
            nxt[i] += v
            nxt[i + 1] += v
        nxt[0] += c[k] * p2
        right = nxt
    return left, right


def prove_pos_unit(c, strict_endpoints=True, max_depth=24):
    """Prove integer poly c(t) >= 0 on [0,1] (and > 0 on (0,1)) via Vincent/Bernstein."""
    leaves = 0
    max_d = 0
    stack = [(c, 0)]
    while stack:
        q, d = stack.pop()
        if d > max_d:
            max_d = d
        # Quick endpoint rejection
        q0 = q[0]
        q1 = sum(q)
        if q0 < 0 or q1 < 0:
            return False, leaves, max_d
        if strict_endpoints and (q0 == 0 or q1 == 0):
            return False, leaves, max_d
        b = bernstein_from_power_exact(q)
        if all(x >= 0 for x in b) and any(x > 0 for x in b):
            leaves += 1
            continue
        if d >= max_depth:
            return False, leaves, max_d
        l, r = split_half_int(q)
        stack.append((r, d + 1))
        stack.append((l, d + 1))
    return True, leaves, max_d


def build_H_poly(p_ints):
    """Build H(y) for h(2*sqrt(y)) = H(y) / (1+y)^84 (integer coeffs).
    h(v) = int_0^inf e^-k k^4 p(k) sinc(kv) dk.
    For k^j term: (j+3)! * Im[(1+i*sqrt(y))^(j+4)] / (sqrt(y)*(1+y)^(j+4)).
    Here I_n(y) = sum_{m odd} C(n,m) (-1)^((m-1)/2) y^((m-1)/2).
    """
    deg = len(p_ints) - 1  # 80
    total_pow = deg + 4    # 84
    one_plus_y = [1, 1]
    pow_1y = {0: [1]}
    for e in range(1, total_pow + 1):
        pow_1y[e] = poly_mul(pow_1y[e - 1], one_plus_y)
    H = [0]
    for j, pj in enumerate(p_ints):
        if pj == 0:
            continue
        n = j + 4
        # I_n(y)
        I_n = [0] * ((n + 1) // 2)
        for m in range(1, n + 1, 2):
            idx = (m - 1) // 2
            sign = 1 if (idx % 2 == 0) else -1
            I_n[idx] = sign * math.comb(n, m)
        scale = pj * math.factorial(j + 3)
        term = [scale * x for x in I_n]
        term = poly_mul(term, pow_1y[total_pow - n])
        H = poly_add(H, term)
    return H


def g_value(shells, r, closed=True):
    """Evaluate sum lambda_j g_j(r) at exact Fraction r."""
    tot = F(0)
    for a, b, lo, u, L, lam in shells:
        val = F(0)
        if a <= r <= b:
            val += 1
        if 0 < r < DELTA:
            val -= 15
        elif DELTA <= r < lo:
            val -= F(5, 2)
        if u < r < C_SPLIT:
            val -= F(5, 2)
        elif C_SPLIT <= r < L:
            val -= 2
        tot += lam * val
    return tot


def eval_K_at_r(H_int, p_den, r, G_val):
    """Exact sign/value of K(y) = (1 - 128*y^3 + 4096*y^6*G)*(1+y)^84 - 4096*y^6*H(y)/p_den."""
    y = (r * r) / 4
    lhs = (1 - 128 * (y ** 3) + 4096 * (y ** 6) * G_val) * ((1 + y) ** 84)
    # Evaluate H(y)
    hy = F(0)
    for c in reversed(H_int):
        hy = hy * y + c
    rhs = 4096 * (y ** 6) * (hy / p_den)
    return lhs - rhs


def check_lemmas_and_shells(shells):
    mp.mp.dps = 60
    mp.iv.dps = 60
    iv = mp.iv
    pi = iv.pi

    def leg_P(n, t):
        if n == 0:
            return iv.mpf(1)
        if n == 1:
            return t
        if n == 2:
            return (iv.mpf(3) * t * t - 1) / 2
        if n == 3:
            return (iv.mpf(5) * t ** 3 - 3 * t) / 2

    def F_poly(t):
        return (125 * t + 13) * (5 * t + 4) ** 2

    def F_leg(t):
        return 1983 * leg_P(0, t) + 4395 * leg_P(1, t) + 3550 * leg_P(2, t) + 1250 * leg_P(3, t)

    # Exact identity check using exact Fraction coefficients
    assert F(1983) - F(3550, 2) == 208
    assert F(4395) - F(3750, 2) == 2520
    assert F(3 * 3550, 2) == 5325
    assert F(5 * 1250, 2) == 3125
    # Compare with expansion of (125t+13)(25t^2+40t+16)
    assert 13 * 16 == 208
    assert 125 * 16 + 13 * 40 == 2520
    assert 125 * 40 + 13 * 25 == 5325
    assert 125 * 25 == 3125
    assert F_poly(iv.mpf(1)) == 11178
    assert iv.cos(iv.mpf(96) * pi / 180) < iv.mpf(-13) / 125
    assert iv.cos(iv.mpf(57) * pi / 180) < iv.mpf("0.545")
    assert iv.cos(iv.mpf(63) * pi / 180) > 0
    assert F_poly(iv.mpf("0.545")) < 3670
    assert 1983 * 34 ** 2 == 2292348
    assert 106 * 11178 + 300 * 3670 == 2285868
    assert 2292348 > 2285868

    # Azimuth lemma: u, v in [cos63, cos57]; t in [cos63, cos57] (near) or [-1, cos96] (far)
    u_lo, u_hi = iv.cos(iv.mpf(63) * pi / 180), iv.cos(iv.mpf(57) * pi / 180)
    t_near_lo, t_near_hi = u_lo, u_hi
    t_far_hi = iv.cos(iv.mpf(96) * pi / 180)
    # tu - v < 0 for u, v in [u_lo, u_hi], t in [-1, u_hi]
    assert u_hi * u_hi - u_lo < 0
    # Extreme azimuth cos = (t - u*v) / sqrt((1-u^2)(1-v^2)), decreasing in u, v
    def az_cos(t, u, v):
        return (t - u * v) / iv.sqrt((1 - u * u) * (1 - v * v))
    c_nmin = az_cos(t_near_hi, u_lo, u_lo)
    c_nmax = az_cos(t_near_lo, u_hi, u_hi)
    c_fmin = az_cos(t_far_hi, u_lo, u_lo)
    assert c_nmin < iv.cos(iv.mpf(64) * pi / 180)
    assert c_nmax > iv.cos(iv.mpf(78) * pi / 180)
    assert c_fmin < iv.cos(iv.mpf(111) * pi / 180)
    # 5*64 = 320 < 360 < 6*64 = 384; 4*78 = 312 < 360; 3*111+64 = 397 > 360; 4*64+111 = 367 > 360
    assert 5 * 64 < 360 < 6 * 64 and 4 * 78 < 360 and 3 * 111 + 64 > 360 and 4 * 64 + 111 > 360
    near_az_min = float(mp.acos(float(c_nmin.mid)) * 180 / mp.pi)
    near_az_max = float(mp.acos(float(c_nmax.mid)) * 180 / mp.pi)
    far_az_min = float(mp.acos(float(c_fmin.mid)) * 180 / mp.pi)
    # 2(1 - cos 72) = (5 - sqrt(5))/2 < 1.382
    c72 = 2 * (1 - iv.cos(iv.mpf(72) * pi / 180))
    assert c72 < iv.mpf("1.382")

    # Check all 36 shell rows against the 11 inequalities
    c57 = 1 - iv.cos(iv.mpf(57) * pi / 180)
    c63 = 1 - iv.cos(iv.mpf(63) * pi / 180)
    c96 = 1 - iv.cos(iv.mpf(96) * pi / 180)
    d = iv.mpf(DELTA.numerator) / DELTA.denominator
    c = iv.mpf(C_SPLIT.numerator) / C_SPLIT.denominator
    for i, (a_f, b_f, lo_f, u_f, L_f, lam) in enumerate(shells):
        a = iv.mpf(a_f.numerator) / a_f.denominator
        b = iv.mpf(b_f.numerator) / b_f.denominator
        lo = iv.mpf(lo_f.numerator) / lo_f.denominator
        u = iv.mpf(u_f.numerator) / u_f.denominator
        L = iv.mpf(L_f.numerator) / L_f.denominator
        ok = (
            lam > 0
            and d < a < b
            and d < lo < u < c < L
            and a * a + d * d > b * b
            and lo * lo >= 2 * b * b * c57
            and u * u <= 2 * a * a * c63
            and L * L >= 2 * b * b * c96
            and 1 - (d / (2 * b)) ** 2 <= iv.mpf("0.81")
            and b * b - d * d / 4 + ((b * b - a * a) / d) ** 2 < d * d
            and c72 * (b * b - c * c / 4) + ((b * b - a * a) / c) ** 2 < d * d
            and b * (b - a) < b * b - a * a < d * d
        )
        if not ok:
            raise AssertionError(f"shell row {i} failed inequality")
    print(f"  Legendre & azimuth lemmas OK (near az in ({float(near_az_min):.3f}, {float(near_az_max):.3f}) deg, far az > {float(far_az_min):.3f} deg)")
    print(f"  All {len(shells)} shell rows satisfy all inequalities incl. 2(1-cos72)={float(c72.mid):.6f} < 1.382")


def main():
    t0 = time.time()
    d = json.load(open("problems/crystals/files/lj-neighbor-shell/data.json"))
    assert F(str(d["s"])) == 2
    p_fracs = [F(x) for x in d["p"]]
    p_ints, p_den = clear_denoms(p_fracs)
    shells = [(F(r[0]), F(r[1]), F(r[2]), F(r[3]), F(r[4]), F(r[5])) for r in d["shells"]]

    print("1. Exact spectral positivity p(k) > 0 on [0, inf)")
    # Split [0, 1] and [1, inf) via exact Mobius
    ok1, l1, d1 = prove_pos_unit(p_ints, strict_endpoints=True)
    p_inf = mobius_inf_to_unit_int(p_ints, F(1))
    ok2, l2, d2 = prove_pos_unit(p_inf, strict_endpoints=False)
    # Check p(inf) leading coeff > 0 and p(1) > 0
    assert p_ints[-1] > 0 and poly_eval(p_ints, 1) > 0
    print(f"  [0,1]: {ok1} (leaves={l1}, depth={d1}); [1,inf): {ok2} (leaves={l2}, depth={d2})")

    print("\n2. Exact bound value & slack")
    h0_over_2 = sum(pj * math.factorial(j + 4) for j, pj in enumerate(p_fracs)) / 2
    five_lam = 5 * sum(s[5] for s in shells)
    total = h0_over_2 + five_lam
    slack_rel = (BOUND_TARGET - total) / h0_over_2
    print(f"  h(0)/2        = {float(h0_over_2):.13f}")
    print(f"  5*sum(lambda) = {float(five_lam):.13f}")
    print(f"  total         = {float(total):.13f}")
    print(f"  total <= 9.115582910 (exact): {total <= BOUND_TARGET}")
    print(f"  rel slack on p: {float(slack_rel):.3e}")
    total_scaled = h0_over_2 * F(10000001, 10000000) + five_lam
    print(f"  scale_p (1+1e-7) total = {float(total_scaled):.13f} <= target? {total_scaled <= BOUND_TARGET}")

    print("\n3. Closed-form h(v) vs mpmath numerical quadrature (60 dps)")
    H_int = build_H_poly(p_ints)
    mp.mp.dps = 60
    p_mp = [mp.mpf(x.numerator) / x.denominator for x in p_fracs]
    for v_str in ("0.3", "0.4875", "0.7"):
        v = F(v_str)
        y = v * v
        hy = sum(F(c) * (y ** i) for i, c in enumerate(H_int)) / p_den
        h_closed = hy / ((1 + y) ** 84)
        vm = mp.mpf(v_str)
        def integrand(k):
            pk = mp.mpf(0)
            for c in reversed(p_mp):
                pk = pk * k + c
            return mp.exp(-k) * (k ** 4) * pk * mp.sin(k * vm) / (k * vm)
        h_quad = mp.quad(integrand, [0, mp.inf])
        diff = abs(mp.mpf(h_closed.numerator) / h_closed.denominator - h_quad)
        print(f"  v={v_str}: closed={float(h_closed):.15f}, quad={float(h_quad):.15f}, |diff|={float(diff):.2e}")

    print("\n4. Exact spatial condition K(y) >= 0 on all pieces of r > 0")
    bps = {DELTA, C_SPLIT}
    for a, b, lo, u, L, lam in shells:
        bps.update([a, b, lo, u, L])
    r_list = sorted(bps)
    print(f"  shells={len(shells)}, breakpoints={len(r_list)}, pieces={len(r_list) + 1}")
    # Build base polynomials (independent of G):
    # K(y) = (1 - 128 y^3)(1+y)^84 - 4096 y^6 H(y)/p_den + G * 4096 y^6 (1+y)^84
    one_plus_y_84 = poly_pow([1, 1], 84)
    # base_p = p_den * (1 - 128 y^3) * (1+y)^84 - 4096 y^6 H_int
    t1 = poly_mul([1, 0, 0, -128], one_plus_y_84)
    t1 = [p_den * x for x in t1]
    t2 = [0] * 6 + [4096 * x for x in H_int]
    base_int = poly_add(t1, [-x for x in t2])
    gcoef_int = [0] * 6 + [4096 * p_den * x for x in one_plus_y_84]

    # Check breakpoints: G(bp) >= min(G_left, G_right)
    G_vals = []
    intervals = []
    # (0, r_list[0])
    intervals.append((F(0), r_list[0]))
    for i in range(len(r_list) - 1):
        intervals.append((r_list[i], r_list[i + 1]))
    intervals.append((r_list[-1], None))
    for lo_r, hi_r in intervals:
        mid_r = (lo_r + hi_r) / 2 if hi_r is not None else lo_r + 1
        G_vals.append(g_value(shells, mid_r))
    for i, bp in enumerate(r_list):
        g_bp = g_value(shells, bp)
        assert g_bp >= min(G_vals[i], G_vals[i + 1]), f"breakpoint {bp} violation"
    print("  All breakpoints satisfy G(bp) >= min(G_left, G_right)")

    # Prove K >= 0 on every piece (cleared by G denom)
    total_leaves = 0
    max_depth = 0
    all_ok = True
    for idx, ((lo_r, hi_r), Gv) in enumerate(zip(intervals, G_vals)):
        gn, gd = Gv.numerator, Gv.denominator
        K_int = poly_add([gd * x for x in base_int], [gn * x for x in gcoef_int])
        y_lo = (lo_r * lo_r) / 4
        if hi_r is not None:
            y_hi = (hi_r * hi_r) / 4
            Q = mobius_to_unit_pos_int(K_int, y_lo, y_hi)
            ok, lf, dp = prove_pos_unit(Q, strict_endpoints=(lo_r > 0))
        else:
            Q = mobius_inf_to_unit_int(K_int, y_lo)
            ok, lf, dp = prove_pos_unit(Q, strict_endpoints=False)
        total_leaves += lf
        max_depth = max(max_depth, dp)
        if not ok:
            all_ok = False
            print(f"  FAIL piece {idx}: r in [{lo_r}, {hi_r}]")
            break
    print(f"  space condition all r>0: {all_ok} (leaves={total_leaves}, max_depth={max_depth})")

    print("\n5. Exact rational counterexamples (negative controls)")
    cases = [
        ("shrink_w", [(a, b, lo, u, L, lam * F(999, 1000)) for a, b, lo, u, L, lam in shells], F(31167, 32000)),
        ("no_shells", [], F(98011, 100000)),
        ("drop_one", sorted(shells, key=lambda s: s[5])[:-1], F(19063999, 20000000)),
    ]
    for name, sh, r_test in cases:
        gv = g_value(sh, r_test)
        kv = eval_K_at_r(H_int, p_den, r_test, gv)
        print(f"  {name:10s} at r={r_test}: G={float(gv):.7f}, K(y)={float(kv):.3e} (<0? {kv < 0})")

    print("\n6. Legendre, azimuth, and 36 shell inequalities (mpmath.iv)")
    check_lemmas_and_shells(shells)

    print(f"\nElapsed: {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
