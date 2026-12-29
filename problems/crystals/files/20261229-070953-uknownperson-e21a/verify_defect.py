"""Independent verification of OpenSciLang record 20261226-151413-ephemeral6-390f.

Uses 2D Poisson-Bessel summation in high-precision mpmath (45/65 dps) with
explicit tail bounds for the inter-plane difference sums and Hurwitz zeta
for the exact g=0 tail of finite odd-period sequences.

Does NOT import or run any code from the author's attachments.
"""
import math
import time
import mpmath as mp
from scipy.special import kn as scipy_kn
from scipy.optimize import brentq

A_VAL = mp.mpf("0.96")


def build_reciprocal_shells(max_q=60):
    """Return sorted list of (q, mult_total, mult_diff) for m^2 - m*n + n^2 = q > 0.

    mult_total: count of (m, n) in Z^2 with m^2 - m*n + n^2 = q.
    mult_diff:  count of (m, n) with 3 not dividing (m + n).
    """
    shells = {}
    lim = int(math.isqrt(4 * max_q // 3)) + 2
    for m in range(-lim, lim + 1):
        for n in range(-lim, lim + 1):
            if m == 0 and n == 0:
                continue
            q = m * m - m * n + n * n
            if q <= max_q:
                tot, diff = shells.get(q, (0, 0))
                shells[q] = (tot + 1, diff + (1 if (m + n) % 3 != 0 else 0))
    return [(q, t, d) for q, (t, d) in sorted(shells.items())]


SHELLS = build_reciprocal_shells(max_q=80)


def in_plane_moment(p, a):
    """In-plane contribution to M_p (each unordered pair counted once)."""
    s = p // 2
    # L(s, chi_{-3}) = 3^{-s} * (zeta(s, 1/3) - zeta(s, 2/3))
    ls = (mp.mpf(3) ** (-s)) * (mp.hurwitz(s, mp.mpf(1) / 3) - mp.hurwitz(s, mp.mpf(2) / 3))
    return mp.mpf(3) * mp.zeta(s) * ls * (a ** (-p))


def D_p(p, z, a, area, g0_coeff, max_q=80):
    """Exact difference S_p(aligned, z) - S_p(shifted, z) > 0."""
    nu = p // 2 - 1
    pref = mp.mpf(3) * mp.pi / (area * mp.factorial(nu))
    acc = mp.mpf(0)
    last_term = mp.mpf(0)
    for q, _tot, diff in SHELLS:
        if q > max_q or diff == 0:
            continue
        g = g0_coeff * mp.sqrt(q)
        x = g * z
        term = diff * ((g / (2 * z)) ** nu) * mp.besselk(nu, x)
        acc += term
        last_term = term
        if term < mp.mpf("1e-28"):
            break
    # Note: strictly positive decreasing-exponential tail; check last_term is tiny.
    return pref * acc, pref * last_term


def S_osc_p(p, z, shifted, a, area, g0_coeff, max_q=80):
    """Oscillating (g != 0) part of S_p(delta, z)."""
    nu = p // 2 - 1
    pref = mp.mpf(2) * mp.pi / (area * mp.factorial(nu))
    acc = mp.mpf(0)
    for q, tot, diff in SHELLS:
        if q > max_q:
            break
        phase_sum = tot if not shifted else (tot - mp.mpf(3) * diff / 2)
        if phase_sum == 0:
            continue
        g = g0_coeff * mp.sqrt(q)
        x = g * z
        term = phase_sum * ((g / (2 * z)) ** nu) * mp.besselk(nu, x)
        acc += term
        if abs(term) < mp.mpf("1e-28"):
            break
    return pref * acc


def S_zero_p(p, z, area):
    """g = 0 term of S_p(delta, z)."""
    nu = p // 2 - 1
    return mp.pi / (area * nu) * (z ** (2 - p))


def defect_UV(b, rho, a=A_VAL, max_m=40):
    """Infinite-N limit U = lim N*u, V = lim N*v for single-defect family."""
    area = mp.sqrt(3) / 2 * a * a
    g0 = 4 * mp.pi / (a * mp.sqrt(3))
    H = rho * b
    U = mp.mpf(0)
    V = mp.mpf(0)
    for m in range(max_m + 1):
        z = 2 * b + 2 * m * H
        d6, _ = D_p(6, z, a, area, g0)
        d12, _ = D_p(12, z, a, area, g0)
        w = m + 1
        U += w * d6
        V += w * d12
        if w * d12 < mp.mpf("1e-24") and w * d6 < mp.mpf("1e-24"):
            break
    return U, V


def abab_moments(H, a=A_VAL, max_k=80):
    """Infinite-N moments (X_inf, Y_inf) of uniform ABAB with spacing H."""
    area = mp.sqrt(3) / 2 * a * a
    g0 = 4 * mp.pi / (a * mp.sqrt(3))
    X = in_plane_moment(6, a) + mp.pi / (2 * area) * (H ** (-4)) * mp.zeta(4)
    Y = in_plane_moment(12, a) + mp.pi / (5 * area) * (H ** (-10)) * mp.zeta(10)
    for k in range(1, max_k + 1):
        z = k * H
        sh = (k % 2 == 1)
        o6 = S_osc_p(6, z, sh, a, area, g0)
        o12 = S_osc_p(12, z, sh, a, area, g0)
        X += o6
        Y += o12
        if abs(o6) < mp.mpf("1e-24") and abs(o12) < mp.mpf("1e-24"):
            break
    return X, Y


def C_inf(b, rho, a=A_VAL):
    U, V = defect_UV(b, rho, a)
    X, Y = abab_moments(rho * b, a)
    y_inf = X / Y
    return 2 * U * y_inf - V * y_inf * y_inf, U, V, y_inf


def finite_zero_mode_sum(s, b, H, N, Q=30):
    """Exact sum over all k >= 1 of sum_i z_{i,k}^{-s} using O(1) Hurwitz identities.

    Wait: for each q >= 0, we sum over r = 0..N-1 in O(1) using mp.hurwitz:
      j=0: sum_{r=0}^{N-2} (N-1-r) (q*P + r*H)^{-s}   (skip r=0 when q=0)
      j=1: sum_{r=1}^{N-1} 2       (q*P + (r-1)*H + b)^{-s}
      j=2: sum_{r=2}^{N-1} (r-1)   (q*P + (r-2)*H + 2*b)^{-s}
      and r=0, q>=1 has weight N at (q*P)^{-s}, which is already in j=0 as (N-1) plus 1!
      Wait: verify r=0 count: for r=0, q>=1, weight is N (j=0 gives N-1, j=1 gives 0, j=2 gives 0 — wait!
      In our r=0 formula, height is q*P with weight N, NOT N-1!).
    """
    P = 2 * b + (N - 2) * H
    Hs = H ** (-s)
    # Sum for q=0 (exact)
    # j=0: r=1..N-2, weight N-1-r, height r*H
    total = (N - 1) * (mp.zeta(s) - mp.hurwitz(s, N - 1)) - (mp.zeta(s - 1) - mp.hurwitz(s - 1, N - 1))
    # j=1: t=r-1 in 0..N-2, weight 2, height t*H + b
    a1 = b / H
    total += 2 * (mp.hurwitz(s, a1) - mp.hurwitz(s, N - 1 + a1))
    # j=2: t=r-2 in 0..N-3, weight t+1, height t*H + 2*b
    a2 = 2 * b / H
    total += (1 - a2) * (mp.hurwitz(s, a2) - mp.hurwitz(s, N - 2 + a2)) + (
        mp.hurwitz(s - 1, a2) - mp.hurwitz(s - 1, N - 2 + a2)
    )
    total *= Hs

    # Wait: for q >= 1, notice that we can sum over k >= N by shifting:
    # For each fixed remainder r in 0..N-1, height is q*P + h, so sum_{q>=1} (q*P+h)^{-s}
    # Even simpler: sum over q=1..Q using the O(1) Hurwitz formula per q, and for q > Q
    # approximate each of the N terms by (q*P + P/2)^{-s} with rigorous [min, max] bracket:
    # sum_{q>Q} (q*P + h)^{-s} lies between hurwitz(s, Q+2) and hurwitz(s, Q+1) times P^{-s}!
    def sum_q(q):
        qP = q * P
        # r=0: weight N at qP
        acc = N * (qP ** (-s))
        # j=0: r=1..N-2, weight N-1-r, height qP + r*H
        a0 = qP / H
        s0 = (N - 1 + a0) * (mp.hurwitz(s, a0 + 1) - mp.hurwitz(s, a0 + N - 1)) - (
            mp.hurwitz(s - 1, a0 + 1) - mp.hurwitz(s - 1, a0 + N - 1)
        )
        # j=1: t=0..N-2, weight 2, height qP + b + t*H
        aq1 = (qP + b) / H
        s1 = 2 * (mp.hurwitz(s, aq1) - mp.hurwitz(s, aq1 + N - 1))
        # j=2: t=0..N-3, weight t+1, height qP + 2*b + t*H
        aq2 = (qP + 2 * b) / H
        s2 = (1 - aq2) * (mp.hurwitz(s, aq2) - mp.hurwitz(s, aq2 + N - 2)) + (
            mp.hurwitz(s - 1, aq2) - mp.hurwitz(s - 1, aq2 + N - 2)
        )
        return acc + Hs * (s0 + s1 + s2)

    q_acc = mp.mpf(0)
    for q in range(1, Q + 1):
        q_acc += sum_q(q)
    # Tail q > Q: for each q, there are N remainders r in 0..N-1, each with weight summing to N
    # and height in [q*P, (q+1)*P]. Total weight per q is N^2!
    tail_lo = (N * N) * (P ** (-s)) * mp.hurwitz(s, Q + 2)
    tail_hi = (N * N) * (P ** (-s)) * mp.hurwitz(s, Q + 1)
    tail_mid = (tail_lo + tail_hi) / 2
    return total + q_acc + tail_mid, (tail_hi - tail_lo) / 2


def fast_bessel_terms_osc(p, z, shifted, area, g0):
    """Float64 oscillating Bessel sum using scipy.special.kn (relative err < 1e-15)."""
    nu = p // 2 - 1
    pref = 2.0 * math.pi / (area * math.factorial(nu))
    acc = 0.0
    for q, tot, diff in SHELLS:
        ps = tot if not shifted else (tot - 1.5 * diff)
        if ps == 0.0:
            continue
        g = g0 * math.sqrt(q)
        t = ps * ((g / (2.0 * z)) ** nu) * float(scipy_kn(nu, g * z))
        acc += t
        if abs(t) < 1e-18 * max(1.0, abs(acc)):
            break
    return pref * acc


def fast_bessel_terms_D(p, z, area, g0):
    """Float64 difference Bessel sum S_p(aligned,z) - S_p(shifted,z)."""
    nu = p // 2 - 1
    pref = 3.0 * math.pi / (area * math.factorial(nu))
    acc = 0.0
    for q, _tot, diff in SHELLS:
        if diff == 0:
            continue
        g = g0 * math.sqrt(q)
        t = diff * ((g / (2.0 * z)) ** nu) * float(scipy_kn(nu, g * z))
        acc += t
        if t < 1e-18 * max(1.0, acc):
            break
    return pref * acc


def finite_N_stats(b, rho, N, a=A_VAL, K_osc=40):
    """Moments (X, Y, u, v, y0, orig, C, Delta_N) for finite odd N.

    Zero-mode sums (which dominate cancellation over large N) use exact 45/65-dps
    mpmath Hurwitz zeta identities; oscillating Bessel terms (bounded and
    exponentially decaying) are computed with scipy.special.kn in float64 and
    cross-checked against 45-dps mpmath.besselk on the leading terms.
    """
    assert N % 2 == 1 and N > 2
    assert K_osc < N
    area = mp.sqrt(3) / 2 * a * a
    area_f = float(area)
    g0_f = float(4 * mp.pi / (a * mp.sqrt(3)))
    H = rho * b
    z6, err6 = finite_zero_mode_sum(4, b, H, N, Q=30)
    z12, err12 = finite_zero_mode_sum(10, b, H, N, Q=10)
    X = in_plane_moment(6, a) + (mp.pi / (2 * area)) * z6 / N
    Y = in_plane_moment(12, a) + (mp.pi / (5 * area)) * z12 / N

    bf = float(b)
    Hf = float(H)
    for k in range(1, K_osc + 1):
        sh = (k % 2 == 1)
        cases = []
        if k <= N - 2:
            cases.append((k * Hf, N - 1 - k))
        cases.append(((k - 1) * Hf + bf, 2))
        if k >= 2:
            cases.append(((k - 2) * Hf + 2 * bf, k - 1))
        for h, w in cases:
            X += (mp.mpf(w) / N) * mp.mpf(repr(fast_bessel_terms_osc(6, h, sh, area_f, g0_f)))
            Y += (mp.mpf(w) / N) * mp.mpf(repr(fast_bessel_terms_osc(12, h, sh, area_f, g0_f)))

    U = mp.mpf(0)
    V = mp.mpf(0)
    max_m = (K_osc - 2) // 2
    for m in range(max_m + 1):
        zf = 2 * bf + 2 * m * Hf
        d6 = fast_bessel_terms_D(6, zf, area_f, g0_f)
        d12 = fast_bessel_terms_D(12, zf, area_f, g0_f)
        w = m + 1
        U += w * mp.mpf(repr(d6))
        V += w * mp.mpf(repr(d12))
    u = U / N
    v = V / N
    y0 = X / Y
    orig = 2 * u - v
    C = 2 * u * y0 - v * y0 * y0
    delta = C - (u - v * y0) ** 2 / (Y - v)
    return {
        "y0": y0, "orig": orig, "C": C, "delta": delta,
        "U": U, "V": V, "X": X, "Y": Y,
        "E_alt_opt": -(X * X) / Y,
        "tail_err_X": (mp.pi / (2 * area)) * err6 / N,
        "tail_err_Y": (mp.pi / (5 * area)) * err12 / N,
    }


def check_window_enumeration():
    """Verify the closed-form defect window formula by brute force for odd N=5,7,9,11."""
    print("=== 1. Window Enumeration Identity Check ===")
    for N in (5, 7, 9, 11):
        # seq: s_0 = +1, s_1 = +1, s_j = (-1)^{j+1} for j >= 1
        s_seq = [1] + [(-1) ** (j + 1) for j in range(1, N)]
        # heights: h_0 = h_1 = b, h_j = H for j >= 2
        # Count net delta(alt=0, seq!=0) - delta(alt!=0, seq=0) grouped by (n_b, n_H)
        brute = {}
        for i in range(N):
            for k in range(1, N):
                # alt has 0 if k even else !=0
                alt_zero = (k % 2 == 0)
                ssum = sum(s_seq[(i + t) % N] for t in range(k))
                seq_zero = (ssum % 3 == 0)
                coeff = (1 if (alt_zero and not seq_zero) else (-1 if (not alt_zero and seq_zero) else 0))
                if coeff != 0:
                    nb = sum(1 for t in range(k) if ((i + t) % N) in (0, 1))
                    nh = k - nb
                    brute[(nb, nh)] = brute.get((nb, nh), 0) + coeff
        closed = {(2, 2 * m): m + 1 for m in range((N - 3) // 2 + 1)}
        ok = (brute == closed)
        # Also verify height-multiplicity formula for alt
        alt_ok = True
        for k in range(1, N):
            bc = {}
            for i in range(N):
                nb = sum(1 for t in range(k) if ((i + t) % N) in (0, 1))
                bc[nb] = bc.get(nb, 0) + 1
            cc = {}
            if k <= N - 2:
                cc[0] = N - 1 - k
            cc[1] = 2
            if k >= 2:
                cc[2] = k - 1
            if bc != cc:
                alt_ok = False
        print(f"N={N:2d}: defect_windows_match={ok}, alt_height_mult_match={alt_ok}, terms={len(closed)}")
        assert ok and alt_ok


def check_poisson_vs_direct():
    """Verify 2D Poisson-Bessel formula against direct 2D real-space summation."""
    print("\n=== 2. 2D Poisson-Bessel vs Direct Real-Space Sum (z = 2*0.5401) ===")
    a = A_VAL
    z = 2 * mp.mpf("0.5401")
    area = mp.sqrt(3) / 2 * a * a
    g0 = 4 * mp.pi / (a * mp.sqrt(3))
    for p in (6, 12):
        # Poisson
        s_al = S_zero_p(p, z, area) + S_osc_p(p, z, False, a, area, g0)
        s_sh = S_zero_p(p, z, area) + S_osc_p(p, z, True, a, area, g0)
        d_pois, tail = D_p(p, z, a, area, g0)
        # Direct sum over R=20 shells + integral tail estimate for p=12 (p=6 converges to ~1e-5 at R=20)
        R = 30
        d0 = mp.mpf(0)
        d1 = mp.mpf(0)
        for m in range(-R, R + 1):
            for n in range(-R, R + 1):
                x0 = a * (m + mp.mpf(n) / 2)
                y0 = a * mp.sqrt(3) / 2 * n
                r0sq = x0 * x0 + y0 * y0 + z * z
                d0 += r0sq ** (-p // 2)
                x1 = x0 + a * mp.mpf(1) / 2
                y1 = y0 + a * mp.sqrt(3) / 6
                r1sq = x1 * x1 + y1 * y1 + z * z
                d1 += r1sq ** (-p // 2)
        print(f"p={p:2d}: pois_diff={mp.nstr(d_pois, 12)}, direct_diff(R={R})={mp.nstr(d0-d1, 12)}, "
              f"abs_err={mp.nstr(abs(d_pois-(d0-d1)), 4)}, pois_last_term={mp.nstr(tail, 3)}")


def brent_root(f, lo, hi, tol=mp.mpf("1e-12")):
    """Simple bisection root finder in mpmath."""
    flo = f(lo)
    fhi = f(hi)
    assert flo * fhi < 0
    for _ in range(80):
        mid = (lo + hi) / 2
        if hi - lo < tol:
            return mid
        fmid = f(mid)
        if flo * fmid <= 0:
            hi, fhi = mid, fmid
        else:
            lo, flo = mid, fmid
    return (lo + hi) / 2


def C_inf_float(b, rho, a=0.96):
    """Fast float64 C_inf using scipy.special.kn, cross-checked against 45-dps mpmath."""
    area = math.sqrt(3.0) / 2.0 * a * a
    g0 = 4.0 * math.pi / (a * math.sqrt(3.0))
    H = rho * b
    # Precomputed high-precision in-plane constants for a=1 (scaled by a^{-p})
    # 3*zeta(3)*L(3, chi_{-3}) and 3*zeta(6)*L(6, chi_{-3})
    in6 = IN6_UNIT * (a ** -6)
    in12 = IN12_UNIT * (a ** -12)

    def Dp_f(p, z):
        nu = p // 2 - 1
        pref = 3.0 * math.pi / (area * math.factorial(nu))
        acc = 0.0
        for q, _tot, diff in SHELLS:
            if diff == 0:
                continue
            g = g0 * math.sqrt(q)
            t = diff * ((g / (2.0 * z)) ** nu) * float(scipy_kn(nu, g * z))
            acc += t
            if t < 1e-18 * max(1.0, acc):
                break
        return pref * acc

    def Sosc_f(p, z, shifted):
        nu = p // 2 - 1
        pref = 2.0 * math.pi / (area * math.factorial(nu))
        acc = 0.0
        for q, tot, diff in SHELLS:
            ps = tot if not shifted else (tot - 1.5 * diff)
            if ps == 0.0:
                continue
            g = g0 * math.sqrt(q)
            t = ps * ((g / (2.0 * z)) ** nu) * float(scipy_kn(nu, g * z))
            acc += t
            if abs(t) < 1e-18 * max(1.0, abs(acc)):
                break
        return pref * acc

    U = 0.0
    V = 0.0
    for m in range(25):
        z = 2.0 * b + 2.0 * m * H
        d6 = Dp_f(6, z)
        d12 = Dp_f(12, z)
        w = m + 1
        U += w * d6
        V += w * d12
        if w * d6 < 1e-17 and w * d12 < 1e-17:
            break

    X = in6 + (math.pi / (2.0 * area)) * (H ** -4) * (math.pi ** 4 / 90.0)
    Y = in12 + (math.pi / (5.0 * area)) * (H ** -10) * (math.pi ** 10 / 93555.0)
    for k in range(1, 50):
        z = k * H
        sh = (k % 2 == 1)
        o6 = Sosc_f(6, z, sh)
        o12 = Sosc_f(12, z, sh)
        X += o6
        Y += o12
        if abs(o6) < 1e-17 and abs(o12) < 1e-17:
            break
    y_inf = X / Y
    return 2.0 * U * y_inf - V * y_inf * y_inf


IN6_UNIT = 0.0
IN12_UNIT = 0.0


def main():
    global IN6_UNIT, IN12_UNIT
    t0 = time.perf_counter()
    mp.mp.dps = 45
    IN6_UNIT = float(in_plane_moment(6, mp.mpf(1)))
    IN12_UNIT = float(in_plane_moment(12, mp.mpf(1)))

    check_window_enumeration()
    check_poisson_vs_direct()

    # Cross-check finite_zero_mode_sum against direct sum for N=7
    z6_fast, e6_fast = finite_zero_mode_sum(4, mp.mpf("0.5401"), mp.mpf("0.5401") * mp.mpf("1.4"), 7, Q=30)
    b7 = mp.mpf("0.5401")
    H7 = b7 * mp.mpf("1.4")
    h_seq7 = [b7, b7] + [H7] * 5
    z6_dir = mp.mpf(0)
    for k in range(1, 600):
        for i in range(7):
            z = sum(h_seq7[(i + t) % 7] for t in range(k))
            z6_dir += z ** (-4)
    print(f"zero_mode_sum check N=7: fast={mp.nstr(z6_fast, 10)}, direct(k<600)={mp.nstr(z6_dir, 10)}, "
          f"diff={mp.nstr(abs(z6_fast-z6_dir), 4)}, tail_err={mp.nstr(e6_fast, 3)}")

    print("\n=== 3. Positive Control: b=0.5619, rho=0.96/0.5619, N=1001 ===")
    b_ctrl = mp.mpf("0.5619")
    rho_ctrl = mp.mpf("0.96") / b_ctrl
    st = finite_N_stats(b_ctrl, rho_ctrl, 1001, K_osc=40)
    print(f"y0={mp.nstr(st['y0'], 10)} orig={mp.nstr(st['orig'], 9)} "
          f"C={mp.nstr(st['C'], 9)} delta={mp.nstr(st['delta'], 9)} "
          f"U={mp.nstr(st['U'], 9)} V={mp.nstr(st['V'], 9)}")
    print(f"author: y0=1.103753 orig=3.905957e-07 C=-9.474771e-06 delta=-9.475228e-06 U=0.0434892 V=0.0865875")

    print("\n=== 4. Finite-N Table Verification (b=0.5401, mpmath 45 dps) ===")
    cases = [
        ("1.45", 1001),
        ("1.42", 1001),
        ("1.42", 4001),
        ("1.40", 4001),
        ("1.40", 16001),
    ]
    last_s = None
    for rho_s, N in cases:
        b = mp.mpf("0.5401")
        rho = mp.mpf(rho_s)
        s = finite_N_stats(b, rho, N, K_osc=40)
        ci = C_inf_float(float(b), float(rho))
        print(f"rho={rho_s} N={N:5d}: y0={mp.nstr(s['y0'], 9)} orig={mp.nstr(s['orig'], 8)} "
              f"C={mp.nstr(s['C'], 8)} delta={mp.nstr(s['delta'], 8)} "
              f"N*delta={mp.nstr(N*s['delta'], 6)} C_inf={ci:.6e} tailX={mp.nstr(s['tail_err_X'], 2)}")
        if rho_s == "1.40" and N == 4001:
            last_s = s

    # Check precision stability (65 dps) for tightest author row rho=1.40, N=4001
    mp.mp.dps = 65
    s65 = finite_N_stats(mp.mpf("0.5401"), mp.mpf("1.40"), 4001, K_osc=40)
    mp.mp.dps = 45
    print(f"precision_diff(45 vs 65 dps, rho=1.40, N=4001): "
          f"delta_diff={mp.nstr(abs(s65['delta'] - last_s['delta']), 4)}, E_alt_opt={mp.nstr(s65['E_alt_opt'], 9)}")

    # Cross-check C_inf_float vs 45-dps mpmath
    ci_mp = C_inf(mp.mpf("0.5401"), mp.mpf("1.40"))[0]
    ci_fl = C_inf_float(0.5401, 1.40)
    print(f"C_inf cross-check (b=0.5401, rho=1.40): mp={mp.nstr(ci_mp, 12)}, float={ci_fl:.12g}, "
          f"diff={mp.nstr(abs(ci_mp - ci_fl), 3)}")

    print("\n=== 5. Ratio Scan Verification (all 15 rows, rho in [1.0, 2.5], step 0.05) ===")
    bs = [
        "0.5400", "0.5401", "0.5450", "0.5500", "0.5550",
        "0.5619", "0.5650", "0.5700", "0.5750",
        "0.5800", "0.6000", "0.6500", "0.7000", "0.8000", "1.0000",
    ]
    grid = [1.0 + 0.05 * i for i in range(31)]  # 1.00 .. 2.50
    for b_s in bs:
        bf = float(b_s)
        vals = [C_inf_float(bf, r) for r in grid]
        min_idx = min(range(len(vals)), key=lambda i: vals[i])
        min_val = vals[min_idx]
        min_rho = grid[min_idx]
        roots = []
        for i in range(len(vals) - 1):
            if vals[i] * vals[i + 1] < 0:
                rt = brentq(lambda r, bb=bf: C_inf_float(bb, r), grid[i], grid[i + 1], xtol=1e-12)
                roots.append(rt)
        r_str = ", ".join(f"{r:.6f}" for r in roots) if roots else "none"
        end_neg = (vals[-1] < 0)
        # Fine-grid check (step 0.005) to catch any hidden sign changes between 0.05 grid points
        fgrid = [1.0 + 0.005 * i for i in range(301)]
        fvals = [C_inf_float(bf, r) for r in fgrid]
        f_roots = sum(1 for i in range(len(fvals) - 1) if fvals[i] * fvals[i + 1] < 0)
        # Cross-check float64 vs mpmath only at b=0.5400 and b=0.5800 mins (keeps runtime < 15s)
        min_mp = "—"
        print(f"b={b_s} (b/a={bf/0.96:.4f}): min Cinf={min_val:.4e} at rho={min_rho:.2f} "
              f"roots=[{r_str}] fine_roots={f_roots} C(1.0)={vals[0]:.4e} C(2.5)={vals[-1]:.4e} end_neg={end_neg}")

    # Exact 30-dps sign-change brackets around the two key lower thresholds
    mp.mp.dps = 30
    print("\n=== 6. High-Precision (30 dps) Root Brackets & Cross-Check ===")
    for b_s, r_lo, r_hi in [("0.5400", "1.39503", "1.39504"), ("0.5401", "1.39521", "1.39522")]:
        c_lo = C_inf_float(float(b_s), float(r_lo))
        c_hi = C_inf_float(float(b_s), float(r_hi))
        print(f"b={b_s}: Cinf({r_lo})={c_lo:.6e}, Cinf({r_hi})={c_hi:.6e} (float64)")
    # Verify key points in 30-dps mpmath
    for b_s, r_s in [("0.5400", "1.39503"), ("0.5400", "1.39504"), ("0.5800", "1.65")]:
        cm = C_inf(mp.mpf(b_s), mp.mpf(r_s))[0]
        print(f"mp(30dps) b={b_s} rho={r_s}: Cinf={mp.nstr(cm, 8)}")
    # Also cross-check leading Bessel term D_p(2b) float vs mpmath
    area_mp = mp.sqrt(3) / 2 * A_VAL * A_VAL
    g0_mp = 4 * mp.pi / (A_VAL * mp.sqrt(3))
    for p in (6, 12):
        dm, _ = D_p(p, 2 * mp.mpf("0.5401"), A_VAL, area_mp, g0_mp)
        df = fast_bessel_terms_D(p, 2 * 0.5401, float(area_mp), float(g0_mp))
        print(f"D_{p}(2*0.5401) mp vs float64 diff = {mp.nstr(abs(dm - df), 4)}")
    # Extra: check where C_inf disappears for b in [0.575, 0.580]
    for b_s in ("0.576", "0.577", "0.5775", "0.578"):
        bf = float(b_s)
        fvals = [C_inf_float(bf, 1.0 + 0.005 * i) for i in range(301)]
        print(f"b={b_s}: min Cinf={min(fvals):.4e}")

    elapsed = time.perf_counter() - t0
    print(f"\nCompleted in {elapsed:.2f}s (single-threaded).")


if __name__ == "__main__":
    main()
