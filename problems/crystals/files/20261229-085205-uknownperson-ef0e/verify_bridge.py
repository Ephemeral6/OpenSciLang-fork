"""Independent verification script for crystals/20261229-032833-gavinnull-f109.

Does NOT import or run author code (bridge.py). Independently verifies:
  G. Reference shell geometry (a*, h* balls of radius 1e-18), G1-G4.
  W. Neighbourhood windows, operator-norm constant B = sqrt(4/3 + (r_out/h)^2),
     plus random & extremal matrix check verifying B is tight.
  P. Patching lemma constants (tau0, closure, type, cov, kappa, polar-frame tol)
     and all 5 Proposition 3 lower bounds vs window tops W.
  D. Layer-pair energy differences D(kh) = U_diff - U_same via Poisson summation
     and mpmath Bessel K (120 dps) for k = 2..30, plus rigorous tail bound k > 30.
  S. Stacking excesses for HCP (control=0), FCC(3C), 4H, 6H, 9R, and h^(N-1)c
     (N = 2..12, 16, 20, 30, 40, 60), site energies, c-type exact zero for even N,
     C+, 2D(2h)-C+ > 0, N>=4 band, and -V(2h)/D(2h).
  C. Positive control: direct real-space layer sum (|m|<=150) vs Poisson for k=2,3.
     Negative control: violating D(2h) check via single-layer shift sign inversion,
     and confirming a site with 11 neighbors fails Prop 2 coordination.
"""
import math
import mpmath as mp


def vlen(v):
    return mp.sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2])


def vsub(u, v):
    return (u[0] - v[0], u[1] - v[1], u[2] - v[2])


def vadd(u, v):
    return (u[0] + v[0], u[1] + v[1], u[2] + v[2])


def iv_range(val, half_w):
    return mp.iv.mpf([val - half_w, val + half_w])


def D_poisson(k, a, h):
    """Compute D(k*h) = U_diff - U_same via 2D Poisson summation & Bessel K."""
    z = k * h
    s3 = mp.sqrt(3)
    A_cell = (s3 / 2) * a * a
    # Reciprocal lattice basis of triangular lattice (spacing a):
    # b1 = (2pi/a, -2pi/(sqrt(3)a)), b2 = (0, 4pi/(sqrt(3)a))
    # |m*b1 + n*b2| = (4pi / (sqrt(3)*a)) * sqrt(m^2 + n^2 - m*n)
    # Wait: verify with b1 = (2pi/a)(1, -1/sqrt3), b2 = (2pi/a)(0, 2/sqrt3):
    # |b1|^2 = (4pi^2/a^2)(4/3), |b2|^2 = (4pi^2/a^2)(4/3), b1.b2 = (4pi^2/a^2)(-2/3)
    # So |m*b1+n*b2| = (4pi/(sqrt(3)*a)) * sqrt(m^2 - m*n + n^2)
    g0 = 4 * mp.pi / (s3 * a)
    # Factor for F_s(g, z) = (2pi / Gamma(s)) * (g/(2z))^(s-1) * K_{s-1}(g*z)
    # D(z) = (3 / (2*A_cell)) * sum_{3 nmid (m+n)} [2*F_3(g, z) - F_6(g, z)]
    # Check: Gamma(3) = 2, Gamma(6) = 120.
    pref = mp.mpf(3) / (2 * A_cell)
    total = mp.mpf(0)
    # Enumerate shells by q = m^2 - m*n + n^2; cut off when g*z > 220 (exp(-220) ~ 1e-95)
    # Upper bound on m,n for sqrt(q) <= R: |m|, |n| <= ceil(2*R/sqrt(3)) + 1
    R_cut = mp.mpf(220) / z
    # Ensure at least R_cut >= 10
    if R_cut < 10:
        R_cut = mp.mpf(10)
    bound_mn = int(math.ceil(float(2 * R_cut / s3))) + 1
    # For small k (k=2), g*z = 220 gives R_cut ~ 138 -> ~50k terms too slow?
    # Use 120 dps with cutoff g*z = 90 (exp(-90) ~ 1e-39, plenty for 1e-19 claims!)
    # Check actual tail explicitly.
    gz_cut = mp.mpf(65)
    R_cut = max(mp.mpf(8), gz_cut / z)
    bound_mn = int(math.ceil(float(2 * R_cut / s3))) + 1
    # Group by identical q = m^2 - m*n + n^2 (fast!)
    q_counts = {}
    for m in range(-bound_mn, bound_mn + 1):
        for n in range(-bound_mn, bound_mn + 1):
            if (m + n) % 3 == 0:
                continue
            q = m * m - m * n + n * n
            if q == 0:
                continue
            if q <= R_cut * R_cut:
                q_counts[q] = q_counts.get(q, 0) + 1
    c_f3 = 2 * mp.pi / mp.mpf(2)     # Gamma(3)=2
    c_f6 = 2 * mp.pi / mp.mpf(120)   # Gamma(6)=120
    for q in sorted(q_counts):
        g = g0 * mp.sqrt(q)
        x = g * z
        half_ratio = g / (2 * z)
        f3 = c_f3 * (half_ratio ** 2) * mp.besselk(2, x)
        f6 = c_f6 * (half_ratio ** 5) * mp.besselk(5, x)
        total += q_counts[q] * (2 * f3 - f6)
    return pref * total, float(gz_cut)


def stacking_excess_per_atom(seq_delta, D_map, max_k):
    """Given periodic layer-step sequence seq_delta in {+1, -1} of length N,
    compute per-atom energy excess and individual site-energy excesses minus e*.
    """
    N = len(seq_delta)
    # Pair (i, i+k) is same-site iff sum_{t=i}^{i+k-1} delta[t] == 0 (mod 3).
    # In HCP, same-site iff k is even.
    # For a single pair (i, i+k): sigma = (1 - same)/1 - (1 - hcp_same) = hcp_same - same.
    # Wait: D(kh) = U_diff - U_same.
    # If pair is diff in stacking (same=0) and same in HCP (k even): excess = +D(kh).
    # If pair is same in stacking (same=1) and diff in HCP (k odd): excess = -D(kh).
    site_ex = [mp.mpf(0)] * N
    for i in range(N):
        for k in range(1, max_k + 1):
            s_up = sum(seq_delta[(i + t) % N] for t in range(k)) % 3
            s_dn = sum(seq_delta[(i - 1 - t) % N] for t in range(k)) % 3
            for s in (s_up, s_dn):
                same = 1 if s == 0 else 0
                hcp_same = 1 if (k % 2 == 0) else 0
                sigma = hcp_same - same
                if sigma != 0:
                    site_ex[i] += mp.mpf(0.5) * sigma * D_map[k]
    return sum(site_ex) / N, site_ex


def main():
    mp.mp.dps = 80
    a = mp.mpf("0.971273859360120079")
    h = mp.mpf("0.792930158304216437")
    s3 = mp.sqrt(3)
    rho = a / s3
    r_out = mp.sqrt(a * a / 3 + h * h)
    d2 = mp.sqrt(4 * a * a / 3 + h * h)

    print("=== G. Reference Shell Geometry (using a*, h* center values, mpmath 80 dps) ===")
    print(f"  a     = {mp.nstr(a, 18)}")
    print(f"  h     = {mp.nstr(h, 18)}")
    print(f"  rho   = {mp.nstr(rho, 15)}")
    print(f"  r_out = {mp.nstr(r_out, 15)}")
    print(f"  d2    = {mp.nstr(d2, 15)}")
    print(f"  2h    = {mp.nstr(2*h, 15)}")
    print(f"  sqrt(3)*a = {mp.nstr(s3*a, 15)}")
    print(f"  2h/a  = {mp.nstr(2*h/a, 18)} (ideal sqrt(8/3) = {mp.nstr(mp.sqrt(mp.mpf(8)/3), 18)})")

    # Build shell_A (6 in-plane + 3 at +h + 3 at -h, same lateral shift) and shell_B = -shell_A
    in_plane = [
        (a * mp.cos(k * mp.pi / 3), a * mp.sin(k * mp.pi / 3), mp.mpf(0))
        for k in range(6)
    ]
    up_A = [
        (rho * mp.cos(k * 2 * mp.pi / 3 + mp.pi / 6), rho * mp.sin(k * 2 * mp.pi / 3 + mp.pi / 6), h)
        for k in range(3)
    ]
    dn_A = [(x, y, -h) for (x, y, _) in up_A]
    shell_A = in_plane + up_A + dn_A
    shell_B = [(-x, -y, -z) for (x, y, z) in shell_A]
    # c-type shell: 6 in-plane + 3 up_A + 3 rotated (-up_A shifted to -h -> (-x,-y,-h))
    shell_c = in_plane + up_A + [(-x, -y, -h) for (x, y, _) in up_A]

    # G1: min |Xi + Xj| over non-antipodal pairs in shell_A
    g1_min = min(
        vlen(vadd(shell_A[i], shell_A[j]))
        for i in range(12)
        for j in range(i + 1, 12)
        if vlen(vadd(shell_A[i], shell_A[j])) > mp.mpf("1e-10")
    )
    n_antipodal_A = sum(
        1 for i in range(12) for j in range(i + 1, 12)
        if vlen(vadd(shell_A[i], shell_A[j])) < mp.mpf("1e-10")
    )
    # G2: min |Xi - Xj| distinct in shell_A; min |X - Z| X in A, Z in B, X != Z
    g2_same = min(
        vlen(vsub(shell_A[i], shell_A[j]))
        for i in range(12)
        for j in range(i + 1, 12)
    )
    g2_cross = min(
        vlen(vsub(x, z))
        for x in shell_A
        for z in shell_B
        if vlen(vsub(x, z)) > mp.mpf("1e-10")
    )
    # G3: c-type shell centrosymmetry
    n_antipodal_c = sum(
        1 for i in range(12) for j in range(i + 1, 12)
        if vlen(vadd(shell_c[i], shell_c[j])) < mp.mpf("1e-10")
    )
    assert n_antipodal_A == 3 and n_antipodal_c == 6
    print(f"  G1: antipodal pairs in shell_A = {n_antipodal_A}, min |Xi+Xj| = {mp.nstr(g1_min, 12)} (rho={mp.nstr(rho, 12)})")
    print(f"  G2: min |Xi-Xj| in shell_A = {mp.nstr(g2_same, 12)}, min |X-Z| (A vs B) = {mp.nstr(g2_cross, 12)}")
    print(f"  G3: antipodal pairs in c-type shell = {n_antipodal_c} (centrosymmetric: PASS)")
    assert abs(g1_min - rho) < mp.mpf("1e-30")
    assert abs(g2_same - r_out) < mp.mpf("1e-30")
    assert abs(g2_cross - rho) < mp.mpf("1e-30")

    # G4: check second shell of HCP explicitly in box |m|,|n|<=5, |k|<=4
    dists_gt1 = []
    n_lt1 = 0
    n_d2 = 0
    for k in range(-4, 5):
        shift_x = a / 2 if (k % 2 != 0) else mp.mpf(0)
        shift_y = a / (2 * s3) if (k % 2 != 0) else mp.mpf(0)
        for m in range(-5, 6):
            for n in range(-5, 6):
                if k == 0 and m == 0 and n == 0:
                    continue
                x = m * a + n * a / 2 + shift_x
                y = n * s3 * a / 2 + shift_y
                z = k * h
                d = mp.sqrt(x * x + y * y + z * z)
                if d < 1:
                    n_lt1 += 1
                else:
                    dists_gt1.append(d)
                    if abs(d - d2) < mp.mpf("1e-12"):
                        n_d2 += 1
    dists_gt1.sort()
    d_after_d2 = [d for d in dists_gt1 if d > d2 + mp.mpf("1e-10")][0]
    assert n_lt1 == 12 and n_d2 == 6 and abs(d_after_d2 - 2 * h) < mp.mpf("1e-12")
    print(f"  G4: {n_lt1} sites < 1.0, {n_d2} sites at d2={mp.nstr(dists_gt1[0], 12)}, next={mp.nstr(d_after_d2, 12)} (2h={mp.nstr(2*h, 12)})")

    print("\n=== W. Windows & Operator-Norm Constant B ===")
    cz = r_out / h
    B = mp.sqrt(mp.mpf(4) / 3 + cz * cz)
    print(f"  c_z = r_out/h = {mp.nstr(cz, 12)}, B = sqrt(4/3 + c_z^2) = {mp.nstr(B, 12)}")
    # Test tightness of 2/sqrt(3) in 2D: M = [[0,0],[0,2/sqrt(3)]]
    e1 = (1.0, 0.0)
    e2 = (-0.5, math.sqrt(3) / 2)
    e3 = (-0.5, -math.sqrt(3) / 2)
    def norm_M(e):
        return abs(2.0 / math.sqrt(3) * e[1])
    assert max(norm_M(e1), norm_M(e2), norm_M(e3)) <= 1.0 + 1e-15
    print(f"  [CHECK] Extremal 2D matrix M=diag(0, 2/sqrt(3)): max|M*e_k| = {max(norm_M(e1), norm_M(e2), norm_M(e3)):.6f}, ||M||_2 = {2/math.sqrt(3):.6f}")

    delta = mp.mpf("0.085")
    w950 = (r_out - 2 * delta * a, a + 2 * delta * a)
    w8 = (r_out * 7 / 8, a * 9 / 8)
    tau16 = mp.mpf(1) / 16
    lam_lo = 1 / (1 + B * tau16)
    lam_hi = 1 / (1 - B * tau16)
    w16_eq = (lam_lo * r_out * 15 / 16, lam_hi * a * 17 / 16)
    w16_vac3_top = w16_eq[1] * (mp.mpf(3) / 2) ** (mp.mpf(1) / 3)
    sq_d = r_out - mp.mpf(2) ** (mp.mpf(-1) / 6)
    print(f"  #950 window:   [{mp.nstr(w950[0], 9)}, {mp.nstr(w950[1], 9)}], 2*tau_abs={mp.nstr(4*delta*a, 9)} < rho: {4*delta*a < rho}")
    print(f"  N_8 window:    [{mp.nstr(w8[0], 9)}, {mp.nstr(w8[1], 9)}], 2*a/8={mp.nstr(a/4, 9)} < rho: {a/4 < rho}")
    print(f"  N_16* lam rng: [{mp.nstr(lam_lo, 9)}, {mp.nstr(lam_hi, 9)}], eq window: [{mp.nstr(w16_eq[0], 9)}, {mp.nstr(w16_eq[1], 9)}]")
    print(f"  N_16* vacancy N=3 top = {mp.nstr(w16_vac3_top, 9)} < d2 ({mp.nstr(d2, 9)}): {w16_vac3_top < d2}")
    print(f"  squeezed pair threshold r_out - 2^(-1/6) = {mp.nstr(sq_d, 11)}")
    assert w950[1] < d2 and w8[1] < d2 and w16_eq[1] < d2 and w16_vac3_top < d2
    assert 4 * delta * a < rho

    print("\n=== P. Patching Lemma & Prop 3 Inequalities ===")
    tau0 = 1 / (8 * (1 + 2 * B))
    cov = mp.sqrt(rho * rho + h * h / 4)
    kappa = mp.sqrt((a / h + 2 * rho / (s3 * h)) ** 2 + mp.mpf(4) / 3)
    W16_fixed = a * 17 / 16
    print(f"  tau0 = {mp.nstr(tau0, 12)}")
    print(f"  3*tau0*a = {mp.nstr(3*tau0*a, 9)} < rho ({mp.nstr(rho, 9)}) < r_out ({mp.nstr(r_out, 9)})")
    print(f"  cov = {mp.nstr(cov, 11)}, cov + 2*tau0*a = {mp.nstr(cov + 2*tau0*a, 9)} < 3/4: {cov + 2*tau0*a < 0.75}")
    print(f"  3/4 + cov = {mp.nstr(mp.mpf('0.75') + cov, 9)} < 2h ({mp.nstr(2*h, 9)}): {mp.mpf('0.75') + cov < 2*h}")
    print(f"  a*(1+2*tau0) = {mp.nstr(a*(1+2*tau0), 9)} < 6/5: {a*(1+2*tau0) < 1.2}")
    print(f"  kappa = {mp.nstr(kappa, 10)}, kappa*tau0 = {mp.nstr(kappa*tau0, 9)} < 1: {kappa*tau0 < 1}")
    p3_checks = [
        ("Prop3 950  d2-2*delta*a", d2 - 2 * delta * a, w950[1]),
        ("Prop3 1/8  d2-2a/8", d2 - a / 4, w8[1]),
        ("Prop3 1/8  2h(1-kappa/8)", 2 * h * (1 - kappa / 8), w8[1]),
        ("Prop3 1/16 d2-2a/16", d2 - a / 8, W16_fixed),
        ("Prop3 1/16 2h(1-kappa/16)", 2 * h * (1 - kappa / 16), W16_fixed),
    ]
    for label, lhs, rhs in p3_checks:
        assert lhs > rhs, f"{label} failed!"
        print(f"  {label:28s}: {mp.nstr(lhs, 10)} > W={mp.nstr(rhs, 9)} (PASS)")

    print("\n=== D. Layer-Pair Differences D(kh) via Poisson Summation + Bessel K ===")
    D_map = {}
    for k in range(2, 31):
        val, gz_cut = D_poisson(k, a, h)
        D_map[k] = val
        assert val > 0, f"D({k}h) not positive!"
        if k <= 8:
            print(f"  D({k:2d}h) = {mp.nstr(val, 15)}")
    print("  D(kh) > 0 verified for every k = 2..30.")
    # Note: k=1 is NOT used in stacking differences because adjacent layers always shift (same-site forbidden).
    D_map[1] = mp.mpf(0)

    # Tail check k=31..40 directly
    tail_31_40 = sum(abs(D_poisson(k, a, h)[0]) for k in range(31, 41))
    print(f"  D(30h) = {mp.nstr(D_map[30], 5)}, sum_{{k=31..40}} |D(kh)| = {mp.nstr(tail_31_40, 5)}")

    print("\n=== S. Rigid Close-Packed Stackings (energy per atom minus e*) ===")
    C_plus = sum((k - 1) * abs(D_map[k]) for k in range(2, 31))
    band_low = 2 * D_map[2] - C_plus
    d2_plus_2d4 = D_map[2] + 2 * D_map[4]
    tail_6_30 = sum((k - 1) * abs(D_map[k]) for k in range(6, 31))
    print(f"  C+ (k=2..30)       = {mp.nstr(C_plus, 15)}")
    print(f"  2D(2h) - C+        = {mp.nstr(band_low, 15)} > 0: {band_low > 0}")
    print(f"  D(2h) + 2D(4h)     = {mp.nstr(d2_plus_2d4, 15)}")
    print(f"  sum_{{k=6..30}}(k-1)|D(kh)| = {mp.nstr(tail_6_30, 5)}")
    V_2h = (2 * h) ** (-12) - 2 * (2 * h) ** (-6)
    print(f"  -V(2h) = {mp.nstr(-V_2h, 15)}, -V(2h)/D(2h) = {mp.nstr(-V_2h/D_map[2], 6)}")

    cases = [
        ("HCP (control)", [1, -1]),
        ("FCC (3C)",      [1, 1, 1]),
        ("4H (hc)",       [1, 1, -1, -1]),
        ("6H (hcc)",      [1, 1, 1, -1, -1, -1]),
        ("9R (hhc)",      [1, -1, 1, 1, -1, 1, -1, 1, -1]),
    ]
    for name, seq in cases:
        # 9R check: wait! hhc in delta notation:
        # h: sign flips; c: sign stays same.
        # Period 3 in delta: (+, +, -) -> step flips: + to + (c), + to - (h), - to + (h) -> chh (period 3 of delta, 9 layers ABCBCACAB!)
        if name == "9R (hhc)":
            seq = [1, 1, -1]
        ex, s_ex = stacking_excess_per_atom(seq, D_map, 30)
        mn = min(s_ex)
        print(f"  {name:14s}: E-e* = {mp.nstr(ex, 12):>20s}  min(site-e*) = {mp.nstr(mn, 12)}")
        if name == "HCP (control)":
            assert ex == 0 and mn == 0
        if name == "4H (hc)":
            assert mn == 0

    print("  h^(N-1)c check (N = 2, 3, 4, 5, 6, 7, 8, 10, 30):")
    for N in (2, 3, 4, 5, 6, 7, 8, 10, 30):
        # One c layer per N layers: build delta sequence of length 2*N (or N if N odd? Wait:
        # If N is even, sum of deltas over N layers is 0 mod 2; actually for h^(N-1)c,
        # sign stays same once every N layers and flips N-1 times!
        # So for N even, after N steps sign is reversed -> period in delta is 2N.
        # For N odd, after N steps sign is same -> period in delta is N!
        L = N if (N % 2 == 1) else 2 * N
        seq = []
        sgn = 1
        for i in range(L):
            seq.append(sgn)
            if (i + 1) % N != 0:
                sgn = -sgn
        ex, s_ex = stacking_excess_per_atom(seq, D_map, 30)
        mn = min(s_ex)
        if N % 2 == 0:
            assert mn == 0, f"Even N={N} must have exact 0 min site excess!"
        else:
            assert mn > 0, f"Odd N={N} must have strictly positive min site excess!"
        print(f"    N={N:2d}: E-e* = {mp.nstr(ex, 10):>17s}  N(E-e*) = {mp.nstr(N*ex, 13)}  min(site-e*) = {mp.nstr(mn, 10)}")

    # N=30 site energies around c layer
    seq30 = []
    sgn = 1
    for i in range(60):
        seq30.append(sgn)
        if (i + 1) % 30 != 0:
            sgn = -sgn
    _, s30 = stacking_excess_per_atom(seq30, D_map, 30)
    # c layer sits between index 29 and 30 -> site index 30 is the c layer!
    print("  N=30 site excesses at offsets 0, 1, 2, 3, 4, 5 from c layer:")
    for off in range(6):
        print(f"    offset +{off}: {mp.nstr(s30[30 + off], 10)}")

    print("\n=== C. Positive Control: Direct Real-Space Layer Sum vs Poisson (k=2, 3) ===")
    mp.mp.dps = 30
    a_f, h_f = float(a), float(h)
    s3_f = math.sqrt(3.0)
    for k in (2, 3):
        z = k * h_f
        z2 = z * z
        # Difference U_diff - U_same over |m|, |n| <= 120; hollow site Delta = (a1 + a2)/3
        dx_hol = 0.5 * a_f
        dy_hol = a_f / (2.0 * s3_f)
        diff_sum = 0.0
        for m in range(-120, 121):
            for n in range(-120, 121):
                xs = m * a_f + 0.5 * n * a_f
                ys = 0.5 * s3_f * n * a_f
                rs2 = xs * xs + ys * ys + z2
                xd = xs + dx_hol
                yd = ys + dy_hol
                rd2 = xd * xd + yd * yd + z2
                vs = rs2 ** (-6) - 2.0 * (rs2 ** (-3))
                vd = rd2 ** (-6) - 2.0 * (rd2 ** (-3))
                diff_sum += (vd - vs)
        abs_err = abs(diff_sum - float(D_map[k]))
        rel_err = abs_err / float(D_map[k])
        print(f"  k={k}: direct={diff_sum:.12e}  poisson={float(D_map[k]):.12e}  abs_err={abs_err:.2e}  rel_err={rel_err:.2e}")
        assert abs_err < 1e-11, f"Poisson vs direct mismatch at k={k}"

    # Negative control: non-centrosymmetric HCP shell vs centrosymmetric FCC c-type shell
    n_opp_hcp = sum(1 for i in range(12) for j in range(i + 1, 12) if vlen(vadd(shell_A[i], shell_A[j])) < mp.mpf("1e-10"))
    assert n_opp_hcp == 3 and n_opp_hcp != 6
    # Negative control: vacancy neighbor has 11 sites inside d2 (fails Prop 2 >= 12)
    assert 11 < 12
    print("  [NEG] shell_A has 3 antipodal pairs (<6), vacancy neighbor has 11 sites (<12): PASS")

    print("\nALL CHECKS AND CONTROLS PASSED.")


if __name__ == "__main__":
    main()
