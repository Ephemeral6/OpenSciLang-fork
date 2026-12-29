"""Independent exact verifier for crystals/20261229-031312-gavinnull-3e90.

Reads JSON certificates strictly as data (does NOT import or execute author code).
Uses 100% pure-Python arbitrary-precision integer arithmetic (Vincent-Collins-Akritas
Descartes rule-of-signs bisection) to certify (A) q(k) > 0 on [0, inf) and
(B) Q_s(x) > 0 on [0, 1], plus mpmath high-precision checks of 2D lattice energies,
De Luca-Friesecke terms, BDP condition (B), Bessel quadrature control, and
negative controls (fail_D60_eps.json, a0 perturbation, dropped repair terms).
"""
from fractions import Fraction
import json
import math
import os
import sys
import mpmath as mp


def poly_trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def poly_add_frac(a, b):
    n = max(len(a), len(b))
    out = [Fraction(0)] * n
    for i, v in enumerate(a):
        out[i] += v
    for i, v in enumerate(b):
        out[i] += v
    return out


def poly_mul_frac(a, b):
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j, y in enumerate(b):
            if y != 0:
                out[i + j] += x * y
    return out


def to_primitive_int(poly_frac):
    """Clear denominators and divide by positive GCD, preserving exact sign."""
    dens = 1
    for c in poly_frac:
        dens = math.lcm(dens, c.denominator)
    ints = [c.numerator * (dens // c.denominator) for c in poly_frac]
    g = 0
    for v in ints:
        g = math.gcd(g, abs(v))
    if g > 1:
        ints = [v // g for v in ints]
    return poly_trim(ints)


def eval_int(p, num, den=1):
    """Exact sign/value of p(num/den) scaled by den^deg (positive)."""
    d = len(p) - 1
    acc = 0
    dpow = 1
    # Evaluate Horner homogeneous: sum p[i] * num^i * den^(d-i)
    for i in range(d, -1, -1):
        acc = acc * num + p[i] * dpow
        dpow *= den
    return acc


def sign_changes(p):
    prev = 0
    v = 0
    for c in p:
        if c == 0:
            continue
        s = 1 if c > 0 else -1
        if prev != 0 and s != prev:
            v += 1
        prev = s
    return v


def taylor_shift_1(p):
    """Return p(u + 1) using exact integer Horner shift."""
    a = list(p)
    d = len(a) - 1
    for i in range(d):
        for j in range(d - 1, i - 1, -1):
            a[j] += a[j + 1]
    return a


def mobius_01_to_posinf(p):
    """Return (1+u)^d * p(1/(1+u)), mapping u in (0, inf) bijectively to x in (0, 1)."""
    return taylor_shift_1(list(reversed(p)))


def scale_pow2(p, k):
    """Return p(2^k * u) for integer k >= 0 (or 2^(-k*d)*p(2^k*u) if k < 0)."""
    if k >= 0:
        return [c << (k * i) for i, c in enumerate(p)]
    m = -k
    d = len(p) - 1
    return [c << (m * (d - i)) for i, c in enumerate(p)]


def reduce_gcd_pos(p):
    g = 0
    for c in p:
        g = math.gcd(g, abs(c))
    if g > 1:
        return [c // g for c in p]
    return p


def certify_pos_unit_interval(p_int, max_depth=60, lo=Fraction(0), hi=Fraction(1)):
    """Prove p_int(x) > 0 for all x in [0, 1] using exact integer VCA bisection.

    Returns (ok, cells, max_d, reason).
    """
    p = reduce_gcd_pos(poly_trim(p_int))
    if p[0] <= 0:
        return False, 0, 0, f"value at left endpoint {lo} is <= 0"
    if eval_int(p, 1, 1) <= 0:
        return False, 0, 0, f"value at right endpoint {hi} is <= 0"

    stack = [(p, lo, hi, 0)]
    cells = 0
    max_d = 0
    while stack:
        cur, a, b, depth = stack.pop()
        if depth > max_d:
            max_d = depth
        m_poly = mobius_01_to_posinf(cur)
        v = sign_changes(m_poly)
        if v == 0:
            cells += 1
            continue
        if depth >= max_depth:
            return False, cells, max_d, f"depth limit {max_depth} reached on [{float(a):.6g}, {float(b):.6g}] (V={v})"
        mid_val = eval_int(cur, 1, 2)
        if mid_val <= 0:
            return False, cells, max_d, f"non-positive at midpoint {(a + b)/2}"
        mid = (a + b) / 2
        # Left half [0, 1/2]: p_L(u) = 2^d * cur(u/2)
        p_left = reduce_gcd_pos(scale_pow2(cur, -1))
        # Right half [1/2, 1]: p_R(u) = 2^d * cur((u+1)/2) = taylor_shift_1(p_left)
        p_right = reduce_gcd_pos(taylor_shift_1(p_left))
        if p_left[-1] == 0 or p_right[-1] == 0:
            return False, cells, max_d, "unexpected degree drop"
        stack.append((p_right, mid, b, depth + 1))
        stack.append((p_left, a, mid, depth + 1))
    return True, cells, max_d, "ok"


def certify_pos_ray(p_int, max_depth=60):
    """Prove p_int(k) > 0 for all k in [0, inf).

    Finds M = 2^s >= 1 such that p(M + u) has 0 sign changes (no roots on [M, inf)),
    then certifies p(M * u) on [0, 1] via exact integer VCA bisection.
    """
    p = reduce_gcd_pos(poly_trim(p_int))
    if p[0] <= 0:
        return False, 0, 0, "q(0) <= 0"
    if p[-1] <= 0:
        return False, 0, 0, "leading coeff <= 0 (negative as k->inf)"
    # Find the smallest power-of-two upper bound M = 2^s where p(M + u) has 0 sign changes.
    # (Using Cauchy bound directly can overshoot by ~100 bits when the leading coeff is tiny.)
    s = 0
    while True:
        p_sc = reduce_gcd_pos(scale_pow2(p, s))
        p_tail = taylor_shift_1(p_sc)
        if sign_changes(p_tail) == 0:
            break
        s += 1
        if s > 120:
            return False, 0, 0, "failed to bound tail"
    M = Fraction(1 << s)
    ok, cells, max_d, reason = certify_pos_unit_interval(p_sc, max_depth=max_depth, lo=Fraction(0), hi=M)
    return ok, cells, max_d, f"{reason} (tail bound M=2^{s})"


def build_laguerre_table(D):
    """Standard Laguerre polynomials L_j(k) = sum_{i=0}^j (-1)^i C(j,i) k^i / i!."""
    table = []
    for j in range(D + 1):
        coeffs = [Fraction(0)] * (j + 1)
        for i in range(j + 1):
            coeffs[i] = Fraction((-1) ** i * math.comb(j, i), math.factorial(i))
        table.append(coeffs)
    return table


def build_legendre_table(M):
    """Standard Legendre polynomials P_n(x) via Bonnet recurrence."""
    P = [[Fraction(1)]]
    if M >= 1:
        P.append([Fraction(0), Fraction(1)])
    for n in range(1, M):
        prev = P[n - 1]
        cur = P[n]
        nxt = [Fraction(0)] * (n + 2)
        for i, c in enumerate(cur):
            nxt[i + 1] += Fraction(2 * n + 1, n + 1) * c
        for i, c in enumerate(prev):
            nxt[i] -= Fraction(n, n + 1) * c
        P.append(nxt)
    return P


def build_q_H_Q(cert, L_tab, P_tab):
    """Construct exact rational polynomials q(k), H(x), and Qs(x) = Q(x)/x^3."""
    s = Fraction(cert["s"])
    a = [Fraction(v) for v in cert["a"]]
    eps = Fraction(cert.get("eps", "0"))
    rho = cert.get("rho", [])
    D = len(a) - 1
    max_m = D
    for m, _ in rho:
        if m > max_m:
            max_m = m

    # Ensure tables are big enough
    if max_m >= len(P_tab) - 1:
        P_tab = build_legendre_table(max_m + 1)

    q = [Fraction(0)] * (max_m + 1)
    for j, aj in enumerate(a):
        if aj == 0:
            continue
        for i, c in enumerate(L_tab[j]):
            q[i] += aj * c
    if eps != 0:
        for m in range(D + 1):
            q[m] += eps * Fraction(1, math.factorial(m))
    for m, rm in rho:
        q[m] += Fraction(rm) * Fraction(1, math.factorial(m))

    # H(r) = int_0^inf e^-k k q(k) J_0(kr) dk = sum_m q[m] (m+1)! x^(m+2) P_{m+1}(x)
    H = [Fraction(0)] * (2 * max_m + 4)
    for m, qm in enumerate(q):
        if qm == 0:
            continue
        scale = qm * math.factorial(m + 1)
        Pm1 = P_tab[m + 1]
        for i, c in enumerate(Pm1):
            if c != 0:
                H[m + 2 + i] += scale * c
    H = poly_trim(H)
    H0 = sum(H)  # At r = 0, x = 1

    # (1 - x^2)^3 and (1 - x^2)^6
    omx2 = [Fraction(1), Fraction(0), Fraction(-1)]
    omx2_3 = poly_mul_frac(poly_mul_frac(omx2, omx2), omx2)
    omx2_6 = poly_mul_frac(omx2_3, omx2_3)

    # Q(x) = s^-12 x^12 - 2 s^-6 x^6 (1-x^2)^3 - (1-x^2)^6 H(x)
    t1 = [Fraction(0)] * 13
    t1[12] = s ** (-12)
    t2 = [Fraction(0)] * 6 + [(-2 * (s ** (-6))) * c for c in omx2_3]
    t3 = [-c for c in poly_mul_frac(omx2_6, H)]
    Q = poly_trim(poly_add_frac(poly_add_frac(t1, t2), t3))
    assert Q[0] == 0 and Q[1] == 0 and Q[2] == 0, "Q not divisible by x^3"
    Qs = Q[3:]
    return q, H, H0, Qs, P_tab


def floor_digits(frac, digits=12):
    scale = 10 ** digits
    scaled = frac.numerator * scale // frac.denominator
    neg = scaled < 0
    val = abs(scaled)
    whole, rem = divmod(val, scale)
    sign = "-" if neg else ""
    return f"{sign}{whole}.{rem:0{digits}d}"


def check_cert(path, L_tab, P_tab, label=None):
    with open(path, "r", encoding="utf-8") as f:
        cert = json.load(f)
    q, H, H0, Qs, P_tab = build_q_H_Q(cert, L_tab, P_tab)
    q_int = to_primitive_int(q)
    Qs_int = to_primitive_int(Qs)
    okA, cellsA, dA, rA = certify_pos_ray(q_int, max_depth=60)
    okB, cellsB, dB, rB = certify_pos_unit_interval(Qs_int, max_depth=60)
    bound = -H0 / 2
    name = label or os.path.basename(path)
    status = "VALID" if (okA and okB) else "INVALID"
    print(
        f"  [{status}] {name:20s} D={len(cert['a'])-1:2d} s={cert['s']:>3s} "
        f"| (A) {str(okA):5s} [{cellsA:3d} cells, d={dA:2d}] {rA} "
        f"| (B) {str(okB):5s} [{cellsB:2d} cells, d={dB:2d}] "
        f"| E/N >= {floor_digits(bound, 12)}"
    )
    return okA and okB, bound, q, H, H0, Qs, P_tab


def main():
    cert_dir = sys.argv[1] if len(sys.argv) > 1 else "."
    L_tab = build_laguerre_table(65)
    P_tab = build_legendre_table(65)

    print("=== 1. Independent exact integer VCA verification of all 5 certificates ===")
    valid_names = [
        "cert_D30.json",
        "cert_D40.json",
        "cert_D50.json",
        "cert_D60_m1e-5.json",
        "cert_D60.json",
    ]
    d60_data = None
    d30_data = None
    for name in valid_names:
        ok, bound, q, H, H0, Qs, P_tab = check_cert(os.path.join(cert_dir, name), L_tab, P_tab, name)
        assert ok, f"Expected VALID for {name}"
        if name == "cert_D60.json":
            d60_data = (bound, q, H, H0, Qs)
        if name == "cert_D30.json":
            d30_data = (bound, q, H, H0, Qs)

    # Double-check cert_D60 exact rational H0 formula directly from Laguerre orthogonality
    with open(os.path.join(cert_dir, "cert_D60.json"), "r", encoding="utf-8") as f:
        c60 = json.load(f)
    a0 = Fraction(c60["a"][0])
    a1 = Fraction(c60["a"][1])
    rho_cost = sum(Fraction(m + 1) * Fraction(rm) for m, rm in c60.get("rho", []))
    H0_orth = a0 - a1 + rho_cost
    assert H0_orth == d60_data[3], "Laguerre orthogonality H(0) cross-check failed!"
    print(f"  [CHECK] cert_D60 H(0) via Laguerre orthogonality == polynomial sum: {float(H0_orth):.15f}")
    print(f"  [CHECK] cert_D60 repair cost sum (m+1)*rho_m = {float(rho_cost):.8e}")
    print(f"  [CHECK] cert_D60 bound floor_12 = {floor_digits(d60_data[0], 12)}")

    print("\n=== 2. 2D Lattice Energies (mpmath 50 dps) & DLF/BDP checks ===")
    mp.mp.dps = 50

    def L_chi_m3(s):
        # Dirichlet L-function mod 3, chi(-3) = (0, 1, -1)
        return (mp.hurwitz(s, mp.mpf(1) / 3) - mp.hurwitz(s, mp.mpf(2) / 3)) / (mp.mpf(3) ** s)

    def beta_dirichlet(s):
        return (mp.hurwitz(s, mp.mpf(1) / 4) - mp.hurwitz(s, mp.mpf(3) / 4)) / (mp.mpf(4) ** s)

    Z_tri = lambda s: 6 * mp.zeta(s / 2) * L_chi_m3(s / 2)
    Z_sq = lambda s: 4 * mp.zeta(s / 2) * beta_dirichlet(s / 2)
    Z_hc = lambda s: Z_tri(s) * (1 + mp.mpf(3) ** (-s / 2)) / 2

    E_tri = None
    for lat_name, Zfn in (("triangular", Z_tri), ("square", Z_sq), ("honeycomb", Z_hc)):
        z6 = Zfn(6)
        z12 = Zfn(12)
        E_opt = -(z6 ** 2) / (2 * z12)
        a_opt = (z12 / z6) ** (mp.mpf(1) / 6)
        print(
            f"  {lat_name:10s}: E = {mp.nstr(E_opt, 16)}  a_opt = {mp.nstr(a_opt, 13)}  "
            f"Z6 = {mp.nstr(z6, 12)}  Z12 = {mp.nstr(z12, 12)}"
        )
        if lat_name == "triangular":
            E_tri, a_tri = E_opt, a_opt
        elif lat_name == "square":
            E_sq = E_opt

    Va = a_tri ** (-12) - 2 * a_tri ** (-6)
    E_el = 3 * (Va + 1)
    E_nbond = E_tri - 3 * Va
    print(f"  DLF triangular: E_el/N = {mp.nstr(E_el, 12)}, E_nbond/N = {mp.nstr(E_nbond, 12)}, |E_nbond/E_tri| = {mp.nstr(abs(E_nbond/E_tri)*100, 5)}%")
    bdp_v = Fraction(1, 64) - Fraction(1, 4)
    bdp_eps = 1 + bdp_v
    assert bdp_v == Fraction(-15, 64) and bdp_eps == Fraction(49, 64)
    print(f"  BDP condition (B): V(sqrt(2)) = {bdp_v} ({float(bdp_v):.6f}), eps' >= {bdp_eps} ({float(bdp_eps):.6f})")
    gap_2d = mp.mpf(float(d60_data[0])) - E_tri
    # Exact gap using high-precision rational bound
    b60_mp = mp.mpf(d60_data[0].numerator) / mp.mpf(d60_data[0].denominator)
    gap_abs = E_tri - b60_mp
    gap_rel = gap_abs / abs(E_tri)
    print(f"  2D gap (E_tri - cert_D60): abs = {mp.nstr(gap_abs, 6)}, rel = {mp.nstr(gap_rel, 6)} ({mp.nstr(gap_rel*100, 5)}%)")
    print(f"  Square vs triangular energy diff: {mp.nstr((E_sq - E_tri)/abs(E_tri)*100, 5)}%")
    gap_3d_rel = (mp.mpf("-8.611070") - mp.mpf("-9.124146198961")) / mp.mpf("8.611070")
    print(f"  3D cited gap check (lj-r36-fft-check vs HCP): {mp.nstr(gap_3d_rel*100, 5)}%")

    print("\n=== 3. Positive Control: Bessel quadrature vs exact H(x) ===")
    import scipy.integrate as spi
    import scipy.special as sps
    # Use 100-digit evaluation of degree-60/124 polynomials to prevent cancellation,
    # paired with scipy adaptive quadrature (fast and < 1e-10 error).
    mp.mp.dps = 100
    for name, data in (("cert_D30", d30_data), ("cert_D60", d60_data)):
        q_poly, H_poly = data[1], data[2]
        q_mp = [mp.mpf(c.numerator) / mp.mpf(c.denominator) for c in q_poly]
        H_mp = [mp.mpf(c.numerator) / mp.mpf(c.denominator) for c in H_poly]
        max_err = 0.0
        for r_val in (0.0, 0.1, 0.5, 1.3):
            r = mp.mpf(str(r_val))
            x = 1 / mp.sqrt(1 + r * r)
            h_closed = float(sum(H_mp[i] * (x ** i) for i in range(len(H_mp))))
            def integrand(k):
                km = mp.mpf(k)
                qv = mp.mpf(0)
                for c in reversed(q_mp):
                    qv = qv * km + c
                return float(mp.exp(-km) * km * qv) * float(sps.j0(k * r_val))
            h_quad, _ = spi.quad(integrand, 0.0, 200.0, limit=200, epsabs=1e-11, epsrel=1e-10)
            err = abs(h_closed - h_quad)
            if err > max_err:
                max_err = err
            print(f"  {name} r={r_val}: closed={h_closed:.10f}, quad={h_quad:.10f}, diff={err:.2e}")
        assert max_err < 1e-8, f"Quadrature mismatch {max_err}"

    print("\n=== 4. Negative Controls (all must be REJECTED) ===")
    # Neg 1: fail_D60_eps.json
    ok_fail, _, q_fail, _, _, _, P_tab = check_cert(
        os.path.join(cert_dir, "fail_D60_eps.json"), L_tab, P_tab, "fail_D60_eps.json"
    )
    assert not ok_fail, "fail_D60_eps.json MUST be rejected!"
    # Direct exact sign check around k = 1865.3084250324
    qf_int = to_primitive_int(q_fail)
    v_lo = eval_int(qf_int, 18653, 10)
    v_mid = eval_int(qf_int, 18653084250324, 10**10)
    v_hi = eval_int(qf_int, 18654, 10)
    print(f"    fail_D60_eps sign at k=1865.3: {1 if v_lo>0 else -1}, k=1865.3084250324: {1 if v_mid>0 else -1}, k=1865.4: {1 if v_hi>0 else -1}")

    # Neg 2: cert_D60 with a_0 += 1e-4
    c_pert = json.loads(json.dumps(c60))
    c_pert["a"][0] = str(Fraction(c_pert["a"][0]) + Fraction(1, 10000))
    qp, _, _, Qsp, P_tab = build_q_H_Q(c_pert, L_tab, P_tab)
    okA_p, _, _, _ = certify_pos_ray(to_primitive_int(qp), max_depth=60)
    okB_p, _, _, _ = certify_pos_unit_interval(to_primitive_int(Qsp), max_depth=60)
    assert not (okA_p and okB_p), "a0 perturbation MUST be rejected!"
    print(f"  [REJECTED] cert_D60 a0+=1e-4: (A)={okA_p}, (B)={okB_p} (Qs(0)={float(Qsp[0]):.3e})")

    # Neg 3: cert_D60 with rho dropped
    c_norho = json.loads(json.dumps(c60))
    c_norho["rho"] = []
    qn, _, _, Qsn, P_tab = build_q_H_Q(c_norho, L_tab, P_tab)
    okA_n, _, _, _ = certify_pos_ray(to_primitive_int(qn), max_depth=60)
    okB_n, _, _, _ = certify_pos_unit_interval(to_primitive_int(Qsn), max_depth=60)
    assert not (okA_n and okB_n), "dropped rho MUST be rejected!"
    print(f"  [REJECTED] cert_D60 rho=[]:   (A)={okA_n} (q(0)={float(qn[0]):.3e}), (B)={okB_n}")

    print("\nALL EXACT CHECKS AND CONTROLS PASSED.")


if __name__ == "__main__":
    main()
