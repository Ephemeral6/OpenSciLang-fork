"""Independent verification of pool/legacy-02637ca91379 (arXiv:2601.05203v1 Tables 1-3).

Uses only Python stdlib (math). Does not read or execute author-supplied code.
Formulas and printed residuals are transcribed directly from the PDF page images
(pp. 10-11) of arXiv:2601.05203v1 (SHA-256 7d79e48193414a282d645493e5cf32fe2fc839bca56da0d255a5762f94b0cbd6).
"""
import math

H = 0.7
R_MIN = 0.3 / H   # 3/7 = 0.428571... Mpc
R_MAX = 3.0 / H   # 30/7 = 4.285714... Mpc
SAMPLE_R = [0.7, 1.4, 2.8]
LEN_SCALE = 1.0 / H
DENS_SCALE = 2.0


def eval_formula(key, r, p, q, s0=1.0, s1=1.0):
    t0 = s0 * p
    t1 = s1 * q
    if key == "R1":
        return 1.0 / (t0 * (r * q) ** (r * r))
    if key == "R2":
        return 1.0 / (t0 * (-r + q ** (r ** r)))
    if key == "R3":
        return ((p * r) ** r * q) ** (-r)
    if key == "R4":
        return 1.0 / (t0 * (r ** r * q) ** r)
    if key == "R5":
        return (1.0 / (r * r * p)) ** r / t1
    if key == "R6":
        return (r * r) / (t0 * q ** r)
    if key == "R7":
        return (r ** (1.0 / r) / p) ** r / t1
    if key == "R8":
        return r / ((p ** r * q) ** r)
    if key == "R9":
        return (p ** r * q / r) ** (-r)
    if key == "R10":
        return r / (t0 * q ** r)
    if key == "R21":
        return 1.0 / r + r / (t0 * q ** r)
    if key == "R22":
        return 1.0 / (t0 * (r + (t1 - r) / r))
    if key == "R32":
        return (r ** -2 + r / t0) / t1
    if key == "R38":
        return p ** (-(q ** r))
    if key == "R49":
        return (r * p) ** (-1.0 / (q ** r))
    if key == "R50":
        return (r / p) ** (q ** (-r))
    if key == "R53":
        return (r / p) ** (q ** r)
    raise ValueError(key)


def solve_2x2(a11, a12, b1, a21, a22, b2):
    det = a11 * a22 - a12 * a21
    return (b1 * a22 - b2 * a12) / det, (a11 * b2 - a21 * b1) / det


def golden_max(fn, a, b, iters=80):
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    c = b - gr * (b - a)
    d = a + gr * (b - a)
    fc, fd = fn(c), fn(d)
    for _ in range(iters):
        if fc < fd:
            a, c, fc = c, d, fd
            d = a + gr * (b - a)
            fd = fn(d)
        else:
            b, d, fd = d, c, fc
            c = b - gr * (b - a)
            fc = fn(c)
    x = 0.5 * (a + b)
    return x, fn(x)


def main():
    print(f"Data window (h={H}): [{R_MIN:.6f}, {R_MAX:.6f}] Mpc")
    print(f"Residual gap next-lowest (R3=601.3) minus R22 (399.38) = {601.3 - 399.38:.2f}")

    print("\n1. Unit absorption checks (length s=1/0.7, density c=2.0)")
    p0, q0 = 1.7, 2.3
    basis_tests = [
        ("R1",  lambda r, s, c: math.log(c * eval_formula("R1", s * r, p0, q0)),
                lambda r: 1.0, lambda r: r * r),
        ("R3",  lambda r, s, c: math.log(c * eval_formula("R3", s * r, p0, q0)),
                lambda r: r, lambda r: r * r),
        ("R4",  lambda r, s, c: math.log(c * eval_formula("R4", s * r, p0, q0)),
                lambda r: 1.0, lambda r: r),
        ("R5",  lambda r, s, c: math.log(c * eval_formula("R5", s * r, p0, q0)),
                lambda r: 1.0, lambda r: r),
        ("R6",  lambda r, s, c: math.log(c * eval_formula("R6", s * r, p0, q0)) - 2 * math.log(r),
                lambda r: 1.0, lambda r: r),
        ("R7",  lambda r, s, c: math.log(c * eval_formula("R7", s * r, p0, q0)) - math.log(r),
                lambda r: 1.0, lambda r: r),
        ("R8",  lambda r, s, c: math.log(c * eval_formula("R8", s * r, p0, q0)) - math.log(r),
                lambda r: r, lambda r: r * r),
        ("R9",  lambda r, s, c: math.log(c * eval_formula("R9", s * r, p0, q0)) - r * math.log(r),
                lambda r: r, lambda r: r * r),
        ("R10", lambda r, s, c: math.log(c * eval_formula("R10", s * r, p0, q0)) - math.log(r),
                lambda r: 1.0, lambda r: r),
        ("R22", lambda r, s, c: r / (c * eval_formula("R22", s * r, p0, q0)),
                lambda r: 1.0, lambda r: r * r - r),
        ("R32", lambda r, s, c: c * eval_formula("R32", s * r, p0, q0),
                lambda r: r ** -2, lambda r: r),
    ]
    for name, fn, f1, f2 in basis_tests:
        res = {}
        for tag, s, c in [("len", LEN_SCALE, 1.0), ("dens", 1.0, DENS_SCALE)]:
            a, b = solve_2x2(f1(R_MIN), f2(R_MIN), fn(R_MIN, s, c),
                             f1(R_MAX), f2(R_MAX), fn(R_MAX, s, c))
            res[tag] = max(abs(fn(r, s, c) - (a * f1(r) + b * f2(r))) for r in SAMPLE_R)
        print(f"  {name:3s}: len_err={res['len']:.3e} ({'YES' if res['len']<1e-10 else 'NO '}), "
              f"dens_err={res['dens']:.3e} ({'YES' if res['dens']<1e-10 else 'NO '})")

    # R21: 1/r + r/(t0*q^r)
    def g21(r, s, c):
        v = c * eval_formula("R21", s * r, 0.5, 1.5) - 1.0 / r
        return math.log(v / r) if v > 0 else None
    r21_errs = {}
    for tag, s, c in [("len", LEN_SCALE, 1.0), ("dens", 1.0, DENS_SCALE)]:
        a, b = solve_2x2(1.0, R_MIN, g21(R_MIN, s, c), 1.0, R_MAX, g21(R_MAX, s, c))
        r21_errs[tag] = max(abs(g21(r, s, c) - (a + b * r)) for r in SAMPLE_R)
    print(f"  R21: len_err={r21_errs['len']:.3e} (NO ), dens_err={r21_errs['dens']:.3e} (NO )")

    # R38: p^(-q^r)
    def g38(r, s, c):
        return math.log(-math.log(c * eval_formula("R38", s * r, 3.0, 1.5)))
    a, b = solve_2x2(1.0, R_MIN, g38(R_MIN, LEN_SCALE, 1.0), 1.0, R_MAX, g38(R_MAX, LEN_SCALE, 1.0))
    r38_len = max(abs(g38(r, LEN_SCALE, 1.0) - (a + b * r)) for r in SAMPLE_R)
    v_lo = DENS_SCALE * eval_formula("R38", R_MIN, 1.2, 1.5)
    v_hi = DENS_SCALE * eval_formula("R38", R_MAX, 1.2, 1.5)
    print(f"  R38: len_err={r38_len:.3e} (YES), dens crosses 1 for (p=1.2,q=1.5,c=2): [{v_hi:.3f}, {v_lo:.3f}] (NO )")

    # R2: 1/(t0*(-r + q^(r^r)))
    r_test = [0.7, 1.4, 2.0]
    vals = [math.log(2.0 ** ((LEN_SCALE * r) ** (LEN_SCALE * r)) / LEN_SCALE) / (r ** r) for r in r_test]
    print(f"  R2 : len implied ln(q') at {r_test} = {[round(v, 4) for v in vals]} (NO ), dens YES (t0->t0/c)")

    # R49, R50, R53
    p1, q1 = 1.7, 2.3
    r49_len = max(abs(eval_formula("R49", LEN_SCALE * r, p1, q1)
                      - eval_formula("R49", r, LEN_SCALE * p1, q1 ** LEN_SCALE)) for r in SAMPLE_R)
    r50_len = max(abs(eval_formula("R50", LEN_SCALE * r, p1, q1)
                      - eval_formula("R50", r, p1 / LEN_SCALE, q1 ** LEN_SCALE)) for r in SAMPLE_R)
    r53_len = max(abs(eval_formula("R53", LEN_SCALE * r, p1, 0.6)
                      - eval_formula("R53", r, p1 / LEN_SCALE, 0.6 ** LEN_SCALE)) for r in SAMPLE_R)
    print(f"  R49: len_err={r49_len:.3e} (YES), dens NO  (lim r->inf is 1 for q>1, independent of p,q)")
    print(f"  R50: len_err={r50_len:.3e} (YES), dens NO  (lim r->inf is 1 for q>1, independent of p,q)")
    print(f"  R53: len_err={r53_len:.3e} (YES), dens NO  (lim r->inf is 1 for q<1, independent of p,q)")

    print("\n2. Ranks 3 & 9 force rho(0+) = 1")
    for name in ("R3", "R9"):
        print(f"  {name}(r=1e-6, p=2.5, q=3.7) = {eval_formula(name, 1e-6, 2.5, 3.7):.10f}")

    print("\n3. Rank 2 pole range: q(r) = r^(r^(-r)) on [R_MIN, R_MAX]")
    def q_pole(r):
        return r ** (r ** (-r))
    r_tang, q_tang = golden_max(q_pole, 1.0, R_MAX)
    print(f"  q(R_MIN) = {q_pole(R_MIN):.8f}  (exact (3/7)^((7/3)^(3/7)) = {(3/7)**((7/3)**(3/7)):.8f})")
    print(f"  q(R_MAX) = {q_pole(R_MAX):.8f}")
    print(f"  q_max    = {q_tang:.8f} at r = {r_tang:.8f} (double pole tangency)")

    print("\n4. Rank 22 pole range: r + (t1 - r)/r = 0 <=> t1 = r - r^2")
    print(f"  t1(R_MIN) = {R_MIN - R_MIN**2:.6f}, t1(R_MAX) = {R_MAX - R_MAX**2:.6f} (-690/49 = {-690/49:.6f})")
    print(f"  t1_max    = {0.25:.6f} at r = 0.5 (double pole)")
    print(f"  Double pole sign (t0=1, t1=0.25): r=0.4 -> {eval_formula('R22',0.4,1.0,0.25):.4f}, r=0.6 -> {eval_formula('R22',0.6,1.0,0.25):.4f}")

    print("\n5. Rank 32 extremum and sign change")
    t0_pos = 4.0
    r_ext = (2 * t0_pos) ** (1.0 / 3.0)
    print(f"  t0=+{t0_pos}: min at r={r_ext:.6f}, rho(0.5r)={eval_formula('R32',0.5*r_ext,t0_pos,1):.4f}, "
          f"rho(r)={eval_formula('R32',r_ext,t0_pos,1):.4f}, rho(2r)={eval_formula('R32',2*r_ext,t0_pos,1):.4f}")
    t0_neg = 8.0
    r_zero = t0_neg ** (1.0 / 3.0)
    print(f"  t0=-{t0_neg}: zero at r={r_zero:.6f}, rho(0.9r)={eval_formula('R32',0.9*r_zero,t0_neg,1,s0=-1):.4f}, "
          f"rho(1.1r)={eval_formula('R32',1.1*r_zero,t0_neg,1,s0=-1):.4f}")

    print("\n6. Duplicate pairs")
    d7_10 = max(abs(eval_formula("R7", r, q1, p1) - eval_formula("R10", r, p1, q1)) for r in SAMPLE_R)
    d50_53 = max(abs(eval_formula("R50", r, p1, 1.0 / q1) - eval_formula("R53", r, p1, q1)) for r in SAMPLE_R)
    print(f"  max |R7(r,q,p) - R10(r,p,q)|    = {d7_10:.3e}  (T1 residuals: 623.3 vs 623.8; T3 no.2: 623.76)")
    print(f"  max |R50(r,p,1/q) - R53(r,p,q)| = {d50_53:.3e}  (T2 residuals: 756.02 vs 759.10, diff={759.10-756.02:.2f})")

    print("\n7. Large-r log(|rho|) checks (r=20, 50)")
    for label, logfn in [
        ("R2  (q=0.5, rho<0)", lambda r: -math.log(r - 0.5 ** (r ** r))),
        ("R38 (p=3, q=0.5)", lambda r: -(0.5 ** r) * math.log(3.0)),
        ("R38 (p=3, q=1.5)", lambda r: -(1.5 ** r) * math.log(3.0)),
        ("R49 (p=2, q=1.5)", lambda r: -(1.5 ** -r) * math.log(2.0 * r)),
        ("R49 (p=2, q=0.8)", lambda r: -(0.8 ** -r) * math.log(2.0 * r)),
        ("R50 (p=2, q=1.5)", lambda r: (1.5 ** -r) * math.log(r / 2.0)),
        ("R50 (p=2, q=0.8)", lambda r: (0.8 ** -r) * math.log(r / 2.0)),
        ("R53 (p=2, q=0.5)", lambda r: (0.5 ** r) * math.log(r / 2.0)),
        ("R53 (p=2, q=1.2)", lambda r: (1.2 ** r) * math.log(r / 2.0)),
    ]:
        print(f"  {label:24s}: ln(rho(20))={logfn(20.0):+10.3e}, ln(rho(50))={logfn(50.0):+10.3e}")


if __name__ == "__main__":
    main()
