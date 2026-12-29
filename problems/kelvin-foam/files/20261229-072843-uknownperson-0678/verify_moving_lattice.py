"""Independent verification for kelvin-foam/kelvin-moving-lattice.

Single-threaded, Python standard library only (fractions.Fraction, json, math).
Never imports or executes the author's check.py or plot.py.
"""
from __future__ import annotations

import json
import math
import time
from fractions import Fraction


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def matvec(M, v):
    return tuple(dot(row, v) for row in M)


def mat_add(A, B):
    return tuple(tuple(A[i][j] + B[i][j] for j in range(3)) for i in range(3))


def det3(M):
    return (
        M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
        - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
        + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
    )


def cof3(M):
    """Exact cofactor matrix of a 3x3 matrix."""
    c = [[Fraction(0)] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            r = [k for k in range(3) if k != i]
            col = [k for k in range(3) if k != j]
            minor = M[r[0]][col[0]] * M[r[1]][col[1]] - M[r[0]][col[1]] * M[r[1]][col[0]]
            c[i][j] = minor if (i + j) % 2 == 0 else -minor
    return tuple(tuple(row) for row in c)


def frob2(M):
    return sum(M[i][j] * M[i][j] for i in range(3) for j in range(3))


def floor_dp(x: Fraction, dp: int) -> str:
    s = 10 ** dp
    val = (x.numerator * s) // x.denominator
    neg = val < 0
    val = abs(val)
    return f"{'-' if neg else ''}{val // s}.{val % s:0{dp}d}"


def ceil_dp(x: Fraction, dp: int) -> str:
    s = 10 ** dp
    val = -((-x.numerator * s) // x.denominator)
    neg = val < 0
    val = abs(val)
    return f"{'-' if neg else ''}{val // s}.{val % s:0{dp}d}"


def check_four_arms():
    print("=== 1. Four-arm flat-cone inequality (G3) & 15 polarizations ===")
    # Scaled by sqrt(3) so all entries are exact integers
    arms = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    # 5D basis: 2 traceless diagonal + 3 skew-symmetric
    basis = [
        ((Fraction(1), Fraction(0), Fraction(0)), (Fraction(0), Fraction(-1), Fraction(0)), (Fraction(0), Fraction(0), Fraction(0))),
        ((Fraction(1), Fraction(0), Fraction(0)), (Fraction(0), Fraction(1), Fraction(0)), (Fraction(0), Fraction(0), Fraction(-2))),
        ((Fraction(0), Fraction(0), Fraction(0)), (Fraction(0), Fraction(0), Fraction(-1)), (Fraction(0), Fraction(1), Fraction(0))),
        ((Fraction(0), Fraction(0), Fraction(1)), (Fraction(0), Fraction(0), Fraction(0)), (Fraction(-1), Fraction(0), Fraction(0))),
        ((Fraction(0), Fraction(-1), Fraction(0)), (Fraction(1), Fraction(0), Fraction(0)), (Fraction(0), Fraction(0), Fraction(0))),
    ]

    def pair_sums(u):
        lhs = Fraction(0)
        rhs = Fraction(0)
        for i in range(4):
            for j in range(i + 1, 4):
                du = sub(u[i], u[j])
                lhs += dot(du, du)
                n_ij = cross(arms[i], arms[j])
                pn = dot(du, n_ij)
                rhs += (pn * pn) / dot(n_ij, n_ij)
        return lhs, rhs

    mats = list(basis)
    for i in range(5):
        for j in range(i + 1, 5):
            mats.append(mat_add(basis[i], basis[j]))
    assert len(mats) == 15

    max_ratio = Fraction(0)
    min_ratio = Fraction(10)
    for M in mats:
        u = [matvec(M, tuple(Fraction(c) for c in a)) for a in arms]
        lhs, rhs = pair_sums(u)
        # Decompose M = D + K
        D = tuple(tuple(M[i][j] if i == j else Fraction(0) for j in range(3)) for i in range(3))
        K = tuple(tuple(M[i][j] if i != j else Fraction(0) for j in range(3)) for i in range(3))
        d2, k2 = frob2(D), frob2(K)
        # With integer arms (|a_i|^2 = 3), sum a_i a_i^T = 4 I, so sum_{i<j} |M(a_i-a_j)|^2 = 16(d+k), RHS = 4(3d+2k)
        assert lhs == 16 * (d2 + k2), f"lhs mismatch: {lhs} vs {16*(d2+k2)}"
        assert rhs == 4 * (3 * d2 + 2 * k2), f"rhs mismatch: {rhs} vs {4*(3*d2+2*k2)}"
        rat = lhs / rhs
        if rat > max_ratio:
            max_ratio = rat
        if rat < min_ratio:
            min_ratio = rat
    print(f"All 15 polarizations exact: LHS=16(d+k), RHS=4(3d+2k); ratio in [{min_ratio}, {max_ratio}] (sharp=2)")
    assert min_ratio == Fraction(4, 3) and max_ratio == Fraction(2, 1)

    # Negative control: drop longitudinal gauge, move arm 0 along itself
    u_free = [(Fraction(1), Fraction(1), Fraction(1))] + [(Fraction(0), Fraction(0), Fraction(0))] * 3
    lhs_f, rhs_f = pair_sums(u_free)
    print(f"Negative control (no longitudinal gauge): LHS={lhs_f}, RHS={rhs_f} (unit-scaled: {lhs_f/3}, {rhs_f})")
    assert lhs_f == 9 and rhs_f == 0


def check_claim_json():
    print("\n=== 2. Structured claim.json direct-coordinate verification & mutations ===")
    with open("problems/kelvin-foam/files/kelvin-moving-lattice/claim.json", "r", encoding="utf-8") as f:
        cl = json.load(f)
    arms = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]

    def parse_q(v):
        return Fraction(v) if isinstance(v, str) else Fraction(v)

    def make_diag_skew_for_dk(d: Fraction, k: Fraction):
        # Use exact rational constructions when possible:
        # For d in {0,2,6}: diag(1,-1,0) -> d=2; diag(1,1,-2) -> d=6.
        # For k in {0, 1/2, 2, 6}: skew with axis (a,b,c) has k = 2*(a^2+b^2+c^2).
        if d == 0:
            D = ((Fraction(0),) * 3,) * 3
        elif d == 2:
            D = ((Fraction(1), Fraction(0), Fraction(0)), (Fraction(0), Fraction(-1), Fraction(0)), (Fraction(0), Fraction(0), Fraction(0)))
        elif d == 6:
            D = ((Fraction(1), Fraction(0), Fraction(0)), (Fraction(0), Fraction(1), Fraction(0)), (Fraction(0), Fraction(0), Fraction(-2)))
        else:
            raise ValueError(f"Unsupported d={d}")
        if k == 0:
            ax = (Fraction(0), Fraction(0), Fraction(0))
        elif k == Fraction(1, 2):
            ax = (Fraction(1, 2), Fraction(0), Fraction(0))
        elif k == 2:
            ax = (Fraction(1), Fraction(0), Fraction(0))
        elif k == 6:
            ax = (Fraction(1), Fraction(1), Fraction(1))
        else:
            raise ValueError(f"Unsupported k={k}")
        K = (
            (Fraction(0), -ax[2], ax[1]),
            (ax[2], Fraction(0), -ax[0]),
            (-ax[1], ax[0], Fraction(0)),
        )
        assert frob2(D) == d and frob2(K) == k
        return mat_add(D, K)

    def eval_expr(expr: str, d: Fraction, k: Fraction, q: Fraction) -> bool:
        return bool(eval(expr, {"__builtins__": {}}, {"d": d, "k": k, "q": q}))

    valid_cases = []
    invalid_count = 0
    for c in cl["cases"]:
        d, k, q = (parse_q(c["inputs"][x]) for x in ("d", "k", "q"))
        in_dom = eval_expr(cl["method"]["domain"], d, k, q)
        if c["kind"] == "invalid":
            assert not in_dom, f"Invalid case {c['name']} unexpectedly in domain"
            invalid_count += 1
            continue
        assert in_dom, f"Valid case {c['name']} out of domain"
        # Check directly from 4-arm coordinates
        M = make_diag_skew_for_dk(d, k)
        u = [matvec(M, tuple(Fraction(x) for x in a)) for a in arms]
        lhs = sum(dot(sub(u[i], u[j]), sub(u[i], u[j])) for i in range(4) for j in range(i + 1, 4))
        rhs = Fraction(0)
        for i in range(4):
            for j in range(i + 1, 4):
                du = sub(u[i], u[j])
                n_ij = cross(arms[i], arms[j])
                pn = dot(du, n_ij)
                rhs += (pn * pn) / dot(n_ij, n_ij)
        direct_ok = (lhs / rhs <= q)
        formula_ok = eval_expr(cl["method"]["expression"], d, k, q)
        assert direct_ok == c["expected"] == formula_ok, f"Case {c['name']} mismatch"
        valid_cases.append((c["name"], d, k, q, c["expected"]))

    print(f"All {len(valid_cases)} valid cases verified directly by coordinates; {invalid_count} invalid cases rejected by domain.")
    killed = 0
    for mut in cl["mutations"]:
        caught_by = [nm for nm, d, k, q, exp in valid_cases if eval_expr(mut["expression"], d, k, q) != exp]
        assert caught_by, f"Mutation not killed: {mut['name']}"
        killed += 1
        print(f"  Mutation killed: '{mut['name']}' by {caught_by[:3]}")
    print(f"Killed {killed}/{len(cl['mutations'])} mutations.")


def check_cell_stress():
    print("\n=== 3. Cell stress / cofactor-determinant second variation & rigid rotation control ===")
    frames = [
        [(Fraction(1), Fraction(0), Fraction(0)), (Fraction(0), Fraction(1), Fraction(0)), (Fraction(0), Fraction(0), Fraction(1))],
        [(Fraction(2, 3), Fraction(-2, 3), Fraction(1, 3)), (Fraction(2, 3), Fraction(1, 3), Fraction(-2, 3)), (Fraction(1, 3), Fraction(2, 3), Fraction(2, 3))],
    ]
    # Verify frame 2 is orthonormal
    for i in range(3):
        for j in range(3):
            assert dot(frames[1][i], frames[1][j]) == (Fraction(1) if i == j else Fraction(0))

    # 8D basis of sl(3)
    sl3 = []
    for i in range(3):
        for j in range(3):
            if i != j:
                M = [[Fraction(0)] * 3 for _ in range(3)]
                M[i][j] = Fraction(1)
                sl3.append(tuple(tuple(r) for r in M))
    sl3.append(((Fraction(1), Fraction(0), Fraction(0)), (Fraction(0), Fraction(-1), Fraction(0)), (Fraction(0), Fraction(0), Fraction(0))))
    sl3.append(((Fraction(1), Fraction(0), Fraction(0)), (Fraction(0), Fraction(1), Fraction(0)), (Fraction(0), Fraction(0), Fraction(-2))))
    assert len(sl3) == 8

    def raw_and_bal_second(normals, A):
        # F = 3, Z = F/3 = 1, balanced total pressure sum p_b = 2F/3 = 2.
        # Compute f(t) = sum_k |cof(I + t A) n_k| - 2 (det(I + t A) - 1) at t = -1, 0, 1
        # Wait: |v(t)| second derivative at t=0 for v(t) = n + t v1 + t^2 v2 is:
        # |v|^2 = 1 + 2 t (n.v1) + t^2 (|v1|^2 + 2 n.v2)
        # d^2/dt^2 |v| = (|v1|^2 + 2 n.v2) - (n.v1)^2.
        I3 = ((Fraction(1), Fraction(0), Fraction(0)), (Fraction(0), Fraction(1), Fraction(0)), (Fraction(0), Fraction(0), Fraction(1)))
        def add_t(t):
            return tuple(tuple(I3[i][j] + t * A[i][j] for j in range(3)) for i in range(3))
        C0, Cp, Cm = cof3(I3), cof3(add_t(Fraction(1))), cof3(add_t(Fraction(-1)))
        raw2 = Fraction(0)
        for n in normals:
            w0 = matvec(C0, n)
            wp = matvec(Cp, n)
            wm = matvec(Cm, n)
            v1 = tuple((wp[i] - wm[i]) / 2 for i in range(3))
            v2 = tuple((wp[i] + wm[i] - 2 * w0[i]) / 2 for i in range(3))
            raw2 += (dot(v1, v1) + 2 * dot(w0, v2)) - dot(w0, v1) ** 2
        # Volume term: -2 * d^2/dt^2 det(I + t A)|_{t=0}
        d0, dp, dm = det3(I3), det3(add_t(Fraction(1))), det3(add_t(Fraction(-1)))
        det2 = dp + dm - 2 * d0
        # Compare with exact symmetric-strain formula from (R2) on 3 orthonormal normals:
        # S = (A + A^T)/2. For sum n_k = 3 orthonormal, sum n_i^2 n_j^2 -> m = 1,
        # so 2 Z (eta_o |S_o|^2 + eta_d |S_d|^2) = |S|^2 + sum_{k} (n_k^T S n_k)^2!
        # Wait: let's check exp(t A) second derivative of sum |cof(e^{tA}) n_k|:
        # Since det(e^{tA}) = 1 for tr(A)=0, cof(e^{tA}) = e^{-t A^T}!
        # So for unit n, d^2/dt^2 |e^{-tA^T} n| = |A^T n|^2 + n^T (A^T)^2 n - (n^T A^T n)^2.
        exp2 = Fraction(0)
        AT = tuple(tuple(A[j][i] for j in range(3)) for i in range(3))
        for n in normals:
            u1 = matvec(AT, n)
            u2 = matvec(AT, u1)
            exp2 += dot(u1, u1) + dot(n, u2) - dot(n, u1) ** 2
        return raw2, raw2 - 2 * det2, exp2

    # 36 polarizations = 8 basis + 28 pairwise sums
    tests = list(sl3) + [mat_add(sl3[i], sl3[j]) for i in range(8) for j in range(i + 1, 8)]
    assert len(tests) == 36
    rot_e3 = ((Fraction(0), Fraction(-1), Fraction(0)), (Fraction(1), Fraction(0), Fraction(0)), (Fraction(0), Fraction(0), Fraction(0)))

    for fi, normals in enumerate(frames):
        for A in tests:
            raw2, bal2, exp2 = raw_and_bal_second(normals, A)
            assert bal2 == exp2, f"Frame {fi} mismatch: {bal2} vs {exp2}"
        # Pure rotation negative control
        raw_r, bal_r, exp_r = raw_and_bal_second(normals, rot_e3)
        print(f"Frame {fi}: 36/36 polarizations match exp(tA); pure rotation raw={raw_r} -> balanced={bal_r} (exp={exp_r})")
        assert raw_r == 4 and bal_r == 0 and exp_r == 0


def check_shear_bounds():
    print("\n=== 4. Exact Fraction shear-cost intervals (bounds.md §§1–4) ===")
    Z_lo = Fraction("7.05111")
    Z_hi = Fraction("7.05113")
    m_lo = Fraction("0.59746")
    m_hi = Fraction("0.72789")
    tau_tot = Fraction("1.101")
    r_star = Fraction(27, 73)
    J_hi = Fraction("3.025") ** 2
    Delta = Z_hi * J_hi / 64 - 1

    # Affine bounds
    ao_lo, ao_hi = Fraction(1, 2) + m_lo / 2, Fraction(1, 2) + m_hi / 2
    ad_lo, ad_hi = Fraction(1, 2) + Fraction(3, 4) * (1 - m_hi), Fraction(1, 2) + Fraction(3, 4) * (1 - m_lo)
    aV = (3 * (Fraction(1, 2) + m_lo / 2) + 2 * (Fraction(1, 2) + Fraction(3, 4) * (1 - m_lo))) / 5
    assert aV == Fraction(4, 5), f"Expected exact 4/5, got {aV}"

    # Relaxed lower bounds (using worst-case m and tau)
    lo_o = Fraction(1, 2) - r_star * m_hi / 2 - tau_tot / (6 * Fraction("0.776") * Z_lo)
    lo_d = Fraction(1, 2) - Fraction(3, 4) * r_star * (1 - m_lo) - tau_tot / (4 * Fraction("1.19") * Z_lo)
    # Voigt lower: m cancels identically; 3/(6*0.776) > 2/(4*1.19)
    assert Fraction(3, 6) / Fraction("0.776") > Fraction(2, 4) / Fraction("1.19")
    lo_V = Fraction(1, 2) - Fraction(3, 10) * r_star - tau_tot / (10 * Fraction("0.776") * Z_lo)

    # Upper bounds: 1/2 + 1/2*(1 - 2 rho x + (1 + Delta) rho^2 x^2) + c_rest * x^2
    # = 1 - rho x + a x^2 -> minimized at x = rho/(2a), value = 1 - rho^2/(4a)
    def B_off(k: Fraction):
        rho = Fraction(7, 8)
        a = Fraction(1, 2) * (1 + Delta) * rho * rho + Fraction("0.0228") + k * Fraction("0.0271")
        x = rho / (2 * a)
        return 1 - rho * rho / (4 * a), x

    def B_diag(k: Fraction):
        assert k > Fraction("0.83")
        rho = Fraction(3, 4)
        a = (Fraction(1, 2) * (1 + Delta) * rho * rho
             + k * Fraction("0.02628") / (k - Fraction("0.83"))
             + k * Fraction("0.02364"))
        x = rho / (2 * a)
        return 1 - rho * rho / (4 * a), x

    ko = Fraction("0.975")
    kd = Fraction("2.061")
    kV = Fraction("1.522")
    bo, xo = B_off(ko)
    bd, xd = B_diag(kd)
    bov, xov = B_off(kV)
    bdv, xdv = B_diag(kV)

    hi_o = bo + tau_tot / (6 * Z_lo * ko)
    hi_d = bd + tau_tot / (4 * Z_lo * kd)
    hi_V = (3 * bov + 2 * bdv + tau_tot / (2 * Z_lo * kV)) / 5

    print(f"Trial scales (floor 8 dp): {floor_dp(xo,8)} {floor_dp(xd,8)} {floor_dp(xov,8)} {floor_dp(xdv,8)}")
    for label, lo, hi, alo, ahi in [
        ("off", lo_o, hi_o, ao_lo, ao_hi),
        ("diagonal", lo_d, hi_d, ad_lo, ad_hi),
        ("Voigt", lo_V, hi_V, aV, aV),
    ]:
        red_lo = 100 * (1 - hi / alo)
        red_hi = 100 * (1 - lo / ahi)
        C_lo, C_hi = Z_lo * lo / 8, Z_hi * hi / 8
        print(f"[{label}]")
        print(f"  eta      = [{floor_dp(lo,6)}, {ceil_dp(hi,6)}]  affine = [{floor_dp(alo,6)}, {ceil_dp(ahi,6)}]")
        print(f"  red (%)  = [{floor_dp(red_lo,4)}, {ceil_dp(red_hi,4)}]")
        print(f"  single C = [{floor_dp(C_lo,6)}, {ceil_dp(C_hi,6)}]  2C = [{floor_dp(2*C_lo,6)}, {ceil_dp(2*C_hi,6)}]  H = [{floor_dp(4*C_lo,6)}, {ceil_dp(4*C_hi,6)}]")

    # Reference numerical points (Jeong Table 2, GavinNull Bloch)
    j_2v = Fraction(2, 5) * (3 * Fraction("0.426904") + 2 * Fraction("0.445100"))
    g_2v = Fraction(2, 5) * (3 * Fraction("0.42686031") + 2 * Fraction("0.44507198"))
    print(f"Ref 2*Voigt: Jeong={floor_dp(j_2v,9)}, GavinNull={floor_dp(g_2v,9)} (both in [{floor_dp(2*Z_lo*lo_V/8,6)}, {ceil_dp(2*Z_hi*hi_V/8,6)}])")
    assert 2 * Z_lo * lo_V / 8 < j_2v < 2 * Z_hi * hi_V / 8
    assert 2 * Z_lo * lo_V / 8 < g_2v < 2 * Z_hi * hi_V / 8


def main():
    t0 = time.perf_counter()
    check_four_arms()
    check_claim_json()
    check_cell_stress()
    check_shear_bounds()
    print(f"\nALL INDEPENDENT CHECKS PASSED in {time.perf_counter() - t0:.3f}s")


if __name__ == "__main__":
    main()
