import math
import time
import numpy as np
from scipy.linalg import expm
import sympy as sp


def sym_checks():
    print("=== PART 1: Symbolic derivations (SymPy) ===")
    u, h, D, k, m, r, g = sp.symbols("u h D k m r g", positive=True)
    R = sp.Function("R")(h)
    Sf = k * u**r * R**m
    lhs = sp.diff(Sf, u) ** 2
    rhs = (D / g) * sp.diff(Sf, h) ** 2
    F = u / sp.sqrt(g * D)
    V2 = (m / r * F * sp.diff(R, h) * D / R) ** 2
    eq_diff = sp.simplify(rhs / lhs - V2)
    print(f"  eq(62) vs eq(63)/(74) diff = {eq_diff}")
    assert eq_diff == 0

    B, z, F_, hh = sp.symbols("B z F h", positive=True)
    for name, A_, T_, P_ in [
        ("rect", B * hh, B, B + 2 * hh),
        ("tri", z * hh**2, 2 * z * hh, 2 * hh * sp.sqrt(1 + z**2)),
        ("trap", (B + z * hh) * hh, B + 2 * z * hh, B + 2 * hh * sp.sqrt(1 + z**2)),
    ]:
        Rr = A_ / P_
        Dd = A_ / T_
        Vm = sp.simplify(sp.Rational(2, 3) * F_ * sp.diff(Rr, hh) * Dd / Rr)
        Fcrit_m = sp.simplify(sp.solve(sp.Eq(Vm, 1), F_)[0])
        print(f"  {name} Manning: V={Vm} | F_crit={Fcrit_m}")
        if name == "rect":
            d_m = sp.simplify(Fcrit_m - (sp.Rational(3, 2) + 3 * hh / B))
            assert d_m == 0
            Vc = sp.simplify(sp.Rational(1, 2) * F_ * sp.diff(Rr, hh) * Dd / Rr)
            Fcrit_c = sp.simplify(sp.solve(sp.Eq(Vc, 1), F_)[0])
            print(f"    rect Manning diff from (3/2+3h/B) = {d_m}")
            print(f"    rect Chezy F_crit = {Fcrit_c}")
            print(f"    rect Manning limit h->0+ = {sp.limit(Fcrit_m, hh, 0, '+')}")
            print(f"    rect Manning limit h->oo = {sp.limit(Fcrit_m, hh, sp.oo)}")
            # Also verify equivalence with integer form 4 u^2 B^2 > 9 g h (B+2h)^2
            V_phys = sp.simplify(Vm.subs(F_, u / sp.sqrt(g * hh)))
            int_diff = sp.simplify((2 * u * B) ** 2 - (3 * sp.sqrt(g * hh) * (B + 2 * hh)) ** 2 * 1)
            sq_eq = sp.simplify(V_phys**2 - (2 * u * B) ** 2 / (9 * g * hh * (B + 2 * hh) ** 2))
            print(f"    rect V^2 - 4u^2B^2/(9gh(B+2h)^2) = {sq_eq}")
            assert sq_eq == 0
        if name == "tri":
            assert sp.simplify(Fcrit_m - 3) == 0
        if name == "trap":
            fz = Fcrit_m.subs(z, 1)
            print(f"    trap z=1 limits: h->0+ = {sp.limit(fz, hh, 0, '+')}, h->oo = {sp.limit(fz, hh, sp.oo)}")

    # Symmetrizer check: H = diag(g, D), M0 = [[u, D], [g, u]]
    u0, D0, g0, a0, b0 = sp.symbols("u0 D0 g0 alpha beta", positive=True)
    H = sp.diag(g0, D0)
    M0 = sp.Matrix([[u0, D0], [g0, u0]])
    HM0 = H * M0
    print(f"  Symmetrizer H*M0 symmetric? {HM0 == HM0.T}  entries={HM0.tolist()}")
    assert HM0 == HM0.T


def sf_derivs(u: float, h: float, B: float, n: float):
    A = B * h
    P = B + 2.0 * h
    R = A / P
    dR_dh = (B * B) / (P * P)
    k, r, m = n * n, 2.0, -4.0 / 3.0
    Sf = k * (u**r) * (R**m)
    dSf_du = k * r * (u ** (r - 1.0)) * (R**m) if u != 0.0 else 0.0
    dSf_dh = m * Sf * dR_dh / R
    return Sf, dSf_du, dSf_dh


def linear_checks():
    print("\n=== PART 2: Eigenvalues, scipy.linalg.expm & energy bound ===")
    g = 9.81
    B = 10.0
    n = 0.03
    ws = [1e-2, 1e-1, 1.0, 10.0, 100.0, 1e3, 1e4]
    print("  6-state scan (rect Manning, n=0.03, B=10 m):")
    for uu, h0 in [(0.0, 1.0), (1.0, 1.0), (4.0, 0.5), (6.0, 0.5), (8.0, 1.0), (12.0, 1.0)]:
        _, du, dh = sf_derivs(uu, h0, B, n)
        alpha = -g * dh
        beta = g * du
        eq62 = (du * du) < (h0 / g) * (dh * dh)
        V = (2.0 / 3.0) * (uu / math.sqrt(g * h0)) * B / (B + 2.0 * h0)
        M0 = np.array([[uu, h0], [g, uu]], dtype=complex)
        N0 = np.array([[0.0, 0.0], [-alpha, beta]], dtype=complex)
        min_re = min(np.min(np.linalg.eigvals(-(1j * w * M0 + N0)).real) for w in ws)
        min_re_pos = min(np.min(np.linalg.eigvals((1j * w * M0 + N0)).real) for w in ws)
        # Note author's eq (21) uses + (i w M0 + N0)
        assert (min_re_pos < 0.0) == eq62 or (uu == 0.0 and not eq62)
        print(f"    u={uu:4.1f} h={h0:.1f} F={uu/math.sqrt(g*h0):.4f} V={V:.4f} eq62={str(eq62):5s} "
              f"minRe(iwM0+N0)={min_re_pos:.6g}")

    # u=12, h=1 detailed expm check & symmetrized energy bound
    uu, h0 = 12.0, 1.0
    _, du, dh = sf_derivs(uu, h0, B, n)
    alpha = -g * dh
    beta = g * du
    M0 = np.array([[uu, h0], [g, uu]], dtype=complex)
    N0 = np.array([[0.0, 0.0], [-alpha, beta]], dtype=complex)
    Hsqrt = np.diag([math.sqrt(g), math.sqrt(h0)])
    Hinv = np.diag([1.0 / math.sqrt(g), 1.0 / math.sqrt(h0)])
    N_sym = Hsqrt @ N0 @ Hinv
    sym_bound_rate = float(np.linalg.svd(N_sym, compute_uv=False)[0])
    # Wait: symmetric part of -N_sym controls exact d||Z||^2/dt!
    S_neg = -0.5 * (N_sym + N_sym.T)
    sharp_rate = float(np.max(np.linalg.eigvalsh(S_neg)))
    print(f"\n  u=12 m/s, h=1 m, t=1 s (author sign A = i*w*M0 + N0, propagator exp(-A*t)):")
    hf_limit = 0.5 * beta - 0.5 * alpha * math.sqrt(h0 / g)
    print(f"    alpha={alpha:.10f} beta={beta:.10f}")
    print(f"    predicted high-w minRe(iwM0+N0) = {hf_limit:.12f} s^-1")
    print(f"    ||H^(1/2) N0 H^(-1/2)||_2 = {sym_bound_rate:.8f} -> exp(t*||.||)={math.exp(sym_bound_rate):.6f}")
    print(f"    sharp max_eig(-sym(N_sym)) = {sharp_rate:.8f} -> exp(t*rate)={math.exp(sharp_rate):.6f}")
    max_opnorm = 0.0
    for w in [1e0, 1e2, 1e4, 1e6, 1e8]:
        A = 1j * w * M0 + N0
        ev = np.linalg.eigvals(A)
        min_re_w = float(np.min(ev.real))
        E = expm(-A * 1.0)
        E_z = Hsqrt @ E @ Hinv
        opn = float(np.linalg.svd(E, compute_uv=False)[0])
        opn_z = float(np.linalg.svd(E_z, compute_uv=False)[0])
        max_opnorm = max(max_opnorm, opn)
        assert opn_z <= math.exp(sym_bound_rate) + 1e-12
        print(f"    w={w:<7g} minRe={min_re_w:.9f}  ||exp(-At)||_2={opn:.6f}  ||Z-prop||_2={opn_z:.6f}")
    print(f"    sample max ||exp(-At)||_2 = {max_opnorm:.6f}")

    # Negative control: initial h'=0, u'=sin(k x) -> Fourier Y(0)=[0, 1], eq(20) gives d_t h' = -D d_x u' != 0
    k_mode = 1.0
    t_small = 1e-3
    E_neg = expm(-(1j * k_mode * M0 + N0) * t_small)
    y_neg = E_neg @ np.array([0.0, 1.0], dtype=complex)
    print(f"\n  NEGATIVE CONTROL (componentwise literal eq.22): Y(0)=[0,1], k=1, t=1e-3 -> "
          f"|h'(t)|={abs(y_neg[0]):.6e} (expected ~D*k*t={h0*k_mode*t_small:.6e} > 0, so K1*||h'(0)||=0 fails)")


def integer_and_sensitivity_checks():
    print("\n=== PART 3: Integer predicate, rejections & g sensitivity ===")
    cases = [
        (0, 1000, 10000, False),
        (1000, 1000, 10000, False),
        (12000, 1000, 10000, True),
        (3654, 500, 10000, False),
        (3655, 500, 10000, True),
        (148, 1, 10000, False),
        (149, 1, 10000, True),
        (65535, 2**32 - 1, 2**32 - 1, False),
    ]
    for ui, hi, bi, exp in cases:
        lhs = 4 * ui * ui * bi * bi
        rhs = 9 * 9810 * hi * (bi + 2 * hi) ** 2
        got = lhs > rhs
        V = (2.0 / 3.0) * (ui / 1000.0) / math.sqrt(9.81 * hi / 1000.0) * bi / (bi + 2 * hi)
        bits = max(lhs.bit_length(), rhs.bit_length())
        assert got == exp
        assert bits <= 128
        print(f"  u={ui:5d} h={hi:10d} B={bi:10d} pred={str(got):5s} V={V:.8f} max_bits={bits}")

    # g sensitivity check: g = 9.80665 vs 9.81 around threshold h=500, B=10000
    print("  g-sensitivity (h=500 mm, B=10000 mm):")
    for ui in [3653, 3654, 3655]:
        v_981 = (2.0 / 3.0) * (ui / 1000.0) / math.sqrt(9.81 * 0.5) * 10.0 / 11.0
        v_std = (2.0 / 3.0) * (ui / 1000.0) / math.sqrt(9.80665 * 0.5) * 10.0 / 11.0
        print(f"    u={ui} mm/s: V(9.81)={v_981:.8f} ({v_981>1}) | V(9.80665)={v_std:.8f} ({v_std>1})")

    # Rejections (strict domain h>0, B>0, n>0, u>=0)
    def checked_v(u, h, B, n):
        if not (h > 0 and B > 0 and n > 0 and u >= 0):
            raise ValueError("out of domain")
        return (2.0 / 3.0) * (u / math.sqrt(9.81 * h)) * B / (B + 2.0 * h)

    for bad in [(1.0, 0.0, 10.0, 0.03), (1.0, -0.1, 10.0, 0.03), (1.0, 1.0, 0.0, 0.03), (-1.0, 1.0, 10.0, 0.03)]:
        try:
            checked_v(*bad)
            raise AssertionError(f"Should have rejected {bad}")
        except ValueError as e:
            print(f"  rejected {bad}: {e}")


if __name__ == "__main__":
    t0 = time.perf_counter()
    sym_checks()
    linear_checks()
    integer_and_sensitivity_checks()
    print(f"\nElapsed: {time.perf_counter() - t0:.2f} s")
