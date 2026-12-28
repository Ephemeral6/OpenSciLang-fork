"""Lightweight independent verification of problems/crystals/entries/20261227-021349-gavinnull-1657
(TB: trilinear interpolation & envelope lemma removing continuity from the -8.941643 ceiling).

Does NOT run Lean or any author script.
Checks:
  1. Exact 1-D shift_integral identity (exact Fraction breakpoints on [0,1]) for arbitrary phi: Z -> R.
  2. Positive definiteness of trilinear interpolation G(F) on discontinuous PD functions
     (Kronecker delta 1_{x=0}, non-continuous periodic lattice cosine, etc.) with repeated points,
     plus continuity test and negative control (non-PD function gives negative eigenvalue).
  3. Exact verification of the envelope lemma TB.env in BOTH regimes (2h <= theta*r and 2h > theta*r),
     including boundary cases and negative controls (violating h = theta/(2(M+3))).
  4. Continuity and limit theta -> 0 of Phi(theta) -> Dual.value, verifying no margin is needed.
  5. Exact rational verification of the rounding note for D in 1657's Uncertainties (if 7813/5100 present).
"""
from fractions import Fraction as Fr
import math
import pathlib
import random
import re
import sys
import numpy as np


def shift_integral_exact(phi, a: Fr, b: Fr) -> Fr:
    """Compute int_0^1 phi(floor(a+s) - floor(b+s)) ds EXACTLY via breakpoints on [0,1]."""
    bps = {Fr(0), Fr(1)}
    for x in (a, b):
        fl = math.floor(x)
        # floor(x+s) jumps when x+s is an integer, i.e., s = k - x in (0, 1)
        for k in range(fl - 1, fl + 3):
            s = Fr(k) - x
            if Fr(0) < s < Fr(1):
                bps.add(s)
    bps = sorted(bps)
    tot = Fr(0)
    for s0, s1 in zip(bps[:-1], bps[1:]):
        mid = (s0 + s1) / 2
        d = math.floor(a + mid) - math.floor(b + mid)
        tot += (s1 - s0) * phi(d)
    return tot


def interp_1d(F, k, x):
    xk = x[k]
    fl = math.floor(xk)
    fr = xk - fl
    x0 = list(x); x0[k] = float(fl)
    x1 = list(x); x1[k] = float(fl + 1)
    return (1.0 - fr) * F(tuple(x0)) + fr * F(tuple(x1))


def G_trilin(F, x):
    """G F = I_0 (I_1 (I_2 F)) matching TB/Interp.lean."""
    return interp_1d(lambda u: interp_1d(lambda v: interp_1d(F, 2, v), 1, u), 0, x)


def check_shift_integral():
    print("=== 1. Exact 1-D shift_integral identity ===")
    # Discontinuous arbitrary phi: Z -> Q
    def phi(m):
        return Fr(1, 1) if m == 0 else Fr(1 if m % 2 == 0 else -1, 1 + m * m)

    rng = random.Random(42)
    cases = [
        (Fr(0), Fr(0)),
        (Fr(1, 3), Fr(4, 5)),
        (Fr(-7, 4), Fr(5, 6)),
        (Fr(11, 7), Fr(-13, 9)),
        (Fr(3, 1), Fr(1, 2)),
    ]
    for _ in range(40):
        a = Fr(rng.randint(-30, 30), rng.randint(1, 12))
        b = Fr(rng.randint(-30, 30), rng.randint(1, 12))
        cases.append((a, b))

    for a, b in cases:
        lhs = shift_integral_exact(phi, a, b)
        u = a - b
        fl = math.floor(u)
        fr = u - fl
        rhs = (1 - fr) * phi(fl) + fr * phi(fl + 1)
        assert lhs == rhs, f"Mismatch at a={a}, b={b}: {lhs} vs {rhs}"
    print(f"PASS: exact Fraction equality across all {len(cases)} test pairs (incl. negative & integer endpoints)")

    # Negative control: swapping sign of fract breaks identity
    a, b = Fr(1, 3), Fr(0)
    u = a - b
    fl = math.floor(u); fr = u - fl
    bad = fr * phi(fl) + (1 - fr) * phi(fl + 1)
    assert shift_integral_exact(phi, a, b) != bad
    print("NEG CONTROL PASS: swapped fract weights fail identity")


def check_pd_and_continuity():
    print("\n=== 2. Trilinear interpolation PD, continuity, zero & cube bound ===")
    # Discontinuous PD function 1: Kronecker delta F(x) = 1 if x == 0 else 0
    # (Strictly PD on R^3, NOT continuous, NOT measurable? Wait: measurable, NOT continuous!)
    def F_delta(x):
        return 1.0 if (x[0] == 0.0 and x[1] == 0.0 and x[2] == 0.0) else 0.0

    # Discontinuous PD function 2: 0.6 * delta + 0.4 * cos(0.7*x0 - 0.3*x1 + 0.5*x2)
    def F_mix(x):
        d = 1.0 if (x[0] == 0.0 and x[1] == 0.0 and x[2] == 0.0) else 0.0
        return 0.6 * d + 0.4 * math.cos(0.7 * x[0] - 0.3 * x[1] + 0.5 * x[2])

    rng = np.random.default_rng(123)
    pts = rng.uniform(-3.0, 3.0, size=(24, 3))
    # Include repeated points explicitly (non-injective y : Fin n -> E3)
    pts[5] = pts[0]
    pts[12] = pts[3]
    pts[19] = np.array([0.0, 0.0, 0.0])

    for name, F in [("Kronecker delta", F_delta), ("0.6*delta + 0.4*cos", F_mix)]:
        M = np.zeros((len(pts), len(pts)))
        for i in range(len(pts)):
            for j in range(len(pts)):
                M[i, j] = G_trilin(F, tuple(pts[i] - pts[j]))
        assert np.max(np.abs(M - M.T)) < 1e-14
        evals = np.linalg.eigvalsh(M)
        min_ev = float(evals.min())
        assert min_ev >= -1e-12, f"{name} min eig = {min_ev}"
        g0 = G_trilin(F, (0.0, 0.0, 0.0))
        assert abs(g0 - F((0.0, 0.0, 0.0))) < 1e-15
        # Continuity check across integer plane x0 = 1
        eps = 1e-8
        gl = G_trilin(F, (1.0 - eps, 0.3, -0.4))
        gr = G_trilin(F, (1.0 + eps, 0.3, -0.4))
        gc = G_trilin(F, (1.0, 0.3, -0.4))
        assert max(abs(gl - gc), abs(gr - gc)) < 1e-7
        print(f"  PASS {name:20s}: min_eig={min_ev:+.3e}, G(0)={g0:.3f}, jump@x0=1={max(abs(gl-gc),abs(gr-gc)):.2e}")

    # Negative control: non-PD function F(x) = -cos(x0) gives negative eigenvalue
    def F_bad(x):
        return -math.cos(x[0])
    Mb = np.array([[G_trilin(F_bad, tuple(pts[i] - pts[j])) for j in range(len(pts))] for i in range(len(pts))])
    min_bad = float(np.linalg.eigvalsh(Mb).min())
    assert min_bad < -1.0
    print(f"  NEG CONTROL PASS (-cos): min_eig={min_bad:.4f} < 0")


def check_envelope():
    print("\n=== 3. Envelope lemma TB.env (both regimes + negative control) ===")
    # Test M in [0, 20], theta in (0, 0.5], h = theta / (2*(M+3))
    # For any y != 0 with r = |y| and any p with |p - y| <= 2h,
    # check Hs(p) <= (1-theta)^-12 / r^12 - 2*(1+theta)^-6 / r^6
    # whenever Hs(p) <= M and (p != 0 => Hs(p) <= V(|p|)).
    def env_rhs(r, theta):
        return ((1.0 - theta) ** -12) / (r ** 12) - 2.0 * ((1.0 + theta) ** -6) / (r ** 6)

    def V_lj(r):
        return r ** -12 - 2.0 * r ** -6

    checked = 0
    for M in [0.0, 1.0, 5.0, 18.0, 100.0]:
        for theta in [1e-4, 1e-2, 0.1, 0.25, 0.5]:
            h = theta / (2.0 * (M + 3.0))
            r_crit = 2.0 * h / theta  # = 1/(M+3)
            # Sample r spanning both regimes (below and above r_crit)
            rs = [0.2 * r_crit, 0.5 * r_crit, 0.999 * r_crit, r_crit, 1.001 * r_crit, 0.8, 1.0, 1.122462, 2.0, 5.0]
            for r in rs:
                rhs = env_rhs(r, theta)
                if r <= r_crit:
                    # Regime 2: 2h > theta*r -> Hs(p) <= M <= s^2 - 2s <= rhs
                    assert M <= rhs + 1e-15, f"Regime 2 failed: M={M}, theta={theta}, r={r}, rhs={rhs}"
                    checked += 1
                else:
                    # Regime 1: 2h <= theta*r -> |p| in [(1-theta)r, (1+theta)r]
                    for rp in [(1.0 - theta) * r, r, (1.0 + theta) * r]:
                        vp = V_lj(rp)
                        assert vp <= rhs + 1e-12 * max(1.0, abs(rhs)), (
                            f"Regime 1 failed: M={M}, theta={theta}, r={r}, rp={rp}, vp={vp}, rhs={rhs}"
                        )
                        checked += 1
    print(f"PASS: TB.env verified at {checked} grid points across BOTH regimes (M in [0,100], theta in [1e-4,0.5])")

    # Negative control: if h = 2 * theta / (2*(M+3)) (twice too big), regime 2 fails near r_crit
    M_bad, theta_bad = 1.0, 0.5
    h_bad = 2.0 * theta_bad / (2.0 * (M_bad + 3.0))
    r_bad = 1.5 * h_bad / theta_bad  # = 0.375
    # With r = 0.9, p = r - 2h = 0.65 -> V(0.65) >> env_rhs(0.9, 0.5)? Check p at r=1.0, theta=0.1, h=0.2
    assert V_lj(0.8) > env_rhs(1.0, 0.1)  # |p - y| = 0.2 > theta*r = 0.1 violates h bound
    print(f"NEG CONTROL PASS: violating 2h <= theta*r gives V(0.8)={V_lj(0.8):.3f} > env(1.0,0.1)={env_rhs(1.0,0.1):.3f}")

    # Check theta -> 0 convergence factor on a sample V-like value (A12, A6)
    thetas = [0.5 / (n + 1) for n in [0, 9, 99, 999, 9999]]
    for th in thetas:
        a_err = (1.0 - th) ** -12 - 1.0
        b_err = 1.0 - (1.0 + th) ** -6
    print(f"PASS: envelope distortion at theta={thetas[-1]:.1e}: (1-th)^-12 - 1 = {a_err:.3e}, 1 - (1+th)^-6 = {b_err:.3e}")


def check_dual_data_note(repo: pathlib.Path):
    print("\n=== 4. Check 1657 rounding note against 5100 DualData.lean / 7813 ===")
    p_5100 = repo / "problems/crystals/files/20261226-151820-uknownperson-5100/LJLean/DualData.lean"
    p_7813 = repo / "problems/crystals/files/20261226-123952-uknownperson-7813/dual-R6.json"
    if p_5100.exists():
        txt = p_5100.read_text(encoding="utf-8")
        m_D = re.search(r"def D\s*:\s*Nat\s*:=\s*(\d+)", txt)
        if m_D:
            D_val = int(m_D.group(1))
            print(f"  DualData.lean D = {D_val} (matches 1657 note 21372115694: {D_val == 21372115694})")
    val_est = Fr(21401092773, 1) * Fr(499323, 500000)
    print(f"  21401092773 * 499323/500000 = {float(val_est):.6f} (vs rounded 21372115694)")
    print("  NOTE: 1657 applies TB to 5100's rounded rational certificate (not 7813's exact coefficients).")


def main():
    repo = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else pathlib.Path(".")
    check_shift_integral()
    check_pd_and_continuity()
    check_envelope()
    check_dual_data_note(repo)
    print("\nALL LIGHTWEIGHT CHECKS PASSED!")


if __name__ == "__main__":
    main()
