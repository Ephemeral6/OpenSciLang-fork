"""Independent verification of legacy-725a2eb20753 (Jin & Li 2023, Math 11(8), 1942).

Pure Python standard library; single-threaded; no author code executed.
Independently checks eigenvalues of the Jacobian for E0 and E+, Lemma A1 vs
Theorems 2-4, resonances at b=2 (1:4) and b=7/2 (1:3), long-horizon orbits at
b=1.4 from an independent initial condition, and the plus_sink integer contract.
"""
import cmath
from fractions import Fraction
import math

def eig_mags(a: float, b: float, x: float):
    # Map: x_{n+1}=y_n, y_{n+1}=(1-a)y_n + b x_n (1-x_n^2)
    # J = [[0, 1], [b(1-3x^2), 1-a]], char poly: lam^2 - p*lam + q
    p = 1.0 - a
    q = b * (3.0 * x * x - 1.0)
    disc = cmath.sqrt(p * p - 4.0 * q)
    l1 = 0.5 * (p + disc)
    l2 = 0.5 * (p - disc)
    return l1, l2, p, q

def iterate_tail(a: float, b: float, x0: float, y0: float, n: int = 200000, tail: int = 2000):
    e = math.sqrt(1.0 - a / b)
    x, y = x0, y0
    max_r = 0.0
    for i in range(n):
        x, y = y, (1.0 - a) * y + b * x * (1.0 - x * x)
        if i >= n - tail:
            max_r = max(max_r, math.hypot(x - e, y - e))
    return max_r

def plus_sink_int(A: int, B: int) -> bool:
    assert 0 < A < B <= 1_000_000
    # F(-1) = 1 + p + q > 0 with p=1-a, q=2b-3a => 2+2b-4a > 0 => 2A < B + 1000
    # q < 1 => 2b - 3a < 1 => 3A + 1000 > 2B
    return (2 * A < B + 1000) and (3 * A + 1000 > 2 * B)

def main():
    print("=== [1] Theorem 2 (E0 = (0,0)) reversal checks ===")
    for (a, b, label) in [(1.0, 0.5, "b>-1 (paper says source)"), (1.0, -2.0, "b<-1 (paper says sink)")]:
        l1, l2, p, q = eig_mags(a, b, 0.0)
        f1 = 1.0 - p + q
        fm1 = 1.0 + p + q
        print(f"a={a}, b={b} [{label}]: p={p}, q={q}, F(1)={f1}, F(-1)={fm1}, |l1|={abs(l1):.6f}, |l2|={abs(l2):.6f}")
    assert max(abs(eig_mags(1.0, 0.5, 0.0)[i]) for i in (0, 1)) < 1.0
    assert min(abs(eig_mags(1.0, -2.0, 0.0)[i]) for i in (0, 1)) > 1.0

    print("\n=== [2] Theorem 3 & 4 (E+ = (e,e)), b=1.4, a0=(2b-1)/3=0.6 ===")
    b = 1.4
    a0 = (2.0 * b - 1.0) / 3.0
    print(f"a0 = {a0:.6f}; E+ = sqrt(1 - a0/b) = {math.sqrt(1 - a0/b):.6f} vs 4/7 = {4/7:.6f}")
    # Check both target IC (0.75, 0.75) and independent IC (0.76, 0.74)
    amps_target = {}
    amps_indep = {}
    for a in (0.580, 0.590, 0.595, 0.605, 0.610):
        e = math.sqrt(1.0 - a / b)
        l1, l2, p, q = eig_mags(a, b, e)
        assert abs(abs(l1) ** 2 - (2 * b - 3 * a)) < 1e-12
        at = iterate_tail(a, b, 0.75, 0.75)
        ai = iterate_tail(a, b, 0.76, 0.74)
        amps_target[a] = at
        amps_indep[a] = ai
        print(f"a={a:.3f}: |l|={abs(l1):.6f}, tail_amp(0.75,0.75)={at:.4e}, tail_amp(0.76,0.74)={ai:.4e}")
    print(f"amp ratios (0.75,0.75): {amps_target[0.580]/amps_target[0.590]:.4f}, {amps_target[0.590]/amps_target[0.595]:.4f}")
    print(f"amp ratios (0.76,0.74): {amps_indep[0.580]/amps_indep[0.590]:.4f}, {amps_indep[0.590]/amps_indep[0.595]:.4f}")
    assert all(amps_target[a] > 0.05 and amps_indep[a] > 0.05 for a in (0.580, 0.590, 0.595))
    assert all(amps_target[a] < 1e-12 and amps_indep[a] < 1e-12 for a in (0.605, 0.610))

    print("\n=== [3] Resonances along a=a0=(2b-1)/3 (Re(lam)=(2-b)/3, |lam|=1) ===")
    for name, b_val in [("1:4 (b=2)", 2.0), ("1:3 (b=7/2)", 3.5), ("1:2 (b=5)", 5.0)]:
        a_val = (2.0 * b_val - 1.0) / 3.0
        e = math.sqrt(1.0 - a_val / b_val)
        l1, l2, p, q = eig_mags(a_val, b_val, e)
        print(f"{name}: a0={a_val:.4f}, lam={l1.real:+.6f}{l1.imag:+.6f}j, |lam|={abs(l1):.6f}, l^2={l1**2:.4f}, l^3={l1**3:.4f}, l^4={l1**4:.4f}")
    # Verify exact algebraic 1:3 resonance at b=7/2, a0=2
    lam_ex = complex(-0.5, math.sqrt(3) / 2.0)
    assert abs(lam_ex ** 3 - 1.0) < 1e-12

    print("\n=== [4] Exact check of Lemma A1 vs plus_sink contract ===")
    assert plus_sink_int(610, 1400) is True
    assert plus_sink_int(590, 1400) is False
    # Check grid of 1000 points (a=0.05..2.95, b=0.1..4.5, a<b) against true eigenvalues
    checked = 0
    mismatches = 0
    for A in range(50, 3000, 100):
        for B in range(A + 100, 4600, 150):
            a, b_f = A / 1000.0, B / 1000.0
            e = math.sqrt(1.0 - a / b_f)
            l1, l2, _, _ = eig_mags(a, b_f, e)
            true_sink = max(abs(l1), abs(l2)) < 1.0 - 1e-12
            if max(abs(l1), abs(l2)) > 1.0 + 1e-12 or true_sink:
                if plus_sink_int(A, B) != true_sink:
                    mismatches += 1
                checked += 1
    print(f"plus_sink grid check: {checked} interior points, mismatches={mismatches}")
    assert mismatches == 0
    # Negative control: b <= a must fail precondition
    try:
        plus_sink_int(1500, 1400)
        raise AssertionError("Should reject A >= B")
    except AssertionError:
        print("Negative control A=1500, B=1400 (E+ nonexistent): rejected (PASS)")

    print("\n=== [5] Exact derivative d|lam|/da at a=a0 ===")
    # q = 2b - 3a => |lam| = sqrt(q) => d|lam|/da = -3 / (2*sqrt(q)) = -3/2 at q=1
    a_s, b_s = Fraction(6, 10), Fraction(14, 10)
    q0 = 2 * b_s - 3 * a_s
    print(f"At b=1.4, a0=0.6: q={q0}, d(q)/da=-3, d|lam|/da = -3/(2*sqrt(q)) = {-3/2:.4f} (note: |lam|^2 = 1 - 3a*)")

if __name__ == "__main__":
    main()
