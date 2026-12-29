"""Independent verification of pool/20261226-091629-gavinnull-6dae (Chen et al., JMSE 2026, 14(1), 36).

Pure Python standard library (exact Fractions); single-threaded; no author code executed.
Derives shear-layer eigenfrequencies for NN/DD/ND/DN BCs, screens all 30 same-parity
pairs (i, j) with i < j <= 12, computes exact minimum relative tolerances d_min, checks
tolerance windows (+/-0.05 Hz, +/-2%, +/-4%), checks j >= 13 bound, and runs pos/neg controls.
"""
from fractions import Fraction
import math

def d_min_exact(i: int, j: int, a: Fraction, b: Fraction, q_lo: Fraction, q_hi: Fraction) -> Fraction:
    # Feasible iff Q ∩ (I/i) ∩ (J/j) != empty where I=[a(1-d), a(1+d)], J=[b(1-d), b(1+d)]
    return max(
        Fraction(0),
        abs(a * j - b * i) / (a * j + b * i),
        q_lo * i / a - 1,
        q_lo * j / b - 1,
        1 - q_hi * i / a,
        1 - q_hi * j / b,
    )

def feasible(i: int, j: int, I: tuple[Fraction, Fraction], J: tuple[Fraction, Fraction], Q: tuple[Fraction, Fraction]):
    lo = max(Q[0], I[0] / i, J[0] / j)
    hi = min(Q[1], I[1] / i, J[1] / j)
    return (lo <= hi, lo, hi)

def main():
    a, b = Fraction("2.2"), Fraction("4.3")
    Vs_lo, Vs_hi = Fraction(1800), Fraction(1950)
    h_lo, h_hi = Fraction(316), Fraction(616)
    Q = (Vs_lo / (4 * h_hi), Vs_hi / (4 * h_lo))
    print(f"Q = [{Q[0]} , {Q[1]}] = [{float(Q[0]):.6f} , {float(Q[1]):.6f}] Hz")

    print("\n=== [1] Direct inversions & exact center check ===")
    Vs_nom = Fraction(1900)
    print(f"h from F2=2.2 (mode 1): {float(Vs_nom/(2*a)):.4f} m; from F1=4.3 (mode 2): {float(Vs_nom/b):.4f} m")
    print(f"h=440 m, Vs=1900: f1={Vs_nom/880} ({float(Vs_nom/880):.4f} Hz), f2={Vs_nom/440} ({float(Vs_nom/440):.4f} Hz)")
    # Exact centers (d=0)
    exact_hits = []
    for i in range(1, 13):
        for j in range(i + 1, 13):
            if (i % 2) == (j % 2):
                ok, _, _ = feasible(i, j, (a, a), (b, b), Q)
                if ok:
                    exact_hits.append((i, j))
    print(f"Exact centers (2.2, 4.3 Hz) feasible pairs: {exact_hits}")

    print("\n=== [2] Window screening (all 30 same-parity pairs i < j <= 12) ===")
    pairs = [(i, j) for i in range(1, 13) for j in range(i + 1, 13) if (i % 2) == (j % 2)]
    assert len(pairs) == 30
    windows = [
        ("±0.05 Hz", (a - Fraction("0.05"), a + Fraction("0.05")), (b - Fraction("0.05"), b + Fraction("0.05"))),
        ("±2%",      (a * Fraction(49, 50), a * Fraction(51, 50)), (b * Fraction(49, 50), b * Fraction(51, 50))),
        ("±4%",      (a * Fraction(24, 25), a * Fraction(26, 25)), (b * Fraction(24, 25), b * Fraction(26, 25))),
    ]
    for label, I, J in windows:
        hits = []
        for i, j in pairs:
            ok, lo, hi = feasible(i, j, I, J, Q)
            if ok:
                hits.append(((i, j), f"[{float(lo):.6f}, {float(hi):.6f}]"))
        print(f"{label}: {hits}")

    print("\n=== [3] Exact minimum relative tolerance d_min (top 8 smallest) ===")
    ranked = []
    for i, j in pairs:
        dm = d_min_exact(i, j, a, b, Q[0], Q[1])
        # Verify feasibility at dm and infeasibility at dm - 1e-9
        ok_at, _, _ = feasible(i, j, (a * (1 - dm), a * (1 + dm)), (b * (1 - dm), b * (1 + dm)), Q)
        assert ok_at, f"Expected feasible at d_min for {(i,j)}"
        eps = Fraction(1, 10**9)
        if dm > eps:
            ok_below, _, _ = feasible(i, j, (a * (1 - dm + eps), a * (1 + dm - eps)), (b * (1 - dm + eps), b * (1 + dm - eps)), Q)
            assert not ok_below, f"Expected infeasible below d_min for {(i,j)}"
        ranked.append((dm, i, j))
    ranked.sort()
    for dm, i, j in ranked[:8]:
        kind = "NN/DD" if i % 2 == 0 else "ND/DN"
        print(f"  ({i:2d},{j:2d}) [{kind}]: d_min = {dm} = {float(dm)*100:.4f}%")
    print(f"j >= 13 lower bound: 13*q_lo/4.3 - 1 = {float(13*Q[0]/b - 1)*100:.4f}%")

    print("\n=== [4] Positive & negative BC determinant checks ===")
    # NN: sin(kh)=0, DD: sin(kh)=0, ND/DN: cos(kh)=0
    for kh_name, kh in [("pi", math.pi), ("2*pi", 2*math.pi), ("pi/2", math.pi/2), ("3*pi/2", 3*math.pi/2)]:
        print(f"  kh={kh_name:6s}: |sin(kh)|={abs(math.sin(kh)):.2e} (NN/DD), |cos(kh)|={abs(math.cos(kh)):.2e} (ND/DN)")

    # Hypothetical unconstrained thickness check for (4, 8)
    print(f"Unconstrained h for (4,8) at Vs=1900, F2=2.2: {float(2*Vs_nom/a):.2f} m (vs bedrock 870 m)")
    # Positive control: (2,4) with d=4% and unconstrained Q
    ok_pos, _, _ = feasible(4, 8, (a * Fraction(24, 25), a * Fraction(26, 25)), (b * Fraction(24, 25), b * Fraction(26, 25)), (Fraction(0), Fraction(10)))
    print(f"Control (4,8) with unconstrained Q at ±4%: feasible={ok_pos}")
    # Check 20% window (mixed/odd pairs allowed?)
    hits_20 = [(i, j) for i, j in pairs if feasible(i, j, (a * Fraction(4, 5), a * Fraction(6, 5)), (b * Fraction(4, 5), b * Fraction(6, 5)), Q)[0]]
    print(f"±20% window feasible pairs: {hits_20}")

if __name__ == "__main__":
    main()
