"""Independent pure-stdlib Fraction verification for legacy-f45b4b35517f.

Independently derives and solves two-layer immiscible Newtonian Poiseuille flow
between horizontal parallel plates (y in [-h1, 0] and [0, h2], constant G = -dp/dx > 0)
using exact rational arithmetic (fractions.Fraction), without executing any
upstream/author scripts.
"""

from fractions import Fraction


def solve_twolayer(
    h1: Fraction,
    h2: Fraction,
    mu1: Fraction,
    mu2: Fraction,
    G: Fraction,
    rho1: Fraction,
    rho2: Fraction,
    L: Fraction = Fraction(1),
    p_out: Fraction = Fraction(0),
) -> dict:
    for name, val in [("h1", h1), ("h2", h2), ("mu1", mu1), ("mu2", mu2), ("G", G), ("rho1", rho1), ("rho2", rho2), ("L", L)]:
        if val <= 0:
            raise ValueError(f"{name} must be strictly positive")

    # Closed-form solution from:
    #   u_i(y) = -G/(2*mu_i)*y^2 + A_i*y + B
    #   mu1*A1 = mu2*A2 = tau_0
    #   u1(-h1) = 0 => B = G*h1^2/(2*mu1) + tau_0*h1/mu1
    #   u2(h2)  = 0 => B = G*h2^2/(2*mu2) - tau_0*h2/mu2
    # Solving for tau_0:
    tau_0 = G * (h2 * h2 / mu2 - h1 * h1 / mu1) / (2 * (h1 / mu1 + h2 / mu2))
    A1 = tau_0 / mu1
    A2 = tau_0 / mu2
    B = G * h1 * h1 / (2 * mu1) + A1 * h1
    a1 = -G / (2 * mu1)
    a2 = -G / (2 * mu2)

    def poly_int(coeffs: list[Fraction], lo: Fraction, hi: Fraction) -> Fraction:
        return sum(c * (hi ** (k + 1) - lo ** (k + 1)) / (k + 1) for k, c in enumerate(coeffs))

    def poly_sq(c0: Fraction, c1: Fraction, c2: Fraction) -> list[Fraction]:
        return [c0 * c0, 2 * c0 * c1, c1 * c1 + 2 * c0 * c2, 2 * c1 * c2, c2 * c2]

    # Boundary and interface checks
    u1_bot = a1 * (-h1) ** 2 + A1 * (-h1) + B
    u2_top = a2 * h2**2 + A2 * h2 + B
    u1_0 = B
    u2_0 = a2 * 0 + B
    du1_bot = 2 * a1 * (-h1) + A1
    du2_top = 2 * a2 * h2 + A2
    du1_0 = A1
    du2_0 = A2
    assert u1_bot == 0 and u2_top == 0 and u1_0 == u2_0
    assert mu1 * du1_0 == mu2 * du2_0 == tau_0

    Q1 = poly_int([B, A1, a1], -h1, Fraction(0))
    Q2 = poly_int([B, A2, a2], Fraction(0), h2)
    J1 = rho1 * poly_int(poly_sq(B, A1, a1), -h1, Fraction(0))
    J2 = rho2 * poly_int(poly_sq(B, A2, a2), Fraction(0), h2)

    p_in = p_out + G * L
    f_wall_bot = -L * mu1 * du1_bot
    f_wall_top = L * mu2 * du2_top
    f_int_on_1 = L * mu1 * du1_0
    f_int_on_2 = -L * mu2 * du2_0

    whole = {
        "p_in": p_in * (h1 + h2),
        "p_out": -p_out * (h1 + h2),
        "J_in": J1 + J2,
        "J_out": -(J1 + J2),
        "wall_bot": f_wall_bot,
        "wall_top": f_wall_top,
        "source": Fraction(0),
    }
    layer1 = {
        "p_in": p_in * h1,
        "p_out": -p_out * h1,
        "J_in": J1,
        "J_out": -J1,
        "wall_bot": f_wall_bot,
        "interface": f_int_on_1,
        "source": Fraction(0),
    }
    layer2 = {
        "p_in": p_in * h2,
        "p_out": -p_out * h2,
        "J_in": J2,
        "J_out": -J2,
        "wall_top": f_wall_top,
        "interface": f_int_on_2,
        "source": Fraction(0),
    }
    assert sum(whole.values()) == 0
    assert sum(layer1.values()) == 0
    assert sum(layer2.values()) == 0
    assert f_int_on_1 + f_int_on_2 == 0

    return {
        "profile": {"a1": a1, "A1": A1, "a2": a2, "A2": A2, "B": B, "tau_0": tau_0},
        "Q": Q1 + Q2,
        "J": J1 + J2,
        "whole": whole,
        "layer1": layer1,
        "layer2": layer2,
        "layer1_no_interface": sum(v for k, v in layer1.items() if k != "interface"),
    }


def main() -> None:
    print("== 1. Asymmetric case (L=1 m, p_out=0 Pa) ==")
    r1 = solve_twolayer(Fraction(1), Fraction(2), Fraction(1), Fraction(3), Fraction(6), Fraction(1000), Fraction(1))
    print("  profile:", {k: str(v) for k, v in r1["profile"].items()})
    print(f"  Q={r1['Q']}, J={r1['J']}")
    print("  whole:", {k: str(v) for k, v in r1["whole"].items()}, "sum=", sum(r1["whole"].values()))
    print("  layer1:", {k: str(v) for k, v in r1["layer1"].items()}, "sum=", sum(r1["layer1"].values()))
    print("  layer2:", {k: str(v) for k, v in r1["layer2"].items()}, "sum=", sum(r1["layer2"].values()))
    print("  layer1 residual without interface:", r1["layer1_no_interface"])
    assert r1["profile"]["a1"] == -3 and r1["profile"]["A1"] == Fraction(3, 5)
    assert r1["profile"]["a2"] == -1 and r1["profile"]["A2"] == Fraction(1, 5)
    assert r1["profile"]["B"] == Fraction(18, 5)
    assert r1["Q"] == Fraction(217, 30) and r1["J"] == Fraction(482588, 75)
    assert r1["whole"]["wall_bot"] == Fraction(-33, 5) and r1["whole"]["wall_top"] == Fraction(-57, 5)
    assert r1["layer1"]["interface"] == Fraction(3, 5) and r1["layer1_no_interface"] == Fraction(-3, 5)

    print("\n== 2. Asymmetric case (L=3 m, p_out=2 Pa) ==")
    r1b = solve_twolayer(
        Fraction(1), Fraction(2), Fraction(1), Fraction(3), Fraction(6), Fraction(1000), Fraction(1),
        L=Fraction(3), p_out=Fraction(2),
    )
    print("  whole:", {k: str(v) for k, v in r1b["whole"].items()})
    print("  layer1 interface:", r1b["layer1"]["interface"], "layer2 interface:", r1b["layer2"]["interface"])
    print("  layer1 residual without interface:", r1b["layer1_no_interface"])
    assert r1b["whole"]["p_in"] == 60 and r1b["whole"]["p_out"] == -6
    assert r1b["whole"]["wall_bot"] == Fraction(-99, 5) and r1b["whole"]["wall_top"] == Fraction(-171, 5)
    assert r1b["layer1"]["interface"] == Fraction(9, 5) and r1b["layer1_no_interface"] == Fraction(-9, 5)

    print("\n== 3. Symmetric case (h1=h2=1, mu1=mu2=1, G=2, L=1) ==")
    r2 = solve_twolayer(Fraction(1), Fraction(1), Fraction(1), Fraction(1), Fraction(2), Fraction(1), Fraction(1))
    print("  profile:", {k: str(v) for k, v in r2["profile"].items()})
    print(f"  Q={r2['Q']}, J={r2['J']}, wall_bot={r2['whole']['wall_bot']}, wall_top={r2['whole']['wall_top']}")
    print("  layer1 residual without interface:", r2["layer1_no_interface"])
    assert r2["Q"] == Fraction(4, 3) and r2["J"] == Fraction(16, 15) and r2["layer1_no_interface"] == 0

    print("\n== 4. Asymmetric zero-interface-shear control (h1=1, mu1=1, h2=2, mu2=4, G=4) ==")
    r3 = solve_twolayer(Fraction(1), Fraction(2), Fraction(1), Fraction(4), Fraction(4), Fraction(1), Fraction(1))
    print(f"  tau_0={r3['profile']['tau_0']}, layer1_no_interface={r3['layer1_no_interface']}")
    assert r3["profile"]["tau_0"] == 0 and r3["layer1_no_interface"] == 0

    print("\n== 5. Negative controls (zero inputs rejected) ==")
    for idx in range(8):
        args = [Fraction(1)] * 8
        args[idx] = Fraction(0)
        try:
            solve_twolayer(*args)
            raise AssertionError(f"Expected ValueError for arg {idx}")
        except ValueError:
            pass
    print("  All 8 non-positive input controls raised ValueError")
    print("  ALL INDEPENDENT CHECKS PASSED")


if __name__ == "__main__":
    main()
