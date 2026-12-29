#!/usr/bin/env python3
"""Independent verification for pool/legacy-ef80c2367068 (Einstein 1905 §5, 3c/5 + 3c/5).

Uses four independent exact/symbolic-equivalent routes (pure Python stdlib, zero deps):
  [1] Einstein §5 collinear velocity-addition formula: (u + v) / (1 + uv/c^2).
  [2] 1+1D Lorentz boost matrix multiplication L(v) * L(u) = L(w) with exact Fractions.
  [3] Rapidity addition: w = tanh(atanh(u) + atanh(v)) and exact algebraic identity.
  [4] Lorentz transformation of a uniform worldline x' = u t' into the lab frame.
Also verifies:
  [5] Galilean sum (6/5) vs naive clamp min(u+v, 1) = 1 (error 2/17) vs exact 15/17.
  [6] General rational formula (ps+rq)/(qs+pr), subluminal gap identity
      1 - w = (q-p)(s-r)/(qs+pr) > 0, exhaustive grid q, s <= 30, and boundary/null controls.
"""

from fractions import Fraction as F
import math


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise SystemExit(f"CHECK FAILED: {msg}")


def compose(u: F, v: F) -> F:
    return (u + v) / (1 + u * v)


def main() -> None:
    u = F(3, 5)
    v = F(3, 5)

    print("[1] Einstein §5 collinear formula (c = 1)")
    w_s5 = compose(u, v)
    check(w_s5 == F(15, 17), "expected 15/17")
    print(f"  u = {u}, v = {v} -> (u+v)/(1+uv) = {w_s5} (~{float(w_s5):.10f} c)")

    print("\n[2] 1+1D Lorentz boost matrix multiplication L(v) @ L(u)")
    # For beta = 3/5, gamma = 1/sqrt(1 - 9/25) = 5/4 (exact Pythagorean 3-4-5!)
    gu = F(5, 4)
    gv = F(5, 4)
    check(gu * gu * (1 - u * u) == 1, "gamma(3/5) identity failed")
    # L(beta) = [[gamma, -gamma*beta], [-gamma*beta, gamma]] for active/frame transform
    # Composing two boosts of same sign: L(v)L(u)
    L00 = gv * gu + (gv * v) * (gu * u)
    L01 = gv * (gu * u) + (gv * v) * gu
    L10 = (gv * v) * gu + gv * (gu * u)
    L11 = (gv * v) * (gu * u) + gv * gu
    check(L00 == L11 == F(17, 8) and L01 == L10 == F(15, 8), "boost matrix entries mismatch")
    w_mat = L01 / L00
    check(w_mat == F(15, 17) and L00 * L00 * (1 - w_mat * w_mat) == 1, "Lorentz invariance failed")
    print(f"  gamma_u = gamma_v = {gu}, gamma_comp = {L00}, gamma_comp*beta_comp = {L01}, w = {w_mat}")

    print("\n[3] Rapidity addition tanh(atanh(u) + atanh(v))")
    # Exact algebraic factor: exp(2*phi) = (1+u)/(1-u) = (8/5)/(2/5) = 4
    r_u = (1 + u) / (1 - u)
    r_v = (1 + v) / (1 - v)
    r_w = r_u * r_v
    w_rap_exact = (r_w - 1) / (r_w + 1)
    w_rap_float = math.tanh(math.atanh(float(u)) + math.atanh(float(v)))
    check(r_u == 4 and r_w == 16 and w_rap_exact == F(15, 17), "exact rapidity failed")
    check(abs(w_rap_float - float(w_rap_exact)) < 1e-15, "float rapidity mismatch")
    print(f"  exp(2*phi_u)={r_u}, exp(2*phi_w)={r_w}, exact (r-1)/(r+1)={w_rap_exact}, float={w_rap_float:.16f}")

    print("\n[4] Worldline Lorentz transformation (x' = u t' -> lab frame)")
    # Frame k moves at +v relative to K; particle moves at x' = u t' in k.
    # Inverse Lorentz transform: x = gv (x' + v t'), t = gv (t' + v x')
    t_p = F(5)
    x_p = u * t_p  # 3
    x_lab = gv * (x_p + v * t_p)
    t_lab = gv * (t_p + v * x_p)
    w_wl = x_lab / t_lab
    check(w_wl == F(15, 17), "worldline transform failed")
    print(f"  (x',t')=({x_p},{t_p}) -> (x,t)=({x_lab},{t_lab}) -> x/t = {w_wl}")

    print("\n[5] Galilean sum vs naive clamp min(u+v, 1) vs Einstein §5")
    w_gal = u + v
    w_clamp = min(w_gal, F(1))
    check(w_gal == F(6, 5) and w_clamp == F(1) and w_clamp - w_s5 == F(2, 17), "clamp error mismatch")
    print(f"  Galilean={w_gal} ({float(w_gal):.4f} c, exceeds c by {w_gal-1}); clamp={w_clamp} (error vs exact = +{w_clamp - w_s5} = +{float(w_clamp - w_s5):.6f} c)")

    print("\n[6] Rational formula, subluminal gap identity, exhaustive q,s<=30 grid & controls")
    n_pairs = 0
    for q in range(1, 31):
        for p in range(0, q):
            if math.gcd(p, q) != 1:
                continue
            for s in range(1, 31):
                for r in range(0, s):
                    if math.gcd(r, s) != 1:
                        continue
                    w_f = compose(F(p, q), F(r, s))
                    w_rat = F(p * s + r * q, q * s + p * r)
                    gap = F((q - p) * (s - r), q * s + p * r)
                    check(w_f == w_rat and 1 - w_f == gap and 0 <= w_f < 1, "grid identity failed")
                    n_pairs += 1
    print(f"  Verified {n_pairs} reduced rational pairs (0 <= p/q, r/s < 1, q,s <= 30): ALL subluminal & exact.")

    # Boundary & symmetry controls
    check(compose(F(1, 3), F(1, 3)) == F(3, 5), "1/3 + 1/3 control failed")
    check(compose(F(3, 5), F(-3, 5)) == 0, "anti-parallel null control failed")
    check(compose(F(3, 5), F(0)) == F(3, 5), "identity control failed")
    check(compose(F(1), F(3, 5)) == F(1), "light-speed invariance control failed")
    print("  Controls: 1/3 (+) 1/3 = 3/5; 3/5 (+) (-3/5) = 0; 3/5 (+) 0 = 3/5; 1 (+) 3/5 = 1 (ALL PASS)")
    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
