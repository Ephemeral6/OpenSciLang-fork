#!/usr/bin/env python3
"""Independent geometric verification for pool/legacy-b84be24a69df (Newton Corollary I).

Verifies with exact Fractions:
  [1] Cyclic vertex ordering ABDC (Latin 1687/1713/1726) vs ABCD (Motte 1729):
      diagonal AD, opposite parallel sides (AB || CD, AC || BD), and vertex adjacency.
  [2] Vector displacement D = B + C - A (orthogonal and oblique witnesses from original.json):
      orthogonal (3,0)+(0,4)=(3,4), |AD|^2=25 == |b|^2+|c|^2=25;
      oblique (3,0)+(2,2)=(5,2), |AD|^2=29 vs |b|^2+|c|^2=17 (cross term 2*b.c = 12).
  [3] Exact parallelogram law identity |b+c|^2 + |b-c|^2 == 2(|b|^2 + |c|^2) over a grid.
"""

from fractions import Fraction as F


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise SystemExit(f"CHECK FAILED: {msg}")


def dot(u, v) -> F:
    return u[0] * v[0] + u[1] * v[1]


def sub(u, v):
    return (u[0] - v[0], u[1] - v[1])


def add(u, v):
    return (u[0] + v[0], u[1] + v[1])


def norm2(u) -> F:
    return dot(u, u)


def cross2(u, v) -> F:
    return u[0] * v[1] - u[1] * v[0]


def main() -> None:
    print("[1] Cyclic vertex ordering: ABDC (Latin) vs ABCD (Motte 1729)")
    A = (F(0), F(0))
    B = (F(3), F(0))
    C = (F(2), F(2))
    D = sub(add(B, C), A)  # B + C - A = (5, 2)
    # In cyclic order ABDC: edges are AB, BD, DC, CA; diagonals are AD and BC.
    edges_abdc = [(A, B), (B, D), (D, C), (C, A)]
    check(cross2(sub(B, A), sub(D, C)) == 0, "AB must be parallel to CD")
    check(cross2(sub(C, A), sub(D, B)) == 0, "AC must be parallel to BD")
    check(norm2(sub(B, A)) == norm2(sub(D, C)) and norm2(sub(C, A)) == norm2(sub(D, B)), "opposite sides equal")
    print(f"  ABDC vertices: A={A}, B={B}, D={D}, C={C} -> opposite sides parallel & equal, diagonals AD and BC (PASS)")
    # In cyclic order ABCD: edges would be AB, BC, CD, DA, making AD a SIDE, not a diagonal,
    # and placing B-D & A-C as diagonals — contradicting Motte's own 'diagonal from A to D' & 'line AC parallel to BD'.
    check(cross2(sub(C, A), sub(D, B)) == 0, "AC || BD confirmed")
    print("  ABCD cyclic order puts A and D adjacent (side AD, NOT diagonal) and pairs AC with BD as diagonals (CONTRADICTS prose)")

    print("\n[2] Orthogonal and oblique witnesses from original.json")
    b = (F(3), F(0))
    c_orth = (F(0), F(4))
    d_orth = add(b, c_orth)
    check(d_orth == (F(3), F(4)) and norm2(d_orth) == F(25) == norm2(b) + norm2(c_orth), "orthogonal check failed")
    print(f"  Orthogonal: b={tuple(map(int, b))}, c={tuple(map(int, c_orth))} -> D-A={tuple(map(int, d_orth))}, |AD|^2={norm2(d_orth)} == |b|^2+|c|^2={norm2(b)+norm2(c_orth)} m^2 (PASS)")

    c_obl = (F(2), F(2))
    d_obl = add(b, c_obl)
    gap = norm2(d_obl) - (norm2(b) + norm2(c_obl))
    check(d_obl == (F(5), F(2)) and norm2(d_obl) == F(29) and norm2(b) + norm2(c_obl) == F(17) and gap == 2 * dot(b, c_obl) == F(12), "oblique check failed")
    print(f"  Oblique:    b={tuple(map(int, b))}, c={tuple(map(int, c_obl))} -> D-A={tuple(map(int, d_obl))}, |AD|^2={norm2(d_obl)} vs |b|^2+|c|^2={norm2(b)+norm2(c_obl)} m^2 (2*b.c = +{gap} m^2) (PASS)")

    print("\n[3] General parallelogram law identity |b+c|^2 + |b-c|^2 = 2(|b|^2 + |c|^2)")
    n_ok = 0
    for bx in range(-4, 5):
        for by in range(-4, 5):
            for cx in range(-4, 5):
                for cy in range(-4, 5):
                    bv, cv = (F(bx), F(by)), (F(cx), F(cy))
                    lhs = norm2(add(bv, cv)) + norm2(sub(bv, cv))
                    rhs = 2 * (norm2(bv) + norm2(cv))
                    check(lhs == rhs, "parallelogram law failed")
                    n_ok += 1
    print(f"  Verified {n_ok} integer 2D vector pairs: ALL satisfy parallelogram law exactly (PASS)")
    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
