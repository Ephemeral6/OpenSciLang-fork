#!/usr/bin/env python3
"""Independent verification of legacy-53fa449cd8ce (multiplicative collinear velocity
representation, closing rate vs relative speed, non-collinear non-commutativity /
non-associativity, and cos vs sin denominator in §5).

Pure Python standard library (fractions, math), single-threaded, zero local paths.
"""

from fractions import Fraction as F
import math


def comp(a, b):
    return (a + b) / (1 + a * b)


def D(a):
    return (1 + a) / (1 - a)


def invD(d):
    return (d - 1) / (d + 1)


def exact_sqrt_frac(q):
    n, d = q.numerator, q.denominator
    rn, rd = math.isqrt(n), math.isqrt(d)
    if rn * rn != n or rd * rd != d:
        raise ValueError(f"Not a rational square: {q}")
    return F(rn, rd)


def gamma(u):
    return exact_sqrt_frac(F(1, 1) / (1 - u[0] * u[0] - u[1] * u[1]))


def einstein_add(u, s):
    g = gamma(u)
    dot = u[0] * s[0] + u[1] * s[1]
    k = g / (1 + g) * dot
    return ((u[0] + s[0] / g + k * u[0]) / (1 + dot), (u[1] + s[1] / g + k * u[1]) / (1 + dot))


def U2(a, b, c_ang, s_ang, use_sin_den):
    den = 1 + a * b * (s_ang if use_sin_den else c_ang)
    return (a * a + b * b + 2 * a * b * c_ang - (a * b * s_ang) ** 2) / (den * den)


def main():
    print("=== A. MULTIPLICATIVE REPRESENTATION D(a) = (1+a)/(1-a) ===")
    # Algebraic proof check on dense rational grid (and exact formula check)
    # D(comp(a,b)) = (1+a+b+ab)/(1-a-b+ab) = ((1+a)(1+b))/((1-a)(1-b)) = D(a)*D(b)
    grid = [F(p, q) for q in (2, 3, 4, 5) for p in range(-q + 1, q)]
    hom_ok = all(D(comp(a, b)) == D(a) * D(b) and invD(D(a)) == a for a in grid for b in grid)
    print(f"  Homomorphism D(a⊕b)=D(a)D(b) & invD(D(a))=a on {len(grid)}^2={len(grid)**2} pairs: {hom_ok}")
    a = F(3, 5)
    print(f"  a=3/5: D(a)={D(a)}, D(a)^2={D(a)**2}, invD(D^2)={invD(D(a)**2)}, comp(a,a)={comp(a,a)}")
    x, y, z = F(1, 2), F(1, 3), F(1, 4)
    print(f"  Assoc (1/2,1/3,1/4): (x⊕y)⊕z={comp(comp(x,y),z)}, x⊕(y⊕z)={comp(x,comp(y,z))}, x+y+z={x+y+z}, Dprod={D(x)*D(y)*D(z)}, invD={invD(D(x)*D(y)*D(z))}")
    print(f"  Inverse (3/5, -3/5): comp={comp(a, -a)}, D(-a)={D(-a)}, 1/D(a)={1/D(a)}")

    print("\n=== B. SEPARATION DERIVATIVE, CLOSING RATE, AND RELATIVE VELOCITY ===")
    def closing_rate(xp, xq, vp, vq):
        if xp == xq or abs(vp) >= 1 or abs(vq) >= 1:
            raise ValueError("distinct positions and subluminal speeds required")
        d_prime = (vq - vp) if xp < xq else (vp - vq)
        return d_prime, -d_prime

    for desc, args in [
        ("xP<xQ, +3/5, -3/5", (0, 1, F(3, 5), F(-3, 5))),
        ("xP<xQ, +3/5, +3/5", (0, 1, F(3, 5), F(3, 5))),
        ("xP>xQ, +3/5, -3/5", (1, 0, F(3, 5), F(-3, 5))),
        ("xP>xQ, -3/5, +3/5", (1, 0, F(-3, 5), F(3, 5))),
    ]:
        dp, cr = closing_rate(*args)
        print(f"  {desc}: d'={dp}, closing_rate={cr}")
    v_rel = (F(-3, 5) - F(3, 5)) / (1 - F(3, 5) * F(-3, 5))
    print(f"  Q in P rest frame: v_rel={v_rel}, speed={abs(v_rel)}")
    rej_ok = 0
    for bad in [(0, 0, a, -a), (0, 1, F(1), a), (0, 1, a, F(-1))]:
        try:
            closing_rate(*bad)
        except ValueError:
            rej_ok += 1
    print(f"  Boundary rejections passed: {rej_ok}/3")

    print("\n=== C. NON-COLLINEAR ORDER & NON-ASSOCIATIVITY ===")
    v, w = F(3, 5), F(5, 13)
    r1 = (v, w * exact_sqrt_frac(1 - v * v))
    r2 = (v * exact_sqrt_frac(1 - w * w), w)
    n2 = lambda p: p[0] * p[0] + p[1] * p[1]
    cross = r1[0] * r2[1] - r1[1] * r2[0]
    dot = r1[0] * r2[0] + r1[1] * r2[1]
    ang_deg = math.degrees(math.atan2(float(cross), float(dot)))
    print(f"  r1={r1}, r2={r2}, |r1|^2={n2(r1)}, |r2|^2={n2(r2)}, v^2+w^2-v^2w^2={v*v+w*w-v*v*w*w}, classic |v+w|^2={n2((v,w))}")
    print(f"  cross={cross}, angle_deg={ang_deg:.12f}")
    print(f"  einstein_add matches r1, r2: {einstein_add((v, F(0)), (F(0), w)) == r1}, {einstein_add((F(0), w), (v, F(0))) == r2}")
    p, q, s = (F(3, 5), F(0)), (F(0), F(3, 5)), (F(0), F(-3, 5))
    L = einstein_add(einstein_add(p, q), s)
    R = einstein_add(p, einstein_add(q, s))
    print(f"  (p⊕q)⊕s={L} (|.|^2={n2(L)}) vs p⊕(q⊕s)={R} (|.|^2={n2(R)}), equal={L == R}")

    print("\n=== D. §5 GENERAL FORMULA: cos α vs sin α DENOMINATOR SCAN ===")
    print(f"  alpha=0, a=b=3/5: cos U^2={U2(a,a,1,0,False)}, sin U^2={U2(a,a,1,0,True)}")
    vals_distinct = sorted({F(p_, q_) for q_ in range(2, 13) for p_ in range(1, q_)})
    vals_raw = [F(p_, q_) for q_ in range(2, 13) for p_ in range(1, q_)]
    angs = [(F(1), F(0)), (F(0), F(1)), (F(3, 5), F(4, 5)), (F(-3, 5), F(4, 5)), (F(-1), F(0))]
    for name, vs in (("distinct", vals_distinct), ("raw", vals_raw)):
        for use_sin in (False, True):
            per = [sum(1 for a_ in vs for b_ in vs if U2(a_, b_, ca, sa, use_sin) >= 1) for ca, sa in angs]
            print(f"  {name} (n={len(vs)}, total={len(vs)**2*5}) {'sin' if use_sin else 'cos'}: ge1={sum(per)}, per_ang={per}")
    worst = max((U2(a_, b_, ca, sa, True), a_, b_, ca) for a_ in vals_distinct for b_ in vals_distinct for ca, sa in angs)
    print(f"  worst sin case: U^2={worst[0]}, a={worst[1]}, b={worst[2]}, cos={worst[3]}")
    sum_ge1 = sum(1 for a_ in vals_distinct for b_ in vals_distinct if a_ + b_ >= 1)
    print(f"  distinct a+b>=1 count: {sum_ge1}")
    print("\nALL INDEPENDENT CHECKS COMPLETE")


if __name__ == "__main__":
    main()
