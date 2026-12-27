#!/usr/bin/env python3
"""Locate the single real root of Q (same construction as verify80.py) and test Q at nonnegative points.
usage: python3 -I qroot.py lower.json"""
import json, sys
from fractions import Fraction as F
from math import comb, factorial, lcm
import sympy as sp

p = [F(c) for c in json.load(open(sys.argv[1]))["p"]]
d = len(p) - 1; M = d + 4
den = 1
for c in p: den = lcm(den, c.denominator)
pc = [int(c * den) for c in p]
Y = sp.symbols("Y")
T = sum(c * factorial(n + 3) * sum(comb(n + 4, 2 * i + 1) * (-1) ** i * Y ** i for i in range((n + 3) // 2 + 1))
        * (1 + Y) ** (M - n - 4) for n, c in enumerate(pc))
Q = sp.Poly(sp.expand(den * (1 - 128 * Y**3) * (1 + Y) ** M - 4096 * Y**6 * T), Y)
print("deg", Q.degree())
iv = Q.intervals()
print("isolating intervals (endpoints as floats):", [(float(a), float(b), m) for (a, b), m in iv])
(a, b), m = iv[0]
r = Q.refine_root(a, b, eps=sp.Rational(1, 10**12))
print("refined:", float(r[0]), float(r[1]))
print("Q(0) > 0:", Q.eval(0) > 0, " sign Q(0) =", sp.sign(Q.eval(0)))
print("Sturm count on [0, oo):", Q.count_roots(0, None))
