#!/usr/bin/env python3
"""Independent exact re-check of the lj-fixed-80 lower bound as encoded in 19fa's Data.lean.

usage: python3 -I verify80.py lower.json Data.lean

Own derivation (no code from the records under review):
  h(u) = int_0^inf e^{-k} k^4 p(k) sinc(ku) dk
       = (1/u) sum_n p_n (n+3)! Im[(1+iu)^{n+4}] / (1+u^2)^{n+4}
  den*h(u)*(1+Y)^84 = T(Y),  Y = u^2
  den*V(2u) = den*(1-128 Y^3)/(4096 Y^6)
  (B) h(u) <= V(2u) for u>0  <=>  Q(Y) = den(1-128Y^3)(1+Y)^84 - 4096 Y^6 T(Y) >= 0 for Y>0
  (A) p(k) >= 0 for k >= 0
  bound = -h(0)/2 = -sum_n p_n (n+4)! / 2
Root counting by sympy (Sturm / continued-fraction isolation), exact integers.
"""
import json, re, sys, time
from fractions import Fraction as F
from math import comb, factorial, lcm
import sympy as sp
import mpmath as mp

lower = json.load(open(sys.argv[1]))
txt = open(sys.argv[2], encoding="utf-8").read()
assert F(lower["s"]) == 2
p = [F(c) for c in lower["p"]]
d = len(p) - 1
print("degree of p:", d)

# ---- 1. data conversion
den = 1
for c in p:
    den = lcm(den, c.denominator)
pc = [c * den for c in p]
assert all(c.denominator == 1 for c in pc)
pc = [int(c) for c in pc]
print("den bits:", den.bit_length())

def lean_int(name):
    m = re.search(r"def " + name + r"\s*:[^=]*:=\s*(-?\d+)", txt)
    return int(m.group(1))

def lean_list(name):
    m = re.search(r"def " + name + r"\s*:[^=]*:=\s*\[([^\]]*)\]", txt, re.S)
    return [int(x) for x in m.group(1).replace("\n", " ").split(",") if x.strip()]

den_l, pc_l, q_l = lean_int("den80"), lean_list("pc80"), lean_list("bigQlit")
print("den80 == lcm(denominators):", den_l == den)
print("pc80 == den*p termwise:", pc_l == pc, f"({len(pc_l)} vs {len(pc)} terms)")

# ---- 2. closed form, integer polynomial arithmetic (low degree first)
def padd(a, b):
    n = max(len(a), len(b)); return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]
def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return r
def pbinom(e):  # (1+Y)^e
    return [comb(e, i) for i in range(e + 1)]
def trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0: a.pop()
    return a

M = d + 4  # 84
T = [0]
for n, c in enumerate(pc):
    m = n + 4
    im_over_u = [comb(m, 2 * i + 1) * (-1) ** i for i in range((m - 1) // 2 + 1)]  # Im[(1+iu)^m]/u in Y
    T = padd(T, pmul([c * factorial(m - 1)], pmul(im_over_u, pbinom(M - m))))
Q = padd(pmul([den], pmul([1, 0, 0, -128], pbinom(M))), pmul([0] * 6 + [-4096], T))
Q = trim(Q)
print("deg Q:", len(Q) - 1, " Q == bigQlit:", Q == trim(q_l))

# numeric spot check of the closed form against direct quadrature
mp.mp.dps = 80
pm = [mp.mpf(c.numerator) / c.denominator for c in p]
def h_quad(u):
    f = lambda k: mp.exp(-k) * k**4 * mp.polyval(pm[::-1], k) * mp.sin(k * u) / (k * u)
    return mp.quad(f, mp.linspace(0, 400, 81) + [mp.inf])
def h_closed(u):
    Y = mp.mpf(u) ** 2
    return mp.polyval([mp.mpf(x) for x in T[::-1]], Y) / den / (1 + Y) ** M
for u in ["0.35", "0.5", "0.7"]:
    a, b = h_quad(mp.mpf(u)), h_closed(mp.mpf(u))
    print(f"u={u}: quad={mp.nstr(a, 20)} closed={mp.nstr(b, 20)} rel.diff={mp.nstr(abs(a - b) / abs(b), 3)}")

# ---- 3. nonnegativity
Y, k = sp.symbols("Y k")
def check_nonneg(coeffs, var, label):
    P = sp.Poly(list(reversed(coeffs)), var)
    lc = P.LC()
    cauchy = 1 + max(abs(F(int(c), int(lc))) for c in P.all_coeffs()[1:])
    B = sp.Integer(int(cauchy) + 1)
    t0 = time.time()
    n_sturm = P.count_roots(0, B)
    sqf = sp.degree(sp.gcd(P, P.diff(var))) == 0
    iv = P.intervals()
    nonneg_iv = [(a, b) for (a, b), mult in iv if b >= 0]
    print(f"{label}: deg={P.degree()} value at 0 = {coeffs[0] > 0 and '+' or '-/0'}, LC>0={lc > 0}, "
          f"real roots total={len(iv)}, roots in [0,{B}] (Sturm)={n_sturm}, isolating intervals touching [0,inf)={len(nonneg_iv)}, "
          f"squarefree={sqf}  [{time.time() - t0:.1f}s]")
    return n_sturm, nonneg_iv

check_nonneg(pc, k, "p (A)")
check_nonneg(Q, Y, "Q (B)")

# ---- 4. bound constant
orig = sum(F(c) * factorial(n + 4) for n, c in enumerate(p))
bound = -orig / 2
print("bound = -h(0)/2 =", bound.numerator, "/", bound.denominator)
print("        ~", mp.nstr(mp.mpf(bound.numerator) / bound.denominator, 22))
print("bound >= -9.131675567:", bound >= F(-9131675567, 10**9), "; bound >= -9.131675566:", bound >= F(-9131675566, 10**9))

# ---- 5. negative controls
mp.mp.dps = 50
pk = lambda x: mp.polyval(pm[::-1], x)
grid = [mp.mpf(i) / 20 for i in range(0, 20 * 300)]
kmin = min(grid, key=pk)
print("min of p on grid [0,300):", mp.nstr(pk(kmin), 6), "at k =", mp.nstr(kmin, 6))
# control A: subtract 1.001*min(p) from p -> must create roots in [0,inf)
shift = F(mp.nstr(pk(kmin) * mp.mpf("1.001"), 30))
pc_bad = [pc[0] - int(shift * den)] + pc[1:]
n, _ = check_nonneg(pc_bad, k, "control A: p - 1.001*min p")
# control B: shrink h by factor (1 - 1e-9) -> T * (1 - 1e-9)
for eps in [10**6, 10**9]:
    Qb = padd(pmul([den * eps], pmul([1, 0, 0, -128], pbinom(M))), pmul([0] * 6 + [-4096 * (eps - 1)], T))
    check_nonneg(trim(Qb), Y, f"control B: h*(1-1/{eps})")
# control C: grow h by (1 + 1e-9)
eps = 10**9
Qc = padd(pmul([den * eps], pmul([1, 0, 0, -128], pbinom(M))), pmul([0] * 6 + [-4096 * (eps + 1)], T))
check_nonneg(trim(Qc), Y, f"control C: h*(1+1/{eps})")
