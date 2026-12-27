"""Independent rigorous check of a radial two-point dual certificate.

Measure mu = delta_0 + shell(r0, mass A*r0/q) + nu - rho*1_{|x|<=6},
nu = sum_j C_j r dr on (j/64,(j+1)/64], C_j = 64*256*b_j/q, rho = D/(4*pi*q).
Checks: nu >= 0, exact cost, F(k) = int j0(k|x|) dmu >= 0 for all k >= 0.
Usage: python dual_check.py p1.json [chunks] [workers]
Exact rationals (fractions) + ball arithmetic (python-flint arb).
"""
import json, sys
from fractions import Fraction as Fr
from multiprocessing import Pool

from flint import arb, ctx

ctx.prec = 128

d = json.load(open(sys.argv[1]))
q, A, D = d["q"], d["A"], d["D"]
c = Fr(d["c"])
b = d["blocks"]
assert len(b) == 384 and d["L"] == 256
r0, R = Fr(3, 16), Fr(6)
# negative controls only: CONTROL_B / CONTROL_D rescale ramp heights / ball density
import os
sB, sD = Fr(os.environ.get("CONTROL_B", "1")), Fr(os.environ.get("CONTROL_D", "1"))
if sB != 1 or sD != 1:
    print("CONTROL RUN: ramp heights x", sB, ", ball density x", sD)
D = D * sD
C = [Fr(64 * 256 * bj, q) * sB for bj in b]
l = [Fr(j, 64) for j in range(384)]
u = [Fr(j + 1, 64) for j in range(384)]
shell = Fr(A, q) * r0          # shell mass
rhoV = Fr(D, q)                # rho * 4*pi


def report(name, x):
    print(f"{name} = {float(x):.15g}")


# ---- positivity of nu and support ----
assert all(bj >= 0 for bj in b) and A >= 0 and D > 0
first = min(j for j in range(384) if b[j] > 0)
print("all b_j >= 0; first nonzero block j =", first, "interval", l[first], u[first])


# ---- exact moments int r^(-n) dnu (incl. shell) + outer ball complement term ----
def An(n):
    s = shell * r0 ** (-n)
    for j in range(384):
        if C[j]:
            s += C[j] * (l[j] ** (2 - n) - u[j] ** (2 - n)) / (n - 2)
    return s + rhoV * R ** (3 - n) / (n - 3)


A12, A6 = An(12), An(6)
cost = (A12 / c ** 12 - 2 * A6 / c ** 6) / 2
print("cost exact rational: num digits", len(str(cost.numerator)))
report("cost", cost)
print("-9.115897378 < cost:", cost > Fr(-9115897378, 10 ** 9),
      "; cost <= -9.115897377:", cost <= Fr(-9115897377, 10 ** 9))
geo = Fr(-9115582910, 10 ** 9)
print("geo - cost >= 0.000314467:", geo - cost >= Fr(314467, 10 ** 9))
report("geo - cost", geo - cost)


# ---- moments of mu (even), total variation ----
def M(n2):  # int r^n2 dmu (signed), n2 even >= 0
    s = (1 if n2 == 0 else 0) + shell * r0 ** n2
    for j in range(384):
        if C[j]:
            s += C[j] * (u[j] ** (n2 + 2) - l[j] ** (n2 + 2)) / (n2 + 2)
    return s - rhoV * R ** (n2 + 3) / (n2 + 3)


def Mabs(n2):
    s = (1 if n2 == 0 else 0) + shell * r0 ** n2
    for j in range(384):
        s += C[j] * (u[j] ** (n2 + 2) - l[j] ** (n2 + 2)) / (n2 + 2)
    return s + rhoV * R ** (n2 + 3) / (n2 + 3)


report("F(0)=M0", M(0))
report("M2", M(2))
M2bound = Mabs(2) / 3      # |F''(k)| <= int r^2 |j0''| d|mu| <= Mabs(2)/3
report("global |F''| bound", M2bound)

# jumps of step function C: G(k) = sum_j C_j[cos(k l_j)-cos(k u_j)] = sum_t dC_t cos(k t/64)
dC = [(C[t] if t < 384 else 0) - (C[t - 1] if t > 0 else 0) for t in range(385)]
TV = sum(abs(x) for x in dC)
report("TV", TV)


def tail_ok(K):
    K = Fr(K)
    return 1 - Fr(A, q) / K - TV / K ** 2 - rhoV * (1 + 6 * K) / K ** 3 > 0


K = 1
while not tail_ok(K):
    K += 1
print("high-frequency bound: F(k) > 0 for all k >=", K,
      "(each subtracted term decreases in k)")

# ---- ball versions of data ----
dC_a = [arb(x.numerator) / x.denominator for x in dC]
dC_nz = [x != 0 for x in dC]
shell_a = arb(shell.numerator) / shell.denominator
r0_a = arb(3) / 16
rho_a = arb(rhoV.numerator) / rhoV.denominator
M2b_a = arb(M2bound.numerator) / M2bound.denominator

NSER = 80
ser = [M(2 * n) for n in range(NSER)]
ser_a = [arb(x.numerator) / x.denominator for x in ser]
fact = [arb(1)]
for n in range(1, 2 * NSER + 2):
    fact.append(fact[-1] * n)
MT = Mabs(0)  # total variation mass; |int r^m dmu| <= MT*6^m
MT_a = arb(MT.numerator) / MT.denominator
KSER = Fr(1, 2)


def F_series(k):  # k: arb, 0 <= k <= 1/2; returns (F, F') enclosures
    F = arb(0); Fp = arb(0)
    for n in range(NSER):
        t = ser_a[n] / fact[2 * n + 1]
        F += (-1) ** n * t * k ** (2 * n)
        if n:
            Fp += (-1) ** n * t * 2 * n * k ** (2 * n - 1)
    # tails: sum_{n>=NSER} (6k)^(2n) MT/(2n+1)!, geometric-ratio bound (6k<=3)
    x = 6 * k
    tF = MT_a * x ** (2 * NSER) / fact[2 * NSER + 1] * 2
    tP = MT_a * 6 * 2 * NSER * x ** (2 * NSER - 1) / fact[2 * NSER + 1] * 2
    return F + arb(0, tF.upper()), Fp + arb(0, tP.upper())


def F_closed(k):  # k: arb > 0
    # each cos/sin evaluated separately: repeated complex multiplication by
    # exp(i k/64) (Horner) inflates rectangular ball radii by up to sqrt(2) per step
    th = k / 64
    G = arb(0); Gp = arb(0)
    for t in range(385):
        if dC_nz[t]:
            s, cc = (th * t).sin_cos()
            G += dC_a[t] * cc
            Gp -= dC_a[t] * (t * s)
    Gp = Gp / 64
    s0, c0 = (k * r0_a).sin(), (k * r0_a).cos()
    x = 6 * k
    sx, cx = x.sin(), x.cos()
    B = (sx - x * cx) / x ** 3
    Bp = sx / x ** 2 - 3 * (sx - x * cx) / x ** 4
    F = 1 + shell_a / r0_a * s0 / k + G / k ** 2 - rho_a * 216 * B
    Fp = (shell_a / r0_a * (k * r0_a * c0 - s0) / k ** 2 + Gp / k ** 2
          - 2 * G / k ** 3 - rho_a * 216 * 6 * Bp)
    return F, Fp


def FF(kf):
    k = arb(kf)  # kf is a Python float/Fraction -> exact binary value
    return F_series(k) if kf <= KSER else F_closed(k)


def scan(args):
    a, bnd = args  # certify [a, bnd]
    k = a; steps = 0; fmin = 1e9; kmin = None; hmin = 1e9
    M2f = float(M2b_a.upper())
    while k < bnd:
        F, Fp = FF(k)
        Flo = float(F.lower()); Fph = float(abs(Fp).upper())
        if not Flo > 0:
            return ("FAIL", k, str(F))
        if Flo < fmin:
            fmin, kmin = Flo, k
        h = (-Fph + (Fph * Fph + 1.8 * M2f * Flo) ** 0.5) / M2f
        knext = min(k + h, bnd)
        if not knext > k:
            return ("FAIL-stuck", k, h)
        ha = arb(knext) - arb(k)  # exact difference of two doubles
        # rigorous: F(k+t) >= F(k) - |F'(k)| t - M2 t^2/2 for 0<=t<=ha
        if not (F - abs(Fp) * ha - M2b_a * ha * ha / 2 > 0):
            return ("FAIL-step", k, h)
        hmin = min(hmin, knext - k)
        k = knext
        steps += 1
    return ("ok", a, bnd, steps, fmin, kmin, hmin)


if __name__ == "__main__":
    nch = int(sys.argv[2]) if len(sys.argv) > 2 else 64
    nw = int(sys.argv[3]) if len(sys.argv) > 3 else 16
    edges = [K * i / nch for i in range(nch + 1)]
    edges[-1] = float(K)
    jobs = list(zip(edges[:-1], edges[1:]))
    tot = 0; fmin = 1e9; kmin = None; ok = True
    with Pool(nw) as p:
        for r in p.imap(scan, jobs):
            if r[0] != "ok":
                print("FAILURE", r); ok = False
                continue
            tot += r[3]
            if r[4] < fmin:
                fmin, kmin = r[4], r[5]
    print("chunks covering [0, %d]:" % K, len(jobs), "steps:", tot)
    print("min certified lower bound of F at check points: %.6e at k=%.6f" % (fmin, kmin))
    print("ALL F(k) > 0 on [0, K]:", ok)
