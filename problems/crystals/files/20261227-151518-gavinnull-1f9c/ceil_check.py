"""Independent recomputation of the two-point dual ceilings (v4043bc).

Reads dual-R5.json (crystal-two-point-limit) and dual-R6.json (7813) and computes,
with exact rationals, A_n = sum w_i r_i^-n + tau R^(3-n)/(n-3) and
  E(lam=c=1)  = (A12 - 2 A6)/2
  E(lam, c*)  = -lam A6^2 / (2 A12)   (c^6 = A12/A6)
then a non-rigorous scan of 1 + lam*(F(k) - 1) on k in (0, 360] (step 0.02)
with F(k) = 1 + sum w sinc(k r) - tau (sin kR - kR cos kR)/k^3, and negative controls.
Usage: python ceil_check.py dual-R5.json dual-R6.json
"""
import json, sys
from fractions import Fraction as Q
import mpmath as mp

mp.mp.dps = 40


def load_r5(path):
    d = json.load(open(path))
    S = [(Q(r), Q(w)) for r, w in d["shells"]]
    return S, Q(d["R"]), Q(d["tau"])


def load_r6(path):
    d = json.load(open(path))
    den = d["common_denominator"]
    S = [(Q(a, den), Q(b, den)) for a, b in
         zip(d["shell_radius_numerators"], d["shell_weight_numerators"])]
    return S, Q(d["R"]), Q(d["D_numerator"], den)


def A(S, R, tau, n):
    return sum(w / r ** n for r, w in S) + tau * R ** (3 - n) / (n - 3)


def ceil12(x):
    # round a Fraction up to 12 decimals
    s = 10 ** 12
    num = x * s
    up = -((-num.numerator) // num.denominator)
    return up / Q(s)


def F(S, R, tau, k):
    k = mp.mpf(k)
    t = 1 + sum(mp.mpf(w.numerator) / w.denominator * mp.sinc(k * mp.mpf(r.numerator) / r.denominator)
                for r, w in S)
    Rm = mp.mpf(R.numerator) / R.denominator
    return t - mp.mpf(tau.numerator) / tau.denominator * (mp.sin(k * Rm) - k * Rm * mp.cos(k * Rm)) / k ** 3


def scan(S, R, tau, lam):
    lam = mp.mpf(lam)
    best = (mp.inf, None)
    for i in range(1, 18001):
        k = mp.mpf(i) / 50
        v = 1 + lam * (F(S, R, tau, k) - 1)
        if v < best[0]:
            best = (v, k)
    return best


def report(name, S, R, tau, lam_str):
    lam = Q(lam_str)
    a6, a12 = A(S, R, tau, 6), A(S, R, tau, 12)
    print(f"[{name}] shells={len(S)} R={R} tau={float(tau):.12g} min r={float(min(r for r,_ in S)):.6f}")
    print(f"  all w>=0: {all(w >= 0 for _, w in S)}, all r>0: {all(r > 0 for r, _ in S)}, tau>=0: {tau >= 0}")
    print(f"  A6 = {mp.mpf(a6.numerator)/a6.denominator}")
    print(f"  A12 = {mp.mpf(a12.numerator)/a12.denominator}")
    e1 = (a12 - 2 * a6) / 2
    print(f"  E(lam=c=1) = {mp.mpf(e1.numerator)/e1.denominator}  rounded up {float(ceil12(e1)):.12f}")
    e2 = -lam * a6 ** 2 / (2 * a12)
    c6 = a12 / a6
    print(f"  lam={lam_str}: E(lam,c*) = {mp.mpf(e2.numerator)/e2.denominator}  rounded up {float(ceil12(e2)):.12f}"
          f"  c* = {mp.root(mp.mpf(c6.numerator)/c6.denominator, 6)}")
    e3 = lam * (a12 - 2 * a6) / 2
    print(f"  lam={lam_str}, c=1: E = {float(ceil12(e3)):.12f}")
    return S, R, tau


r5 = load_r5(sys.argv[1])
r6 = load_r6(sys.argv[2])
report("dual-R5", *r5, "1.00326016176")
report("dual-R6", *r6, "0.998646")

for name, (S, R, tau), lam in [("dual-R5", r5, "1"), ("dual-R5", r5, "1.00326016176"), ("dual-R6", r6, "0.998646")]:
    v, k = scan(S, R, tau, lam)
    print(f"scan {name} lam={lam}: min of 1+lam(F-1) on grid k=0.02..360 is {mp.nstr(v, 8)} at k={mp.nstr(k, 6)}")

# refine near the tight frequency and negative controls
for name, (S, R, tau), lam_ok, lam_bad, k0 in [
        ("dual-R5", r5, "1.00326016176", "1.00326016177", "60.0965623"),
        ("dual-R6", r6, "0.998646", "0.998647", "59.0091310408")]:
    kk = mp.findroot(lambda k: mp.diff(lambda t: F(S, R, tau, t), k), mp.mpf(k0))
    for lam in (lam_ok, lam_bad):
        val = 1 + mp.mpf(lam) * (F(S, R, tau, kk) - 1)
        print(f"{name}: local min k={mp.nstr(kk, 12)} lam={lam}: 1+lam(F-1) = {mp.nstr(val, 6)}")
