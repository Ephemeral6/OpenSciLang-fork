import json
import math
import sys
import time
from fractions import Fraction as Fr
import mpmath as mp
import sympy as sp

t0 = time.perf_counter()
mp.iv.dps = 40
IV = mp.iv
base = sys.argv[1] if len(sys.argv) > 1 else "."


def to_fr(v):
    return Fr(int(v[0]), int(v[1])) if isinstance(v, list) else Fr(str(v))


def ceil_up_str(val, dec=12):
    scale = 10 ** dec
    num = val.numerator * scale
    den = val.denominator
    q = -((-num) // den)
    return q / scale


def iv_fr(q):
    return IV.mpf(q.numerator) / IV.mpf(q.denominator)


print("== 1. Barriers 1, 2, 4 (exact sympy & Fraction) ==")
t, s, r, x = sp.symbols("t s r x", positive=True)
f = t ** (-6) - 2 * t ** (-3)
fp = sp.diff(f, t)
print(f"Barrier 1: f(2)={f.subs(t, 2)} (<0), f'(t)={sp.factor(fp)}, f'(2)={fp.subs(t, 2)} (>0)")

mu = s ** 5 / 120 - s ** 2
lap = sp.integrate(mu * sp.exp(-s * t), (s, 0, sp.oo))
assert sp.simplify(lap - f) == 0
s0 = sp.cbrt(120)
B0 = sp.simplify(sp.integrate(-mu, (s, 0, s0)))
assert B0 == 20
print(f"Bernstein split: lap-f=0, s0={sp.N(s0, 12)}, B(0)={B0}")

V = r ** (-12) - 2 * r ** (-6)
assert sp.simplify(sp.expand(V * r ** 12) - (1 - 2 * r ** 6)) == 0
rpts = [Fr(k, 10) for k in range(5, 40)]
for m in (6, 8, 12, 24):
    ok = all((p ** (-2 * m) - 2 * p ** (-m)) >= (p ** (-12) - 2 * p ** (-6)) for p in rpts)
    assert ok
    wl = (1 + math.sqrt(0.1)) ** (-1.0 / m)
    wr = (1 - math.sqrt(0.1)) ** (-1.0 / m)
    print(f"  m={m:2d}: V_m''(1)={2*m*m:4d}, V_m>=V on 35 pts={ok}, well(eps=0.1)=[{wl:.8f},{wr:.7f}] width={wr-wl:.7f}")

diff_32 = sp.simplify(x ** 3 - sp.Rational(3, 2) * x ** 2 - (x ** 2 - 2 * x))
assert sp.simplify(diff_32 - x * ((x - sp.Rational(5, 4)) ** 2 + sp.Rational(7, 16))) == 0
print(f"  b=3/2,s=12: W-V = {diff_32} > 0 for all x>0")
W3 = r ** (-72) - 3 * r ** (-24)
print(f"  b=3,s=24: (W-V)(1)={float((W3-V).subs(r,1)):.6f}, (W-V)(2)={float((W3-V).subs(r,2)):.9f}")

Vpp = sp.diff(V, r, 2)
r_inf_pos = [v for v in sp.solve(sp.Eq(Vpp, 0), r) if v.is_real and v > 0][0]
a0 = sp.nsolve(V.subs(r, 1 + r) + r, r, 0.33)
print(f"Barrier 4: V''=0 at r={sp.N(r_inf_pos,10)} -> (i) a<{float(sp.N(r_inf_pos))-1:.5f}; (ii) a>={float(a0):.10f}")
print(f"  V(1.1)={float(V.subs(r, sp.Rational(11,10))):.8f}, V(4/3)={float(V.subs(r, sp.Rational(4,3))):.8f}")

c_sym, lam_sym = sp.symbols("c lam", positive=True)
ft28_lim = sp.limit(r ** 10 * abs(c_sym * lam_sym ** 2 * Vpp.subs(r, lam_sym * r)), r, sp.oo)
r_t4 = sp.cbrt(sp.sqrt(13))
sup_t4 = sp.simplify(r_t4 ** 7 * abs(Vpp.subs(r, r_t4)))
print(f"FT (2.8) lim r^10|(cV(lam r))''| = {ft28_lim}; Theil (iv) sup at r=13^(1/6): {sp.N(sup_t4, 10)}")

print("\n== 2. Exact rational ceilings from 627b & 13c8 certificates ==")
for label, rel in [
    ("627b K10_r1.044", "20261226-111958-gavinnull-627b/cap_K10_r1.044.json"),
    ("627b K12_r1.05", "20261226-111958-gavinnull-627b/cap_K12_r1.05.json"),
    ("627b K12_r1.2", "20261226-111958-gavinnull-627b/cap_K12_r1.2.json"),
    ("627b K12_r1.3", "20261226-111958-gavinnull-627b/cap_K12_r1.3.json"),
]:
    j = json.load(open(f"{base}/{rel}", encoding="utf-8"))
    sh = [(to_fr(ri), to_fr(wi)) for ri, wi in j["shells"]]
    lam_j = to_fr(j["lam"])
    Rj = to_fr(j["R"])
    tau_j = to_fr(j["tau"])
    m_1044 = sum(w for ri, w in sh if ri <= Fr(261, 250))
    m_14 = lam_j * sum(w for ri, w in sh if ri <= Fr(7, 5))
    nxt = min((ri for ri, w in sh if ri > Fr(7, 5) and w > 0), default=None)
    A6 = sum(w / (ri ** 6) for ri, w in sh) + tau_j / (3 * Rj ** 3)
    A12 = sum(w / (ri ** 12) for ri, w in sh) + tau_j / (9 * Rj ** 9)
    # Energy bound at unscaled radii: lam*(A12 - 2*A6)/2 and optimal scaling: -lam*A6^2/(2*A12)
    e_un = lam_j * (A12 - 2 * A6) / 2
    e_opt = -iv_fr(lam_j) * (iv_fr(A6) ** 2) / (IV.mpf(2) * iv_fr(A12))
    print(f"  {label:16s}: m(<=1.044)={float(m_1044):.6f}, m(<=1.4)={float(m_14):.6f}, next={nxt}, E_un={float(e_un):.9f}, E*<={mp.nstr(e_opt.b,16)}")

r36 = json.load(open(f"{base}/20261227-031208-gavinnull-13c8/cert-R36.json", encoding="utf-8"))
shells = [(to_fr(ri), to_fr(wi)) for ri, wi in zip(r36["radii"], r36["weights"])]
ramps = [(to_fr(bi), to_fr(ai)) for bi, ai in zip(r36["ramp_ends"], r36["ramp_coef"])]
h_r = to_fr(r36["h"])
Rj = to_fr(r36["R"])
Dj = to_fr(r36["D"])
lam_j = to_fr(r36["lam"])
eta = Fr(29999, 10**12)
lp = lam_j / (1 - eta)

def exact_A(n):
    disc = sum(w / (ri ** n) for ri, w in shells)
    rmp = sum(ai * (Fr(2) / h_r) * (bi ** (2 - n) - (bi - h_r) ** (2 - n)) / (2 - n) for bi, ai in ramps)
    outer = Dj * (Rj ** (3 - n)) / (n - 3)
    return disc + rmp + outer

A6 = exact_A(6)
A12 = exact_A(12)
rmin = min(min(ri for ri, w in shells if w > 0), min(bi - h_r for bi, ai in ramps if ai > 0))
c6_iv = iv_fr(A12) / iv_fr(A6)
c_iv = IV.exp(IV.log(c6_iv) / IV.mpf(6))
e_opt = -iv_fr(lp) * (iv_fr(A6) ** 2) / (IV.mpf(2) * iv_fr(A12))
c_one = Fr(1) / rmin  # 2000/1949
e_one = lp * (A12 / (c_one ** 12) - 2 * A6 / (c_one ** 6)) / 2
print(f"R36: rmin={rmin}, c in [{mp.nstr(c_iv.a,15)}, {mp.nstr(c_iv.b,15)}], c*rmin>={mp.nstr((c_iv*iv_fr(rmin)).a,15)}")
print(f"R36: E*/(1-eta) <= {mp.nstr(e_opt.b,15)}")
print(f"R36: c={c_one}, c*rmin=1, E(c)/(1-eta) <= {float(e_one):.10f} (exact ceil9={ceil_up_str(e_one,9)})")
print(f"Total elapsed: {time.perf_counter() - t0:.2f}s")
