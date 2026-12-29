import json
import math
import sys
import time
from fractions import Fraction as Fr
import mpmath as mp

t0 = time.perf_counter()
mp.iv.dps = 40
IV = mp.iv

F_DIR = sys.argv[1] if len(sys.argv) > 1 else "."


def read_json(rel):
    return json.load(open(f"{F_DIR}/{rel}", encoding="utf-8"))


def to_fr(v):
    if isinstance(v, list) and len(v) == 2:
        return Fr(int(v[0]), int(v[1]))
    return Fr(str(v))


def V_rat(r):
    r6 = r ** 6
    return 1 / (r6 * r6) - 2 / r6


print("== 1. Theorem 1: pure two-point hard-core threshold & cert slacks ==")
a = Fr(738863, 1000000)
Va = V_rat(a)
print(f"a = {a} ({float(a):.6f}), V(a) = {float(Va):.6f}")

d1 = Fr(377617, 500000)
L0_abs = Fr(9131675567, 10**9)
Vd1 = V_rat(d1)
Vd1_p = V_rat(d1 + Fr(1, 10**6))
assert Vd1 >= 2 * L0_abs and Vd1_p < 2 * L0_abs
print(f"d1 = {d1} ({float(d1):.6f}): V(d1) = {float(Vd1):.9f} >= 2*L0 ({float(2*L0_abs):.9f}), V(d1+1e-6) = {float(Vd1_p):.9f} < it  [EXACT]")

# Independent check of h(0)/2 = (1/2) * sum_k p_k for Laguerre expansion (since L_k(0)=1 and exp(0)=1)
# Check lj80, ns, wc80, wc96 directly from their JSON files
lj80 = read_json("lj-fixed-80/lower.json")
ns = read_json("lj-neighbor-shell/data.json")
wc80 = read_json("lj-weighted-centres/solution.json")
wc96 = read_json("lj-weighted-centres/solution96.json")

# Exact h(0)/2 = (1/2) * int_0^inf exp(-k) k^4 p(k) dk = (1/2) * sum_i p_i * (i + 4)!
for name, obj, G, lams, ref_min in [
    ("lj-fixed-80", lj80, Fr(0), Fr(0), Fr(7221450, 10**6)),
    ("lj-neighbor-shell", ns, Fr(15), sum(to_fr(sh[-1]) for sh in ns["shells"]), Fr(7198369, 10**6)),
    ("lj-weighted-centres-80", wc80, Fr(37, 2), sum(to_fr(ly[-1]) for ly in wc80["layers"]), Fr(7152576, 10**6)),
    ("lj-weighted-centres-96", wc96, Fr(37, 2), sum(to_fr(ly[-1]) for ly in wc96["layers"]), Fr(7152586, 10**6)),
]:
    h0h = sum(to_fr(p) * math.factorial(i + 4) for i, p in enumerate(obj["p"])) / 2
    slack = Va - G * lams - 2 * h0h
    print(f"  {name:24s}: h(0)/2={float(h0h):.12f}, sum(lam)={float(lams):.9f}, slack={float(slack):.6f} >= {float(ref_min):.6f} (ok={slack >= ref_min})")
    assert slack >= ref_min

print("\n== 2. Theorem 2: R36 dual certificate scaling & ceiling ==")
r36 = read_json("20261227-031208-gavinnull-13c8/cert-R36.json")
shells = [(to_fr(r), to_fr(w)) for r, w in zip(r36["radii"], r36["weights"])]
ramps = [(to_fr(b), to_fr(aj)) for b, aj in zip(r36["ramp_ends"], r36["ramp_coef"])]
h_ramp = to_fr(r36["h"])
R_box = to_fr(r36["R"])
lam = to_fr(r36["lam"])
D_val = to_fr(r36["D"])
eta = Fr(29999, 10**12)
lam_p = lam / (1 - eta)

# Exact A_n = sum w_i r_i^-n + sum a_j (2/h) (b_j^(2-n) - (b_j-h)^(2-n)) / (2-n) + D * R^(3-n) / (n-3)
def exact_A(n):
    disc = sum(w / (r ** n) for r, w in shells)
    rmp = sum(aj * (Fr(2) / h_ramp) * (bj ** (2 - n) - (bj - h_ramp) ** (2 - n)) / (2 - n) for bj, aj in ramps)
    outer = D_val * (R_box ** (3 - n)) / (n - 3)
    return disc + rmp + outer

A6 = exact_A(6)
A12 = exact_A(12)
rmin = min(min(r for r, w in shells if w > 0), min(b - h_ramp for b, aj in ramps if aj > 0))
A6_iv = IV.mpf(A6.numerator) / IV.mpf(A6.denominator)
A12_iv = IV.mpf(A12.numerator) / IV.mpf(A12.denominator)
lp_iv = IV.mpf(lam_p.numerator) / IV.mpf(lam_p.denominator)
c6_iv = A12_iv / A6_iv
c_iv = IV.exp(IV.log(c6_iv) / IV.mpf(6))
ceil_iv = -lp_iv * (A6_iv ** 2) / (IV.mpf(2) * A12_iv)
rmin_iv = IV.mpf(rmin.numerator) / IV.mpf(rmin.denominator)
Rbox_iv = IV.mpf(R_box.numerator) / IV.mpf(R_box.denominator)
print(f"n_shells={len(shells)}, n_ramps={len(ramps)}, h={h_ramp}, R={R_box}, rmin={rmin} ({float(rmin):.6f})")
print(f"lam={float(lam):.12f}, lam'={float(lam_p):.12f}, D={float(D_val):.9f}")
print(f"A6 = {mp.nstr(A6_iv.a, 17)}, A12 = {mp.nstr(A12_iv.a, 17)}")
print(f"c in [{mp.nstr(c_iv.a, 13)}, {mp.nstr(c_iv.b, 13)}]")
print(f"ceiling <= {mp.nstr(ceil_iv.b, 15)}")
print(f"c*rmin >= {mp.nstr((c_iv * rmin_iv).a, 12)}, c*R >= {mp.nstr((c_iv * Rbox_iv).a, 10)}")
assert ceil_iv.b <= IV.mpf("-9.124146198960").b
assert (c_iv * rmin_iv).a >= IV.mpf("0.97445").b

print("\n== 3. Theorem 3(i): Independent Blichfeldt kernel check & negative controls ==")
# Closed-form radial convolution of b(z) = (1 - |z|^2/Rk^2)_+ with unit-mass sphere of radius s at distance t >= 0:
# avg_{|x|=s} b(y-x) = (1 / (2*s*t)) * int_{|t-s|}^{min(t+s, Rk)} rho*(1 - rho^2/Rk^2) d_rho
def ant_b(u, R2):
    return 0.5 * u * u - (u ** 4) / (4.0 * R2)

def sphere_avg_b(t, s, Rk):
    if t == 0.0:
        return max(0.0, 1.0 - (s / Rk) ** 2)
    lo = abs(t - s)
    if lo >= Rk:
        return 0.0
    hi = min(t + s, Rk)
    R2 = Rk * Rk
    return (ant_b(hi, R2) - ant_b(lo, R2)) / (2.0 * s * t)

# For ramp j with radial mass density (2*s/h)*ds on [b_j-h, b_j], its convolution with b at radius t is:
# (1/(h*t)) * int_{max(b_j-h, t-Rk)}^{min(b_j, t+Rk)} (ant_b(min(t+s,Rk)) - ant_b(|t-s|)) ds
# Evaluated accurately via 16-point Gauss-Legendre on overlapping sub-interval.
sh_f = [(float(r), float(w)) for r, w in shells]
rm_f = [(float(b), float(aj)) for b, aj in ramps if aj > 0]
hf = float(h_ramp)
Df = float(D_val)
Rf_box = float(R_box)
lp_f = float(lam_p)
c_lo = float(c_iv.a)

import numpy as np
gl_x, gl_w = np.polynomial.legendre.leggauss(12)
gl_x01 = 0.5 * (gl_x + 1.0)
gl_w01 = 0.5 * gl_w

def ramp_conv(t, bj, Rk):
    s_lo = max(bj - hf, t - Rk)
    s_hi = min(bj, t + Rk)
    if s_hi <= s_lo:
        return 0.0
    R2 = Rk * Rk
    # Split at critical points where t-s=0 or t+s=Rk or s-t=0
    pts = [s_lo, s_hi]
    for cp in (t, Rk - t, t + Rk):
        if s_lo < cp < s_hi:
            pts.append(cp)
    pts.sort()
    tot = 0.0
    for i in range(len(pts) - 1):
        p0, p1 = pts[i], pts[i + 1]
        if p1 - p0 < 1e-15:
            continue
        ss = p0 + (p1 - p0) * gl_x01
        if t == 0.0:
            vals = (2.0 * ss / hf) * np.maximum(0.0, 1.0 - ss * ss / R2)
        else:
            lo_u = np.abs(t - ss)
            hi_u = np.minimum(t + ss, Rk)
            vals = (ant_b(hi_u, R2) - ant_b(lo_u, R2)) / (hf * t)
        tot += (p1 - p0) * float(np.dot(gl_w01, vals))
    return tot

def Phi_eval(t, a_val):
    # Unscaled coords: nuclear radius Rk = a_val / (sqrt(2) * c_lo)
    Rk = float(a_val) / (math.sqrt(2.0) * c_lo)
    b0 = max(0.0, 1.0 - (t / Rk) ** 2)
    sh = sum(w * sphere_avg_b(t, s, Rk) for s, w in sh_f)
    # Only ramps overlapping [t - Rk, t + Rk] contribute
    t_lo = t - Rk
    t_hi = t + Rk
    rm = 0.0
    for bj, aj in rm_f:
        if bj >= t_lo and bj - hf <= t_hi:
            rm += aj * ramp_conv(t, bj, Rk)
    # Outer uniform density D/(4*pi) on s >= R_box -> radial mass D*s^2 ds
    if t >= Rf_box + Rk:
        outer = Df * (2.0 / 15.0) * (Rk ** 3)
    elif t + Rk <= Rf_box:
        outer = 0.0
    else:
        s_lo = max(Rf_box, t - Rk)
        s_hi = t + Rk
        R2 = Rk * Rk
        pts = [s_lo, s_hi]
        for cp in (t, Rk - t, t + Rk):
            if s_lo < cp < s_hi:
                pts.append(cp)
        pts.sort()
        outer = 0.0
        for i in range(len(pts) - 1):
            p0, p1 = pts[i], pts[i + 1]
            ss = p0 + (p1 - p0) * gl_x01
            lo_u = np.abs(t - ss)
            hi_u = np.minimum(t + ss, Rk)
            vals = ss * (ant_b(hi_u, R2) - ant_b(lo_u, R2)) / (2.0 * t)
            outer += Df * (p1 - p0) * float(np.dot(gl_w01, vals))
    return b0 + lp_f * (sh + rm + outer)

# Spot check vs e3ce controls table (a=0.738863, t=0.54, 0.9, 1.6, 2.37, 35.99)
ref_t = [(0.54, 0.081664567), (0.9, 0.499252034), (1.6, 0.438579996), (2.37, 0.405305682), (35.99, 0.383685562)]
for tv, rv in ref_t:
    pv = Phi_eval(tv, float(a))
    print(f"  Phi(a=0.738863, t={tv:5.2f}) = {pv:.9f}  (e3ce={rv:.9f}, diff={pv-rv:+.2e})")
    assert abs(pv - rv) < 1e-6

# Far-field exact bound & negative controls
Rk_738 = float(a) / (math.sqrt(2.0) * c_lo)
Rk_9744 = 0.9744 / (math.sqrt(2.0) * c_lo)
far_738 = lp_f * Df * (2.0 / 15.0) * (Rk_738 ** 3)
far_9744 = lp_f * Df * (2.0 / 15.0) * (Rk_9744 ** 3)
p_975 = Phi_eval(0.975, 0.9744)
print(f"Far-field Phi (a=0.738863): {far_738:.6f}  |  (a=0.9744): {far_9744:.6f}")
print(f"Control 1 (doubled measure, a=0.9744 far): {2 * far_9744:.6f} > 1  [REJECTED]")
print(f"Control 2 (3*lam', a=0.9744, t=0.975): Phi={p_975:.6f}, 3*Phi={3 * p_975:.6f} > 1  [REJECTED]")
assert 2 * far_9744 > 1.0 and 3 * p_975 > 1.0

# Grid scan for max Phi (0.02 step on [0.45, 36.6] and [0.28, 36.8])
ts_738 = [0.45 + 0.01 * k for k in range(3620)]
mx_738 = max(Phi_eval(t, float(a)) for t in ts_738)
ts_9744 = [0.28 + 0.01 * k for k in range(3650)]
mx_9744 = max(Phi_eval(t, 0.9744) for t in ts_9744)
print(f"Grid scan (step 0.01, non-interval) max Phi (a=0.738863): {mx_738:.6f} < 1  |  (a=0.9744): {mx_9744:.6f} < 1")
assert mx_738 < 1.0 and mx_9744 < 1.0

print("\n== 4. Exact Delsarte rational Legendre checks & ring codes ==")
def legendre_coeffs(poly):
    n = len(poly) - 1
    tk = {0: [Fr(1)]}
    for k in range(1, n + 1):
        prev = tk[k - 1]
        cur = [Fr(0)] * (k + 1)
        for m, c in enumerate(prev):
            if c == 0:
                continue
            cur[m + 1] += c * Fr(m + 1, 2 * m + 1)
            if m > 0:
                cur[m - 1] += c * Fr(m, 2 * m + 1)
        tk[k] = cur
    f = [Fr(0)] * (n + 1)
    for k, c in enumerate(poly):
        for m, v in enumerate(tk[k]):
            f[m] += c * v
    return f

def poly_mul(p, q):
    out = [Fr(0)] * (len(p) + len(q) - 1)
    for i, a_c in enumerate(p):
        for j, b_c in enumerate(q):
            out[i + j] += a_c * b_c
    return out

def poly_pow(p, e):
    out = [Fr(1)]
    for _ in range(e):
        out = poly_mul(out, p)
    return out

# Check 1: a=0.738863, shell [0.948, 1.017], f(t) = (27t - 20)(6t + 5)^2(9t^2 - 1)^2
max_cos_1 = 1 - (Fr(738863, 1000000) ** 2) / (2 * (Fr(1017, 1000) ** 2))
p1 = poly_mul(poly_mul([Fr(-20), Fr(27)], poly_pow([Fr(5), Fr(6)], 2)), poly_pow([Fr(-1), Fr(0), Fr(9)], 2))
f1 = legendre_coeffs(p1)
bound1 = sum(p1) / f1[0]
assert max_cos_1 <= Fr(20, 27) and all(c >= 0 for c in f1)
print(f"Delsarte [0.948,1.017] a=0.738863: max_cos={float(max_cos_1):.10f} <= 20/27, f_k>=0: True, bound={bound1}={float(bound1):.6f}")

# Check 2: a=0.9744, shell [0.9744, 0.975], f(t) = (t+1)^3 (t+2/5)^2 (t-501/1000)
max_cos_2 = 1 - (Fr(9744, 10000) ** 2) / (2 * (Fr(975, 1000) ** 2))
p2 = poly_mul(poly_mul(poly_pow([Fr(1), Fr(1)], 3), poly_pow([Fr(2, 5), Fr(1)], 2)), [Fr(-501, 1000), Fr(1)])
f2 = legendre_coeffs(p2)
bound2 = sum(p2) / f2[0]
m_shell = lam_p * sum(w for r, w in shells if r in (Fr(1949, 2000), Fr(39, 40)))
assert max_cos_2 <= Fr(501, 1000) and all(c >= 0 for c in f2) and m_shell > 13
print(f"Delsarte [0.9744,0.975] a=0.9744: max_cos={float(max_cos_2):.6f} <= 0.501, f_k>=0: True, bound={float(bound2):.6f}, m_shell={float(m_shell):.9f} > 13")

# Check 3: ring-code witness counts (single sphere, verified chord >= a with small safety margin)
def ring_code_count(rad, chord):
    theta = 2.0 * math.asin(min(1.0, chord / (2.0 * rad)))
    m_r = max(1, int(math.floor(math.pi / theta)))
    s_half = math.sin(theta / 2.0)
    tot = 0
    for k in range(m_r + 1):
        phi = k * math.pi / m_r
        if k == 0 or k == m_r:
            tot += 1
        else:
            sp = math.sin(phi)
            if sp < s_half:
                tot += 1
            else:
                n_k = int(math.floor(math.pi / math.asin(min(1.0, s_half / sp))))
                tot += max(1, n_k)
    return tot

for name, rad, ch in [
    ("0.91/0.738863", 0.91, 0.738863),
    ("1.017/0.738863", 1.017, 0.738863),
    ("0.975/0.738863", 0.975, 0.738863),
    ("1.50/0.738863", 1.50, 0.738863),
    ("ctrl 0.975/0.91", 0.975, 0.91),
    ("ctrl 0.974/0.85", 0.974, 0.85),
    ("a=0.784/0.974", 0.974, 0.784),
    ("a=0.738863/1.618863", 1.618863, 0.738863),
]:
    print(f"  ring_code({name}): {ring_code_count(rad, ch)}")

print(f"Total elapsed: {time.perf_counter() - t0:.2f}s")
