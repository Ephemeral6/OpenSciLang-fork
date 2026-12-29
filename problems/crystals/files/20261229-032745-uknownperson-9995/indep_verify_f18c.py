import json
import math
import time
from collections import Counter
from fractions import Fraction as Fr
import mpmath as mp

import numpy as np
t0 = time.perf_counter()
mp.iv.dps = 40
mp.mp.dps = 45
IV = mp.iv

ONE = IV.mpf(1)
TWO = IV.mpf(2)


def iv_root(x, n):
    return IV.exp(IV.log(x) / IV.mpf(n))


def lattice_sums(kind, R):
    # Exact integer squared-distance counts for FCC, ideal HCP, and TRI up to radius R
    # Chunked single-threaded numpy bincount (RAM < 5 MB, < 1 s).
    counts = Counter()
    if kind == "FCC":
        # Unit NN=1: (i,j,k) with i+j+k even, |x|^2 = (i^2+j^2+k^2)/2
        r2_max = 2 * R * R
        lim = int(math.isqrt(r2_max))
        arr = np.arange(-lim, lim + 1, dtype=np.int64)
        arr2 = arr * arr
        # Use bincount on exact 2*|x|^2 <= r2_max
        bc = np.zeros(r2_max + 1, dtype=np.int64)
        for i in range(-lim, lim + 1):
            rem = r2_max - i * i
            if rem < 0:
                continue
            j_lim = int(math.isqrt(rem))
            js = np.arange(-j_lim, j_lim + 1, dtype=np.int64)
            rem_jk = rem - js * js
            k_lims = np.floor(np.sqrt(rem_jk)).astype(np.int64)
            # Vectorize per j? Better: for j in [-j_lim..j_lim] with modest j_lim (~60)
            for j, kl in zip(js.tolist(), k_lims.tolist()):
                par = (i + j) & 1
                # k from -kl..kl with k&1 == par
                k0 = -kl if ((-kl) & 1) == par else -kl + 1
                if k0 <= kl:
                    ks = np.arange(k0, kl + 1, 2, dtype=np.int64)
                    d2 = i * i + j * j + ks * ks
                    bc += np.bincount(d2, minlength=r2_max + 1)
        bc[0] = 0
        nz = np.nonzero(bc)[0]
        for d2 in nz.tolist():
            counts[Fr(d2, 2)] = int(bc[d2])
        r_cov = ONE / IV.sqrt(TWO)
    elif kind == "HCP":
        # Ideal HCP, unit NN=1. Exact integer 3*|x|^2 <= 3*R*R.
        r2_max_3 = 3 * R * R
        l_max = int(math.floor(math.sqrt(r2_max_3 / 2.0)))
        bc = np.zeros(r2_max_3 + 1, dtype=np.int64)
        for l in range(-l_max, l_max + 1):
            zl2 = 2 * l * l
            rem3 = r2_max_3 - zl2
            if rem3 < 0:
                continue
            even = (l % 2 == 0)
            b_lim = int(math.ceil(math.sqrt(rem3 / 2.2))) + 2
            for b in range(-b_lim, b_lim + 1):
                if even:
                    rhs = 4 * rem3 - 9 * b * b
                    if rhs < 0:
                        continue
                    sr = math.sqrt(rhs / 3.0)
                    a0 = int(math.floor((-b - sr) / 2.0)) - 1
                    a1 = int(math.ceil((-b + sr) / 2.0)) + 1
                    aa = np.arange(a0, a1 + 1, dtype=np.int64)
                    d2_3 = 3 * (aa * aa + aa * b + b * b) + zl2
                else:
                    rhs = 4 * rem3 - (3 * b + 1) ** 2
                    if rhs < 0:
                        continue
                    sr = math.sqrt(rhs / 3.0)
                    a0 = int(math.floor((-(b + 1) - sr) / 2.0)) - 1
                    a1 = int(math.ceil((-(b + 1) + sr) / 2.0)) + 1
                    aa = np.arange(a0, a1 + 1, dtype=np.int64)
                    d2_3 = (3 * (2 * aa + b + 1) ** 2 + (3 * b + 1) ** 2) // 4 + zl2
                m = (d2_3 > 0) & (d2_3 <= r2_max_3)
                if np.any(m):
                    bc += np.bincount(d2_3[m], minlength=r2_max_3 + 1)
        bc[0] = 0
        nz = np.nonzero(bc)[0]
        for d2 in nz.tolist():
            counts[Fr(d2, 3)] = int(bc[d2])
        r_cov = IV.sqrt(IV.mpf(2) / IV.mpf(3))
    elif kind == "TRI":
        r2_max = R * R
        b_lim = int(math.ceil(R * 2.0 / math.sqrt(3.0))) + 1
        bc = np.zeros(r2_max + 1, dtype=np.int64)
        for b in range(-b_lim, b_lim + 1):
            rhs = 4 * r2_max - 3 * b * b
            if rhs < 0:
                continue
            sr = math.sqrt(rhs)
            a0 = int(math.floor((-b - sr) / 2.0)) - 1
            a1 = int(math.ceil((-b + sr) / 2.0)) + 1
            aa = np.arange(a0, a1 + 1, dtype=np.int64)
            d2 = aa * aa + aa * b + b * b
            m = (d2 > 0) & (d2 <= r2_max)
            if np.any(m):
                bc += np.bincount(d2[m], minlength=r2_max + 1)
        bc[0] = 0
        nz = np.nonzero(bc)[0]
        for d2 in nz.tolist():
            counts[Fr(d2, 1)] = int(bc[d2])
        r_cov = ONE / IV.sqrt(IV.mpf(3))
    return counts, r_cov


def sum_bounds(counts, R, r_cov, kind, s):
    # Computes rigorous interval enclosure of S_p = sum_{x != 0} |x|^{-p} for p in (2s, s).
    # Unit cell volume/area: FCC/HCP vol = 1/sqrt(2); TRI area = sqrt(3)/2.
    if kind in ("FCC", "HCP"):
        dim = 3
        vol = ONE / IV.sqrt(TWO)
        surf = IV.mpf(4) * IV.pi
    else:
        dim = 2
        vol = IV.sqrt(IV.mpf(3)) / TWO
        surf = TWO * IV.pi
    R_iv = IV.mpf(R)
    res = {}
    for p in (2 * s, s):
        part = IV.mpf(0)
        for d2, mult in counts.items():
            d2_iv = IV.mpf(d2.numerator) / IV.mpf(d2.denominator)
            if p % 2 == 0:
                part += IV.mpf(mult) / (d2_iv ** (p // 2))
            else:
                part += IV.mpf(mult) / (IV.sqrt(d2_iv) ** p)
        # Since |x|^{-p} is subharmonic (convex in |x|? Strictly: |x|^{-p} is subharmonic for p >= 0 in dim >= 2!),
        # mean over Voronoi cell (contained in B(x, r_cov)) >= |x|^{-p}:
        #   sum_{|x|>R} |x|^{-p} <= (1/vol) * int_{|y|>R-r_cov} |y|^{-p} dy = surf/(vol*(p-dim)) * (R-r_cov)^{-(p-dim)}
        # Lower bound via subharmonicity: sum_{|x|>R} |x|^{-p} >= (1/vol) * int_{|y|>R+r_cov} |y|^{-p} dy (or simply >= 0 for fast tail)
        # Wait: for upper bound on int outside union of cells covering |y|>R+r_cov:
        # Actually, for subharmonic f, (1/vol) int_{cell(x)} f >= f(x), so sum_{|x|>R} f(x) <= (1/vol) int_{|y|>R-r_cov} f(y) dy.
        # For lower bound: wait, |x|^{-p} is DECREASING in |x|, NOT superharmonic; use 1/vol int_{|y|>R+r_cov} f? No, exact elementary bound:
        # each cell for |x|>R+r_cov contains points with |y|<=|x|+r_cov, so f(x) >= (1/vol) int_{cell(x)} f(y) only if reversed!
        # Rigorous elementary sandwich (valid for ANY decreasing f(r) >= 0!):
        # For x with |x|>R, every y in cell(x) satisfies |y| >= |x|-r_cov -> f(x) <= f(|y|-r_cov) if shifted,
        # Better: f(x) >= f(|y|+r_cov) for all y in cell(x), so sum_{|x|>R} f(x) >= (1/vol) int_{|y|>R+r_cov} (|y|+r_cov)^{-p} dy
        # and sum_{|x|>R} f(x) <= (1/vol) int_{|y|>R-r_cov} (max(0,|y|)-r_cov)^{-p}? No, standard shift:
        # |y| <= |x| + r_cov => |x| >= |y| - r_cov => f(x) <= (|y| - r_cov)^{-p} (valid for |y| > R - r_cov, wait: cells of |x|>R lie in |y|>R-r_cov,
        # wait: if y in cell(x) with |x|>R, |x| >= |y|-r_cov AND |x| <= |y|+r_cov!
        # So for upper bound, if we want |x| <= g(|y|), we use |x| >= max(R, |y|-r_cov)? No, |x|^{-p} <= (|y|-r_cov)^{-p} ONLY works when |y| > r_cov; better:
        # for |x| > R, min_{y in cell(x)} |y| >= |x| - r_cov AND max |y| <= |x| + r_cov, so by monotonicity:
        #   int_{cell(x)} (|y| + r_cov)^{-p} dy <= vol * |x|^{-p} <= int_{cell(x)} (|y| - r_cov)^{-p} dy!
        # Integrating over R_out = R + r_cov (lb) and R_in = R - r_cov (ub):
        #   lb: (surf/vol) * int_{R+r_cov}^inf r^{dim-1} (r+r_cov)^{-p} dr >= (surf/vol) * (R+r_cov)^{-p} ... wait, even simpler:
        #       replace r^{dim-1} with (r+r_cov)^{dim-1}? No, r <= r+r_cov, so for lb replace r^{dim-1} >= ((R+r_cov)/(R+2*r_cov))^{dim-1} * (r+r_cov)^{dim-1}!
        #   ub: r <= r - r_cov + r_cov = u + r_cov <= ((R)/(R-2*r_cov)) * u, wait for u = r - r_cov >= R - 2*r_cov:
        #       r^{dim-1} = (u + r_cov)^{dim-1} <= ((R - r_cov)/(R - 2*r_cov))^{dim-1} * u^{dim-1}!
        R_lb = R_iv + r_cov
        R_ub = R_iv - r_cov
        # Clean rigorous exact bounds via substitution u = r +/- r_cov:
        ub_ratio = (R_ub / (R_ub - r_cov)) ** (dim - 1)
        ub_tail = (surf / vol) * ub_ratio / (IV.mpf(p - dim) * ((R_ub - r_cov) ** (p - dim)))
        lb_ratio = (R_lb / (R_lb + r_cov)) ** (dim - 1)
        lb_tail = (surf / vol) * lb_ratio / (IV.mpf(p - dim) * ((R_lb + r_cov) ** (p - dim)))
        res[p] = IV.mpf([(part + lb_tail).a, (part + ub_tail).b])
    return res[2 * s], res[s]


def iv_V(r, s=6):
    rs = r ** s
    return IV.mpf(1) / (rs * rs) - TWO / rs


def iv_Vp(r, s=6):
    return IV.mpf(2 * s) * (ONE / (r ** (s + 1)) - ONE / (r ** (2 * s + 1)))


def iv_Vpp(r, s=6):
    return IV.mpf(2 * s) * (IV.mpf(2 * s + 1) / (r ** (2 * s + 2)) - IV.mpf(s + 1) / (r ** (s + 2)))


def first_shells(counts, k):
    return sorted(counts.items())[:k]


print("== 1. Lattice shells & optimum controls ==")
fcc_c, fcc_rc = lattice_sums("FCC", 60)
hcp_c, hcp_rc = lattice_sums("HCP", 60)
tri_c, tri_rc = lattice_sums("TRI", 100)
print("FCC first 4 shells:", first_shells(fcc_c, 4))
print("HCP first 6 shells:", first_shells(hcp_c, 6))
print("TRI first 3 shells:", first_shells(tri_c, 3))

S12_F, S6_F = sum_bounds(fcc_c, 60, fcc_rc, "FCC", 6)
S12_H, S6_H = sum_bounds(hcp_c, 60, hcp_rc, "HCP", 6)
S12_T, S6_T = sum_bounds(tri_c, 100, tri_rc, "TRI", 6)
lam_F = iv_root(S12_F / S6_F, 6)
E_F = -(S6_F * S6_F) / (TWO * S12_F)
E_H = -(S6_H * S6_H) / (TWO * S12_H)
lam_T = iv_root(S12_T / S6_T, 6)
E_T = -(S6_T * S6_T) / (TWO * S12_T)
print(f"FCC lam_F = [{mp.nstr(lam_F.a,10)}, {mp.nstr(lam_F.b,10)}], E_F = [{mp.nstr(E_F.a,10)}, {mp.nstr(E_F.b,10)}]")
print(f"HCP E_H   = [{mp.nstr(E_H.a,10)}, {mp.nstr(E_H.b,10)}]")
print(f"TRI lam_T = [{mp.nstr(lam_T.a,10)}, {mp.nstr(lam_T.b,10)}], E_T = [{mp.nstr(E_T.a,10)}, {mp.nstr(E_T.b,10)}]")

print("\n== 2. Flatley-Theil conditions for 12-6 (mpmath.iv, 40 dps) ==")
abs_VL = -iv_V(lam_F, 6)
print(f"|V(lam_F)| = [{mp.nstr(abs_VL.a,10)}, {mp.nstr(abs_VL.b,10)}]")

def iv_Vt(r, lf=lam_F, av=abs_VL, s=6):
    return iv_V(lf * r, s) / av

def iv_Vtpp(r, lf=lam_F, av=abs_VL, s=6):
    return (lf * lf) * iv_Vpp(lf * r, s) / av

a2 = IV.mpf("0.13650165")
vpp_a2 = iv_Vtpp(ONE + a2)
print(f"(2.5) a2={mp.nstr(a2.b,9)}: Vt''(1+a2) = [{mp.nstr(vpp_a2.a,10)}, {mp.nstr(vpp_a2.b,10)}]  (<1: {vpp_a2.b < 1})")
prod_a2 = a2 * iv_Vt(ONE - a2)
assert prod_a2.b < 1
print(f"(2.4) a2*Vt(1-a2) = [{mp.nstr(prod_a2.a,10)}, {mp.nstr(prod_a2.b,10)}] < 1 -> INCOMPATIBLE")
# Also check exact a2 threshold without dependency bloat by evaluating Vt'' at lam_F endpoints!
vpp_lo = (lam_F.a ** 2) * iv_Vpp(IV.mpf(lam_F.a) * (ONE + a2), 6) / (-iv_V(IV.mpf(lam_F.a), 6))
vpp_hi = (lam_F.b ** 2) * iv_Vpp(IV.mpf(lam_F.b) * (ONE + a2), 6) / (-iv_V(IV.mpf(lam_F.b), 6))
print(f"  (2.5) endpoint check at lam_F.a/b: max_b = {mp.nstr(max(vpp_lo.b, vpp_hi.b), 10)} (<1: {max(vpp_lo.b, vpp_hi.b) < 1})")
# Check a1 >= 0.16809880
a1 = IV.mpf("0.16809880")
assert (a1 * iv_Vt(ONE - a1)).b < 1
print(f"(2.4) a1={mp.nstr(a1.a,9)}: a1*Vt(1-a1) <= {mp.nstr((a1*iv_Vt(ONE-a1)).b,10)} < 1")
# (2.7) at r_m = (13/4)^(1/6)/lam_F
r_m = iv_root(IV.mpf(13) / IV.mpf(4), 6) / lam_F
vpp_rm = abs(iv_Vtpp(r_m))
print(f"(2.7) r_m = [{mp.nstr(r_m.a,9)}, {mp.nstr(r_m.b,9)}], |Vt''(r_m)| = [{mp.nstr(vpp_rm.a,9)}, {mp.nstr(vpp_rm.b,9)}]")
for rv in (2, 10, 100, 1000):
    ri = IV.mpf(rv)
    val = (ri ** 10) * abs(iv_Vtpp(ri))
    print(f"(2.8) r={rv}: r^10 |Vt''(r)| = [{mp.nstr(val.a,10)}, {mp.nstr(val.b,10)}]")
ft23 = iv_Vt(IV.sqrt(IV.mpf(8) / IV.mpf(3))) - IV.mpf(3) * iv_Vt(IV.sqrt(IV.mpf(3)))
print(f"(2.3) Vt(sqrt(8/3))-3Vt(sqrt3) = [{mp.nstr(ft23.a,10)}, {mp.nstr(ft23.b,10)}], sq = [{mp.nstr((ft23**2).a,9)}, {mp.nstr((ft23**2).b,9)}]")
print(f"(2.6) V'(sqrt3) > 0: {iv_Vp(IV.sqrt(IV.mpf(3)), 6).a > 0}")

print("\n== 3. Theil (i)-(iv) conditions for 12-6 ==")
# Window where V(lam_T*(1-a)) > 0 and V''(lam_T*(1+a)) > 0:
# Zero of V is 2^(-1/6), inflection of V is (13/7)^(1/6)
a_lo_win = ONE - iv_root(IV.mpf("0.5"), 6) / lam_T
a_hi_win = iv_root(IV.mpf(13) / IV.mpf(7), 6) / lam_T - ONE
print(f"Theil window: [{mp.nstr(a_lo_win.a,9)}, {mp.nstr(a_hi_win.b,9)}]")
r_t4 = iv_root(IV.mpf(13), 6) / lam_T
sup_iv = (r_t4 ** 7) * (lam_T ** 2) * abs(iv_Vpp(lam_T * r_t4, 6))
print(f"(iv) sup r^7 lam_T^2 |V''(lam_T r)| at r=13^(1/6)/lam_T >= {mp.nstr(sup_iv.a,10)}")
# Scan 4000 segments across [a_lo_win.a, a_hi_win.b]
N_seg = 4000
lo_w = a_lo_win.a
hi_w = a_hi_win.b
min_ratio_all = None
min_ratio_no_iv = None
for i in range(N_seg):
    aa = lo_w + (hi_w - lo_w) * i / N_seg
    bb = lo_w + (hi_w - lo_w) * (i + 1) / N_seg
    a_seg = IV.mpf([aa, bb])
    # (i) c * lam_T^2 * V''(lam_T*(1+a)) >= 1 -> V'' decreases on (1, (13/7)^(1/6)), so min at 1+bb
    vpp_seg = (lam_T ** 2) * iv_Vpp(lam_T * (ONE + bb), 6)
    # (iii) c * V(lam_T*(1-a)) >= 1/a -> V increases toward 0 as r rises, so min at 1-aa
    v_seg = iv_V(lam_T * (ONE - aa), 6)
    c_lo_i = (ONE / vpp_seg).a if vpp_seg.a > 0 else mp.inf
    c_lo_iii = (ONE / (aa * v_seg)).a if v_seg.a > 0 else mp.inf
    c_lo = max(c_lo_i, c_lo_iii)
    # (ii) c * V(lam_T*(1+a)) >= -a -> c <= a / |V(lam_T*(1+a))|; V decreases on (1, 4/3) so |V| max at 1+aa -> min at 1+aa
    v_ii = -iv_V(lam_T * (ONE + aa), 6)
    c_hi_ii = (bb / v_ii).b if v_ii.a > 0 else mp.inf
    c_hi_iv = (bb / sup_iv).b
    r_no_iv = c_lo / c_hi_ii if c_hi_ii < mp.inf else mp.inf
    r_all = c_lo / min(c_hi_ii, c_hi_iv)
    if min_ratio_all is None or r_all < min_ratio_all:
        min_ratio_all = r_all
    if min_ratio_no_iv is None or r_no_iv < min_ratio_no_iv:
        min_ratio_no_iv = r_no_iv
print(f"Theil 4000-seg certified min ratio (i)-(iv): >= {mp.nstr(min_ratio_all,7)}")
print(f"Theil 4000-seg certified min ratio (i)-(iii): >= {mp.nstr(min_ratio_no_iv,7)}")

print("\n== 4. Goel v4 exact rational checks (b=2, s=6) ==")
# Common stress gauge (3.1): 12*W'(1) + 6*sqrt(2)*W'(sqrt2) = 0 with W(t) = a^-12 t^-12 - 2 a^-6 t^-6
# Let u = 2*a^6. W(t) = (u/2)^2 t^-12 - u t^-6 = (u^2/4) t^-12 - u t^-6
# t*W'(t) = -3 u^2 t^-12 + 6 u t^-6. Wait: 12*W'(1) + 6*sqrt2*W'(sqrt2) = 0 (since 2*12*W'(1)/1 + 2*6*sqrt2*W'(sqrt2) -> 2*t*W'(t))
# At t=1: -3 u^2 + 6 u. At t=sqrt2: t^-6 = 1/8, t^-12 = 1/64 -> -3 u^2 / 64 + 6 u / 8.
# 2*(-3u^2+6u) + (-3u^2/64 + 6u/8) = 0 -> u*(-6 - 3/64) + (12 + 3/4) = 0
#   WAIT: check shell multiplicity in FCC: 12 at 1, 6 at sqrt2! So sum_x |x| W'(|x|) = 12*W'(1) + 6*sqrt2*W'(sqrt2) = 0:
#   12*(-3u^2 + 6u) + 6*(-3u^2/64 + 6u/8) = 0
#   Divide by 6u: 2*(-3u + 6) + (-3u/64 + 3/4) = 0 -> u*(6 + 3/64) = 12 + 3/4 = 51/4
#   6 + 3/64 = 387/64 -> u = (51/4)*(64/387) = 51*16/387 = 17*16/129 = 272/129?
#   WAIT: W(t) = (a^-6)^2 t^-12 - 2 a^-6 t^-6 = v^2 t^-12 - 2 v t^-6 where v = a^-6 (so u = 2*v = 2*a^-6!).
v_g = Fr(272, 129) / 2  # = 136/129 = a^-6!
a6_g = 1 / v_g  # = 129/136!
u_g = 2 * v_g   # = 272/129? Wait: author writes u = 129/68 = 2*a^6! Let's check!
u_auth = 2 * a6_g  # = 129/68
print(f"Exact Goel gauge: a^6 = {a6_g} (expected 129/136), 2*a^6 = {u_auth} (expected 129/68)")
assert a6_g == Fr(129, 136) and u_auth == Fr(129, 68)
a_g = iv_root(IV.mpf(129) / IV.mpf(136), 6)
print(f"a = [{mp.nstr(a_g.a,10)}, {mp.nstr(a_g.b,10)}]")

def W_rat(t2):
    # W(t) = v^2 * t^-12 - 2*v * t^-6 where t2 = t^2 (Fraction)
    t6 = t2 * t2 * t2
    return (v_g * v_g) / (t6 * t6) - 2 * v_g / t6

eta_lb = iv_root(IV.mpf(129) / IV.mpf(68), 6) - ONE
delta_lb = TWO * eta_lb / (ONE - eta_lb)
W_21_22 = W_rat(Fr(21, 22) ** 2)
print(f"Pruning: eta > {mp.nstr(eta_lb.a,9)}, delta > {mp.nstr(delta_lb.a,9)}")
print(f"  W(21/22) = {float(W_21_22):.15f} (<0: {W_21_22 < 0}), phys r = {mp.nstr((a_g * IV.mpf(21)/IV.mpf(22)).a,9)}")
W1 = W_rat(Fr(1))
W_inf = Fr(-1)
print(f"Exceptional: W(1) = {W1} = {float(W1):.15f}, W(1)-(-1)? Wait: inf W(t) = -1 in V(a*t)!")
# Check author's W = V(a*t)/|V(a)|? No, check -(u/2)^2 where u=129/68: -(129/136)^2 = -0.899708045!
# So author normalized V by v^2 (i.e. W(t) = t^-12 - u*t^-6)!
def Wa_rat(t2):
    # Author's W(t) = t^-12 - u_auth * t^-6 = a^12 * V(a*t)!
    t6 = t2 * t2 * t2
    return Fr(1) / (t6 * t6) - u_auth / t6

Wa1 = Wa_rat(Fr(1))
Wa_inf = -(u_auth / 2) ** 2
Wa_sqrt2 = Wa_rat(Fr(2))
Wa_T = Wa_rat(Fr(8, 3))
Wa_sqrt3 = Wa_rat(Fr(3))
print(f"Author norm W(t)=t^-12-u*t^-6: W(1)={Wa1}={float(Wa1):.15f}, inf W={float(Wa_inf):.15f}, loss={float(Wa1-Wa_inf):.15f}")
print(f"  3*W(sqrt2) = {3*Wa_sqrt2} = {float(3*Wa_sqrt2):.15f}, ratio 3|W(sqrt2)|/|W(1)| = {float(abs(3*Wa_sqrt2)/abs(Wa1)):.15f}")
Wapp1 = 12 * 13 - u_auth * 6 * 7
print(f"Stiffness: W''(1) = {float(Wapp1):.12f} >= 72: {Wapp1 >= 72}")
print(f"Stacking: W(T)={float(Wa_T):.15f}, 3W(sqrt3)={float(3*Wa_sqrt3):.15f}, ratio={float(3*Wa_sqrt3/Wa_T):.15f}")
# Shell-by-shell sum (1/2) sum (c_H - c_F) Wa(r) for r <= 20
all_d2 = sorted(set(hcp_c) | set(fcc_c))
cum = Fr(0)
sc_total = 0
sc_gt3 = 0
prev_sgn = 0
last_sc = None
for d2 in all_d2:
    if d2 > 400:
        break
    diff = hcp_c.get(d2, 0) - fcc_c.get(d2, 0)
    if diff == 0:
        continue
    cum += Fr(diff, 2) * Wa_rat(d2)
    sgn = 1 if cum > 0 else (-1 if cum < 0 else 0)
    if prev_sgn != 0 and sgn != 0 and sgn != prev_sgn:
        sc_total += 1
        if d2 > 9:
            sc_gt3 += 1
        last_sc = (d2, float(cum))
    if sgn != 0:
        prev_sgn = sgn
print(f"Stacking r<=20 cumulative = {float(cum):.10f}, sign changes total={sc_total}, r>3={sc_gt3}, last={last_sc}")
# Note unrelaxed e_H - e_F in Goel norm: a^12 * (E_H - E_F) / ... -> (a^12 / 1) * (E_H - E_F)
e_diff_norm = (a_g ** 12) * (E_H - E_F)
kappa = e_diff_norm / IV.mpf(float(Wa_T))
print(f"Unrelaxed e_H - e_F (Goel norm) = [{mp.nstr(e_diff_norm.a,8)}, {mp.nstr(e_diff_norm.b,8)}], kappa = [{mp.nstr(kappa.a,7)}, {mp.nstr(kappa.b,7)}]")

print("\n== 5. Family Phi_s (s = 6..20, 24, 30, 40, 60) ==")
s_list = list(range(6, 21)) + [24, 30, 40, 60]
all_ft_inc = True
all_th_inc = True
fcc_c15 = {d2: m for d2, m in fcc_c.items() if d2 <= 225}
tri_c25 = {d2: m for d2, m in tri_c.items() if d2 <= 625}
for s in s_list:
    # Fast FCC/TRI optimum (R=15 / R=25 is ultra-tight for s>=6)
    f_s2, f_s1 = sum_bounds(fcc_c15, 15, fcc_rc, "FCC", s)
    lf = iv_root(f_s2 / f_s1, s)
    av = -iv_V(lf, s)
    # Find upper bound on a2 such that Vt''(1+a2) < 1 by bisection
    lo, hi = 1e-4, 0.25
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if iv_Vtpp(ONE + IV.mpf(mid), lf, av, s).a > 1:
            lo = mid
        else:
            hi = mid
    a2_s = IV.mpf(hi)
    ft_prod = (a2_s * iv_Vt(ONE - a2_s, lf, av, s)).b
    ok_ft = ft_prod < 1
    all_ft_inc = all_ft_inc and ok_ft
    # Theil (i)-(iii) using R=25 TRI
    t_s2, t_s1 = sum_bounds(tri_c25, 25, tri_rc, "TRI", s)
    lt = iv_root(t_s2 / t_s1, s)
    a_tlo = (ONE - iv_root(IV.mpf("0.5"), s) / lt).a
    a_thi = (iv_root(IV.mpf(2 * s + 1) / IV.mpf(s + 1), s) / lt - ONE).b
    if a_tlo > a_thi:
        th_msg = f"empty window ({mp.nstr(a_tlo,6)} > {mp.nstr(a_thi,6)})"
        ok_th = True
    else:
        min_rat = None
        for i in range(400):
            aa = a_tlo + (a_thi - a_tlo) * i / 400
            bb = a_tlo + (a_thi - a_tlo) * (i + 1) / 400
            vpp = (lt ** 2) * iv_Vpp(lt * (ONE + bb), s)
            vv = iv_V(lt * (ONE - aa), s)
            vii = -iv_V(lt * (ONE + aa), s)
            c_lo = max((ONE / vpp).a if vpp.a > 0 else mp.inf, (ONE / (aa * vv)).a if vv.a > 0 else mp.inf)
            c_hi = (bb / vii).b if vii.a > 0 else mp.inf
            rat = c_lo / c_hi if c_hi < mp.inf else mp.inf
            if min_rat is None or rat < min_rat:
                min_rat = rat
        ok_th = min_rat > 1
        th_msg = f"ratio >= {mp.nstr(min_rat,5)}"
    all_th_inc = all_th_inc and ok_th
    print(f"  s={s:2d}: FT a2<={mp.nstr(a2_s.b,6)}, prod<={mp.nstr(ft_prod,6)} (inc={ok_ft}) | Theil {th_msg} (inc={ok_th})")
print(f"ALL 19 s values FT incompatible={all_ft_inc}, Theil incompatible={all_th_inc}")

print("\n== 6. Exact integer check of shell_cfg.json (21 neighbors) ==")
import sys
cfg_path = sys.argv[1] if len(sys.argv) > 1 else "shell_cfg.json"
cfg = json.load(open(cfg_path, encoding="utf-8"))
rc = Fr(cfg["rc"])
dmin = Fr(cfg["dmin"])
sc = cfg["scale"]
pts = [tuple(p) for p in cfg["points"]]
n = len(pts)
rc2 = (rc * sc) ** 2
dmin2 = (dmin * sc) ** 2
norm_ok = all(dmin2 <= Fr(x * x + y * y + z * z) <= rc2 for x, y, z in pts)
min_pair = min(Fr((pts[i][0]-pts[j][0])**2 + (pts[i][1]-pts[j][1])**2 + (pts[i][2]-pts[j][2])**2) for i in range(n) for j in range(i+1, n))
pairs_ok = (min_pair >= dmin2)
# Negative control: scale by 997/1000
ctrl_d2 = min_pair * Fr(997, 1000) ** 2
print(f"N={n}, norms_in_[dmin,rc]={norm_ok}, min_pair/dmin^2={float(min_pair/dmin2):.12f}, pairs_ok={pairs_ok}, ctrl_0.997_ok={ctrl_d2 >= dmin2}")
print(f"Total elapsed: {time.perf_counter() - t0:.2f}s")
