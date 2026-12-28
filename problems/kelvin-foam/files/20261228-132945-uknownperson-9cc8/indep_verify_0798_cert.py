import math
import time
import numpy as np
from scipy.special import erf, ndtr, ndtri, log_ndtr
from scipy.stats import ncx2
from scipy.integrate import quad
import mpmath as mp

t0 = time.perf_counter()

R_F = (3.0 / (4.0 * math.pi)) ** (1.0 / 3.0)
S_SPHERE = (36.0 * math.pi) ** (1.0 / 3.0)


def phi_np(x):
    return np.exp(-0.5 * x * x) / math.sqrt(2.0 * math.pi)


def q_closed_np(rho, sigma):
    rho = np.asarray(rho, dtype=float)
    out = np.empty_like(rho)
    z0 = rho == 0.0
    if np.any(z0):
        z = R_F / sigma
        out[z0] = erf(z / math.sqrt(2.0)) - math.sqrt(2.0 / math.pi) * z * math.exp(-0.5 * z * z)
    m = ~z0
    if np.any(m):
        rm = rho[m]
        a = (R_F - rm) / sigma
        b = (R_F + rm) / sigma
        out[m] = ndtr(a) + ndtr(b) - 1.0 - (sigma / rm) * (phi_np(a) - phi_np(b))
    return out


def F_quad_clean(u):
    u = float(u)
    if u <= 0.0 or u >= 1.0:
        return 0.0
    inv_u = 1.0 / u
    # Breakpoint where Phi(t)^(1/u) drops from ~0 to ~1: Phi(t) ~ e^{-u} -> log_ndtr(t) ~ -u
    # Simply split [0, 12] cleanly via Gauss-Kronrod on subintervals or use log_ndtr
    def integrand(t):
        lp = float(log_ndtr(t))
        lm = float(log_ndtr(-t))
        a = math.exp(lp * inv_u) if lp * inv_u > -745.0 else 0.0
        b = math.exp(lm * inv_u) if lm * inv_u > -745.0 else 0.0
        return 1.0 - a - b

    # Estimate scale where -log_ndtr(t) ~ u (approx Phi(-t) ~ u -> t ~ ndtri(1-u))
    t_mid = max(0.0, min(10.0, float(ndtri(min(1.0 - 1e-15, max(1e-15, 1.0 - u))))))
    pts = sorted({p for p in (0.0, max(0.0, t_mid - 1.5), t_mid, min(12.0, t_mid + 2.0), 12.0)})
    val = 0.0
    for a, b in zip(pts[:-1], pts[1:]):
        v, _ = quad(integrand, a, b, epsabs=1e-14, epsrel=1e-12, limit=100)
        val += v
    return u * val


print("== 1. Independent Controls (float64 / scipy) ==")
# (a) q_closed vs scipy ncx2.cdf at 15 points
pts_a = [
    (0.0, 0.15), (0.05, 0.15), (0.3, 0.15), (0.62, 0.15), (1.0, 0.15),
    (0.01, 0.217), (0.2, 0.217), (0.62, 0.217), (0.9, 0.217), (1.5, 0.217),
    (0.02, 0.30), (0.4, 0.30), (0.7, 0.30), (1.2, 0.30), (2.0, 0.30),
]
diffs = [abs(float(q_closed_np([r], s)[0]) - float(ncx2.cdf((R_F / s) ** 2, df=3, nc=(r / s) ** 2))) for r, s in pts_a]
print(f"(a) max |q_closed - ncx2.cdf| over 15 points = {max(diffs):.2e}")

# (b) Two-bubble equality and exact F(1/2)
F_half = F_quad_clean(0.5)
F_half_exact = 1.0 / (2.0 * math.sqrt(math.pi))
print(f"(b0) F(1/2) = {F_half:.15f}, exact 1/(2*sqrt(pi)) = {F_half_exact:.15f}, diff = {abs(F_half - F_half_exact):.2e}")
us = np.linspace(0.01, 0.99, 99)
gap = np.array([math.sqrt(2.0) * float(phi_np(ndtri(u))) - F_quad_clean(u) - F_quad_clean(1.0 - u) for u in us])
imin = int(np.argmin(gap))
print(f"(b) min_u [sqrt2*J - F(u) - F(1-u)] = {gap[imin]:.3e} at u = {us[imin]:.2f}; at u=0.50: {gap[49]:.3e}")

# Build accurate float64 F table
s_grid = np.linspace(-10.3, 7.5, 901)
u_grid = ndtr(s_grid)
F_grid = np.array([F_quad_clean(ui) for ui in u_grid])

# (c) Flat limit c0
c0 = math.sqrt(2.0) * float(np.trapz(F_grid, s_grid))
print(f"(c) c0 = {c0:.6f}; c0*(36pi)^(1/3) = {c0 * S_SPHERE:.6f}")

def F_interp(q):
    return np.interp(q, u_grid, F_grid, left=0.0, right=0.0)

def B_ball(sigma):
    rhos = np.linspace(0.0, 3.0, 6001)
    q = q_closed_np(rhos, sigma)
    return (math.sqrt(2.0) / sigma) * 4.0 * math.pi * float(np.trapz(rhos * rhos * F_interp(q), rhos))

def B_cube(sigma, n=41):
    L = 0.5 + 6.0 * sigma
    xs = np.linspace(0.0, L, n)
    w = np.full(n, L / (n - 1))
    w[0] *= 0.5
    w[-1] *= 0.5
    g = ndtr((0.5 - xs) / sigma) - ndtr((-0.5 - xs) / sigma)
    q3 = g[:, None, None] * g[None, :, None] * g[None, None, :]
    val = 8.0 * float(np.einsum('ijk,i,j,k->', F_interp(q3), w, w, w))
    return (math.sqrt(2.0) / sigma) * val

# (d) Cube partition
for sig in (0.15, 0.22, 0.30):
    print(f"(d) sigma={sig:.2f}: B_cube={B_cube(sig, 41):.5f}  B_ball={B_ball(sig):.5f}  (cube S=6)")

# (e) Single-bubble Gaussian isoperimetric negative control
for sig in (0.02, 0.05, 0.10, 0.217, 0.30):
    rhos = np.linspace(0.0, 3.0, 6001)
    q = q_closed_np(rhos, sig)
    Jv = np.where((q > 1e-300) & (q < 1.0 - 1e-16), phi_np(ndtri(np.clip(q, 1e-300, 1.0 - 1e-16))), 0.0)
    val = (4.0 * math.pi / sig) * float(np.trapz(rhos * rhos * Jv, rhos))
    print(f"(e) sigma={sig:.3f}: (1/sigma) int J(q) = {val:.5f} vs sphere {S_SPHERE:.5f}")

print("== 2. Scan B_ball(sigma) (float64) ==")
for sig in (0.05, 0.10, 0.15, 0.20, 0.21, 0.217, 0.22, 0.25, 0.30, 0.35, 0.40):
    print(f"sigma={sig:.3f}  B={B_ball(sig):.6f}")
best_sig, best_B = max(((k / 1000.0, B_ball(k / 1000.0)) for k in range(210, 226)), key=lambda x: x[1])
print(f"best on [0.210, 0.225] step 0.001: sigma={best_sig:.3f}  B={best_B:.7f}")

# Direct double-quad without table interpolation
def B_ball_direct_quad(sigma):
    def g(rho):
        q = float(q_closed_np([rho], sigma)[0])
        return rho * rho * F_quad_clean(q)
    val, _ = quad(g, 0.0, 3.0, epsabs=1e-10, epsrel=1e-9, limit=150)
    return (math.sqrt(2.0) / sigma) * 4.0 * math.pi * val

print(f"B_ball_direct_quad(0.217) = {B_ball_direct_quad(0.217):.8f}")
print(f"Phase 1+2 elapsed: {time.perf_counter() - t0:.2f}s")

print("== 3. Self-contained mpmath.iv interval certificate (sigma = 217/1000) ==")
t_iv0 = time.perf_counter()
mp.iv.dps = 30
IV = mp.iv
TWO = IV.mpf(2)
ONE = IV.mpf(1)
HALF = IV.mpf('0.5')
SQRT2 = IV.sqrt(TWO)
SQRT2PI = IV.sqrt(TWO * IV.pi)
TWO_OVER_SQRTPI = TWO / IV.sqrt(IV.pi)


def iv_mills_bounds(t, K=18):
    # Laplace continued fraction for R(t) = Phi(-t)/phi(t) for t > 0:
    # even convergent < R(t) < odd convergent.
    def cf_val(M):
        v = IV.mpf(0)
        for j in range(M, 0, -1):
            v = IV.mpf(j) / (t + v)
        return ONE / (t + v)
    c_even = cf_val(2 * K)
    c_odd = cf_val(2 * K + 1)
    return IV.mpf([min(c_even.a, c_odd.a), max(c_even.b, c_odd.b)])


def iv_erf_taylor(x, N=28):
    # Alternating Taylor series for erf(x), valid for |x| <= 2.5 (N=28 > 6.25).
    x2 = x * x
    s = IV.mpf(0)
    term = x
    for n in range(N):
        c = term / IV.mpf(2 * n + 1)
        s = (s + c) if (n % 2 == 0) else (s - c)
        term = term * x2 / IV.mpf(n + 1)
    rem = (term / IV.mpf(2 * N + 1)).b
    return TWO_OVER_SQRTPI * (s + IV.mpf([-rem, rem]))


def iv_Phi_tail(x):
    # Rigorous (Phi(x), Phi(-x)) for x >= 0.
    # Handles intervals straddling 2.0 by splitting at 2.0.
    if x.a > 2.0:
        ph = IV.exp(-x * x * HALF) / SQRT2PI
        qm = ph * iv_mills_bounds(x, K=18)
        return ONE - qm, qm
    elif x.b <= 2.0:
        e = iv_erf_taylor(x / SQRT2, N=28)
        return HALF * (ONE + e), HALF * (ONE - e)
    else:
        # split [x.a, 2.0] and [2.0, x.b]; monotonicity of Phi
        qp_lo, qm_hi = iv_Phi_tail(IV.mpf([x.a, 2.0]))
        qp_hi, qm_lo = iv_Phi_tail(IV.mpf([2.0, x.b]))
        return IV.mpf([qp_lo.a, qp_hi.b]), IV.mpf([qm_lo.a, qm_hi.b])


def iv_Phi(x):
    if x.a >= 0:
        return iv_Phi_tail(x)[0]
    elif x.b <= 0:
        return iv_Phi_tail(-x)[1]
    else:
        _, qm = iv_Phi_tail(IV.mpf([0, -x.a]))
        qp, _ = iv_Phi_tail(IV.mpf([0, x.b]))
        return IV.mpf([qm.a, qp.b])


def iv_phi(x):
    return IV.exp(-x * x * HALF) / SQRT2PI


def iv_q_closed(rho, sigma, R_iv):
    a = (R_iv - rho) / sigma
    b = (R_iv + rho) / sigma
    return iv_Phi(a) + iv_Phi(b) - ONE - (sigma / rho) * (iv_phi(a) - iv_phi(b))


# Precompute t-grid points and intervals for Hermite-Hadamard certified lower bound on F(u)
t_pts = np.concatenate([
    np.linspace(0.0, 2.0, 41),      # dt = 0.05
    np.linspace(2.0, 5.0, 61)[1:],  # dt = 0.05
    np.linspace(5.0, 9.0, 41)[1:],  # dt = 0.10
    np.linspace(9.0, 12.0, 16)[1:], # dt = 0.20
])
# Precompute point values and interval-hull values for Phi(t), Phi(-t), phi(t)
def pt_data(t_val):
    ti = IV.mpf(float(t_val))
    qp, qm = iv_Phi_tail(ti)
    ph = iv_phi(ti)
    return ti, qp, qm, IV.log(qp), IV.log(qm), ph, IV.log(ph)

pts_data = [pt_data(tv) for tv in t_pts]
mids_data = [pt_data(0.5 * (t_pts[i] + t_pts[i + 1])) for i in range(len(t_pts) - 1)]
# Monotone hulls on [t_i, t_{i+1}]: Phi increasing, Phi(-t) decreasing, phi decreasing for t >= 0
seg_data = []
for i in range(len(t_pts) - 1):
    a, qp_a, qm_a, lp_a, lm_a, ph_a, lph_a = pts_data[i]
    b, qp_b, qm_b, lp_b, lm_b, ph_b, lph_b = pts_data[i + 1]
    t_seg = IV.mpf([a.a, b.b])
    lp_seg = IV.mpf([lp_a.a, lp_b.b])
    lm_seg = IV.mpf([lm_b.a, lm_a.b])
    lph_seg = IV.mpf([lph_b.a, lph_a.b])
    ph_seg = IV.mpf([ph_b.a, ph_a.b])
    d = b - a
    seg_data.append((d, t_seg, lp_seg, lm_seg, ph_seg, lph_seg, pts_data[i], mids_data[i], pts_data[i + 1]))

def iv_exp_safe(x):
    if x.b < -100:
        return IV.mpf([0, float(IV.exp(IV.mpf(x.b)).b)])
    return IV.exp(x)

def iv_hh_sub(d, lp_seg, lm_seg, ph_seg, lph_seg, t_seg, pL, pM, pR, p, pm1, pm2, depth=0):
    term1 = p * t_seg * ph_seg * (iv_exp_safe(pm1 * lp_seg) - iv_exp_safe(pm1 * lm_seg))
    g_p = iv_exp_safe(TWO * lph_seg + pm2 * lp_seg)
    g_m = iv_exp_safe(TWO * lph_seg + pm2 * lm_seg)
    term2 = p * pm1 * (g_p + g_m)
    h2 = term1 - term2
    if h2.b <= 0:
        hL = ONE - iv_exp_safe(p * pL[3]) - iv_exp_safe(p * pL[4])
        hR = ONE - iv_exp_safe(p * pR[3]) - iv_exp_safe(p * pR[4])
        return max(IV.mpf(0).a, (HALF * d * (hL + hR)).a), 0
    elif h2.a >= 0:
        hM = ONE - iv_exp_safe(p * pM[3]) - iv_exp_safe(p * pM[4])
        return max(IV.mpf(0).a, (d * hM).a), 1
    elif depth == 0:
        # Subdivide straddling segment into 4 equal pieces using exact iv_Phi_tail/iv_phi
        ta = float(pL[0].a)
        tb = float(pR[0].b)
        xs = [ta + (tb - ta) * j / 4.0 for j in range(5)]
        pds = [pL] + [pt_data(xv) for xv in xs[1:4]] + [pR]
        total = IV.mpf(0).a
        for j in range(4):
            pa, pb = pds[j], pds[j + 1]
            pm = pt_data(0.5 * (xs[j] + xs[j + 1]))
            t_s = IV.mpf([pa[0].a, pb[0].b])
            lp_s = IV.mpf([pa[3].a, pb[3].b])
            lm_s = IV.mpf([pb[4].a, pa[4].b])
            lph_s = IV.mpf([pb[6].a, pa[6].b])
            ph_s = IV.mpf([pb[5].a, pa[5].b])
            val_j, _ = iv_hh_sub(pb[0] - pa[0], lp_s, lm_s, ph_s, lph_s, t_s, pa, pm, pb, p, pm1, pm2, depth=1)
            total += val_j
        return total, 2
    else:
        hR = ONE - iv_exp_safe(p * pR[3]) - iv_exp_safe(p * pR[4])
        return max(IV.mpf(0).a, (d * hR).a), 2


def iv_F_cert_lb(u_iv):
    # Mathematically rigorous lower bound on F(u) = u * int_0^inf h(t; u) dt
    # using Hermite-Hadamard on every subinterval [t_i, t_{i+1}] (with 4-way split if h'' straddles 0):
    #   if h'' <= 0 (concave): trapezoid >= lower bound
    #   if h'' >= 0 (convex):  midpoint >= lower bound
    #   otherwise:             right-endpoint >= lower bound (since h' <= 0 for all t >= 0)
    p = ONE / u_iv
    pm1 = p - ONE
    pm2 = p - TWO
    s = IV.mpf(0)
    counts = [0, 0, 0]
    for d, t_seg, lp_seg, lm_seg, ph_seg, lph_seg, pL, pM, pR in seg_data:
        seg_lb, idx = iv_hh_sub(d, lp_seg, lm_seg, ph_seg, lph_seg, t_seg, pL, pM, pR, p, pm1, pm2, depth=0)
        counts[idx] += 1
        if seg_lb > 0:
            s += IV.mpf(seg_lb)
    return (u_iv * s).a, counts

# Check F(0.5) rigorously with Hermite-Hadamard!
f_h_lb, cnts = iv_F_cert_lb(IV.mpf('0.5'))
print(f"F(0.5) HH cert lb (155 segs, conc/conv/strad={cnts}) = {mp.nstr(f_h_lb, 15)} (exact {F_half_exact:.15f}, loss={float(F_half_exact - float(f_h_lb)):.3e})")

# Build rigorous F lower-bound table on s_j in [-9.0, 4.0] (261 nodes, ds = 0.05)
s_nodes = np.linspace(-9.0, 4.0, 261)
u_nodes_lo = []
u_nodes_hi = []
F_nodes_lb = []
for sv in s_nodes:
    si = IV.mpf(float(sv))
    ui = iv_Phi(si)
    # Build chord table: we evaluate F at exact point u_i (interval [ui.a, ui.b]);
    # to be 100% rigorous between nodes, we compute min_u_in_ui F_lb(ui)!
    # Better: just use exact rational/float midpoint inside ui? NO, passing ui interval into iv_F_cert_lb
    # automatically encloses F(u) for ALL u in ui, guaranteeing there exists u_j in ui with F(u_j) >= flb!
    # Wait: for chord lower bound, we need F(u_j) >= flb at a SPECIFIC u_j!
    # Fix: pick u_j = IV.mpf(ui.a) (a single exact binary float!) and keep sorted u_j.
    u_pt = IV.mpf(ui.a)
    if u_pt.a <= 0 or u_pt.a >= 1:
        continue
    flb, _ = iv_F_cert_lb(u_pt)
    u_nodes_lo.append(u_pt.a)
    F_nodes_lb.append(flb)

# Add endpoints (0, 0) and (1, 0)
u_tab = [IV.mpf(0).a] + u_nodes_lo + [IV.mpf(1).a]
F_tab = [IV.mpf(0).a] + F_nodes_lb + [IV.mpf(0).a]
# Verify strictly increasing u_tab
assert all(u_tab[i] < u_tab[i + 1] for i in range(len(u_tab) - 1))
# Precompute chord slopes on each interval [u_tab[i], u_tab[i+1]] rigorously
slopes = []
for i in range(len(u_tab) - 1):
    # lower bound on chord value: use interval arithmetic!
    u0, u1 = IV.mpf(u_tab[i]), IV.mpf(u_tab[i + 1])
    f0, f1 = IV.mpf(F_tab[i]), IV.mpf(F_tab[i + 1])
    slopes.append((u0, u1, f0, f1))

import bisect
def F_chord_lb(x_mpf):
    # Given exact mpmath scalar x_mpf in [0, 1], returns rigorous lower bound on F(x_mpf)
    if x_mpf <= 0 or x_mpf >= 1:
        return IV.mpf(0).a
    i = bisect.bisect_right(u_tab, x_mpf) - 1
    i = max(0, min(len(slopes) - 1, i))
    u0, u1, f0, f1 = slopes[i]
    xi = IV.mpf(x_mpf)
    # convex combination (1 - t)*f0 + t*f1 with t = (x - u0)/(u1 - u0)
    t = (xi - u0) / (u1 - u0)
    val = (ONE - t) * f0 + t * f1
    return max(IV.mpf(0).a, val.a)

# Rigorous radial lower Riemann sum at sigma = 217/1000 on [0, 3] with N_r = 3000 equal bins
sig_iv = IV.mpf(217) / IV.mpf(1000)
vol_ratio = IV.mpf(3) / (IV.mpf(4) * IV.pi)
R_iv = IV.exp(IV.log(vol_ratio) / IV.mpf(3))
assert (R_iv ** 3).a <= vol_ratio.a and vol_ratio.b <= (R_iv ** 3).b
print(f"R_iv = [{mp.nstr(R_iv.a, 18)}, {mp.nstr(R_iv.b, 18)}]")
N_r = 6000
R_max = IV.mpf(3)
# Evaluate q(rho_k) rigorously at grid points k = 0..N_r
q_pts = []
# k = 0: q(0) = erf(z/sqrt2) - sqrt(2/pi)*z*exp(-z^2/2); by Anderson's inequality q(0) >= q(rho_1).
for k in range(1, N_r + 1):
    rk = R_max * IV.mpf(k) / IV.mpf(N_r)
    q_pts.append(iv_q_closed(rk, sig_iv, R_iv))

# Exact spherical-shell integral on [rho_k, rho_{k+1}]: int_{rho_k}^{rho_{k+1}} rho^2 drho = (rho_{k+1}^3 - rho_k^3)/3.
# For k=0, bound q(0) above by 1 (and below by q(rho_1)) so the tiny innermost ball [0, rho_1] is included rigorously!
rad_sum = IV.mpf(0)
r1 = R_max / IV.mpf(N_r)
f_min0 = min(F_chord_lb(max(IV.mpf(0).a, q_pts[0].a)), F_chord_lb(ONE.b))
rad_sum += (r1 ** 3 / IV.mpf(3)) * IV.mpf(f_min0)
for k in range(1, N_r):
    rk = R_max * IV.mpf(k) / IV.mpf(N_r)
    rk1 = R_max * IV.mpf(k + 1) / IV.mpf(N_r)
    q_hi = min(ONE.b, q_pts[k - 1].b)
    q_lo = max(IV.mpf(0).a, q_pts[k].a)
    # By concavity of F, min_{q in [q_lo, q_hi]} F(q) is attained at endpoints q_lo or q_hi!
    f_min = min(F_chord_lb(q_lo), F_chord_lb(q_hi))
    rad_sum += ((rk1 ** 3 - rk ** 3) / IV.mpf(3)) * IV.mpf(f_min)

pref = (IV.sqrt(TWO) / sig_iv) * IV.mpf(4) * IV.pi
B_cert_lb = (pref * rad_sum).a
print(f"F table: {len(u_nodes_lo)} interior nodes (155 t-segs each), N_r={N_r} radial bins")
print(f"sigma = 217/1000: RIGOROUS B >= {mp.nstr(B_cert_lb, 18)}")
print(f"q(3) enclosure: [{mp.nstr(q_pts[-1].a, 10)}, {mp.nstr(q_pts[-1].b, 10)}]")
print(f"Interval cert elapsed: {time.perf_counter() - t_iv0:.2f}s  |  Total elapsed: {time.perf_counter() - t0:.2f}s")
