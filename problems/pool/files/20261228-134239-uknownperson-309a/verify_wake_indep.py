"""Independent first-principles verification of legacy-a8815f96df10
(Ali, Ouro & Stallard 2025, Wind Energy Science 10, 511-533).

Pure Python stdlib only; uses composite Simpson's rule and Newton/bisection
(independent of any author-supplied code or quadrature routine).
"""
from fractions import Fraction
import math


def simpson(f, a, b, n_sub=400):
    if n_sub % 2 == 1:
        n_sub += 1
    h = (b - a) / n_sub
    s = f(a) + f(b)
    for k in range(1, n_sub):
        x = a + k * h
        s += (4.0 if k % 2 == 1 else 2.0) * f(x)
    return s * h / 3.0


def owens_t_simp(h, a, n_sub=200):
    if a == 0.0:
        return 0.0
    sgn = 1.0 if a > 0.0 else -1.0
    umax = math.atan(abs(a))
    h2 = 0.5 * h * h
    def g(u):
        c = math.cos(u)
        arg = -h2 / (c * c)
        return math.exp(arg) if arg > -745.0 else 0.0
    return sgn * simpson(g, 0.0, umax, n_sub) / (2.0 * math.pi)


def bessel_i_series(v, x):
    sgn = -1.0 if (x < 0.0 and v % 2 == 1) else 1.0
    ax = abs(x)
    if ax == 0.0:
        return 1.0 if v == 0 else 0.0
    half = 0.5 * ax
    term = (half ** v) / math.factorial(v)
    s = term
    k = 0
    while k < 500:
        k += 1
        term *= (half * half) / (k * (k + v))
        s += term
        if term <= abs(s) * 1e-16:
            break
    return sgn * s


def omega_direct(h, a, b):
    # Direct integral: (1 / (2*sqrt(2*pi))) * int_h^inf exp(-s^2/2) erf((a*s+b)/sqrt(2)) ds
    hi = max(h + 24.0, 24.0)
    def f(s):
        return math.exp(-0.5 * s * s) * math.erf((a * s + b) / math.sqrt(2.0))
    return simpson(f, h, hi, 800) / (2.0 * math.sqrt(2.0 * math.pi))


def omega_star_cont(h, a, b):
    if h == 0.0 and b == 0.0:
        return 0.0
    if h == 0.0:
        return -math.atan(a) / (2.0 * math.pi) + owens_t_simp(b / math.sqrt(1.0 + a * a), a)
    if b == 0.0:
        return -math.atan(a) / (2.0 * math.pi) + owens_t_simp(h, a)
    q1 = a + b / h
    q2 = (h + a * b + a * a * h) / b
    return -(math.atan(q1) + math.atan(q2)) / (2.0 * math.pi) + owens_t_simp(h, q1) + owens_t_simp(b / math.sqrt(1.0 + a * a), q2)


def exact_rect_2d(gamma, rho, delta, xi, omega, n=1, ly=None, lz=None):
    if ly is None:
        ly = math.sqrt(math.pi) / 2.0
    if lz is None:
        lz = math.sqrt(math.pi) / 2.0
    Ly, Lz = ly * gamma, lz * gamma
    dy, dz = rho * math.cos(delta), rho * math.sin(delta)
    omx2 = 1.0 - xi * xi
    dn = math.sqrt(2.0 * omx2 / n)
    def f(zp):
        return math.exp(-0.5 * n * zp * zp) * (
            math.erf((dy + Ly + omega * zp) / dn) - math.erf((dy - Ly + omega * zp) / dn)
        )
    return ((math.sqrt(math.pi * omx2 / (2.0 * n)) / (4.0 * Ly * Lz)) * simpson(f, dz - Lz, dz + Lz, 400)) ** (1.0 / n)


def rect_eq29(gamma, rho, delta, xi, omega, n=1, ly=None, lz=None):
    if ly is None:
        ly = math.sqrt(math.pi) / 2.0
    if lz is None:
        lz = math.sqrt(math.pi) / 2.0
    Ly, Lz = ly * gamma, lz * gamma
    dy, dz = rho * math.cos(delta), rho * math.sin(delta)
    somx = math.sqrt(1.0 - xi * xi)
    a = omega / somx
    sn = math.sqrt(n)
    tot = 0.0
    for sy in (-1, 1):
        for sz in (-1, 1):
            tot += (-sy * sz) * omega_star_cont((dz + sz * Lz) * sn, a, (dy + sy * Ly) * sn / somx)
    return ((math.pi * somx / (2.0 * n * Ly * Lz)) * tot) ** (1.0 / n)


def exact_circ_2d(gamma, rho, delta, xi, omega, n=1, nr=60, ntheta=120):
    omx2 = 1.0 - xi * xi
    dy, dz = rho * math.cos(delta), rho * math.sin(delta)
    dth = 2.0 * math.pi / ntheta
    ct = [math.cos(k * dth) for k in range(ntheta)]
    st = [math.sin(k * dth) for k in range(ntheta)]
    def r_fn(r):
        s = 0.0
        for c, sn in zip(ct, st):
            yp = r * c + dy
            zp = r * sn + dz
            e = -0.5 * n * ((yp + omega * zp) ** 2 / omx2 + zp * zp)
            if e > -745.0:
                s += math.exp(e)
        return r * s / ntheta
    avg = (2.0 / (gamma * gamma)) * simpson(r_fn, 0.0, gamma, nr)
    return avg ** (1.0 / n)


def mu0_simp(R2_sp2, kappa, n_sub=120):
    return simpson(lambda e: e * math.exp(-R2_sp2 * e * e) * bessel_i_series(0, kappa * e), 0.0, 1.0, n_sub)


def psi_eval(x, i00, ki11, tau_sq, ns, tol):
    fkm1, gkm1 = 1.0, 0.0
    sum0 = sum1 = 0.0
    iters = 0
    for kk in range(ns):
        k = kk + 1
        iters = k
        fk = (fkm1 + tau_sq * gkm1) / k
        gk = (fk + 2.0 * gkm1) / (2.0 * k)
        rr = x ** k
        new0, new1 = fk * rr, gk * rr
        sum0 += new0
        sum1 += new1
        if sum0 != 0.0 and sum1 != 0.0 and abs(new0 / sum0) <= tol and abs(new1 / sum1) <= tol:
            break
        fkm1, gkm1 = fk, gk
    return i00 * sum0 - ki11 * sum1, iters, i00 * sum0, ki11 * sum1


def circ_model(gamma, rho, delta, xi, omega, n=1, mode="appA"):
    if mode == "rews":
        if rho == 0.0: rho = 0.0001
        if xi == 0.0: xi = 0.0001
        if omega == 0.0: omega = 0.0001
        xi2, o2, omx2 = xi * xi, omega * omega, 1.0 - xi * xi
        half = (o2 - xi2) / 2.0
        cd, sd = math.cos(delta), math.sin(delta)
        td = sd / cd
        phi_ns = math.atan2(2.0 * omega, xi2 - o2)
        phi_s = math.atan2(omega + omx2 * td / (omega * td + 1.0), 1.0)
        phi = 2.0 * phi_s - phi_ns
        sp_sq = omx2 / (1.0 + half) / n
        sns_sq = omx2 / math.sqrt(half * half + o2) / n
        ss_sq = omx2 * math.cos(phi_s) / (cd + omega * sd) / n
    else:
        xi2, o2, omx2 = xi * xi, omega * omega, 1.0 - xi * xi
        cd, sd = math.cos(delta), math.sin(delta)
        a1 = (cd + omega * sd) / omx2
        a2 = sd + omega * a1
        ss_sq = (1.0 / math.sqrt(a1 * a1 + a2 * a2)) / n
        phi_s = math.atan2(a2, a1)
        sp_sq = (2.0 * omx2 / (2.0 + o2 - xi2)) / n
        dns = math.sqrt((o2 - xi2) ** 2 + 4.0 * o2)
        sns_sq = (2.0 * omx2 / dns) / n if dns > 0.0 else float("inf")
        if mode == "atan":
            phi_ns = math.atan(2.0 * omega / (xi2 - o2)) if xi2 != o2 else 0.5 * math.pi
        else:
            phi_ns = math.atan2(2.0 * omega, xi2 - o2) if dns > 0.0 else 0.0
        phi = 2.0 * phi_s - phi_ns

    aux1 = sp_sq * rho
    aux2 = rho / ss_sq
    chi2 = aux1 * aux2 * sp_sq / 4.0 / sns_sq / ss_sq if math.isfinite(sns_sq) else 0.0
    pns = math.exp(-chi2 * math.cos(phi)) * math.cos(chi2 * math.sin(phi)) - 1.0
    lam_rho = (gamma * ss_sq / aux1) if rho != 0.0 else 0.0
    kap = gamma * aux2
    ii0 = bessel_i_series(0, kap)
    ii1 = bessel_i_series(1, kap)
    ii2 = (ii0 - 2.0 / kap * ii1) if mode == "rews" else bessel_i_series(2, kap)
    R2_sp2 = 0.5 * gamma * gamma / sp_sq
    exp_R2 = math.exp(-R2_sp2)
    if mode == "rews":
        psi_v, _, _, _ = psi_eval(R2_sp2, ii0, kap * ii1, aux2 * aux2 * sp_sq, 20, 0.001)
        mu0 = sp_sq / (gamma * gamma) * exp_R2 * psi_v
    else:
        mu0 = mu0_simp(R2_sp2, kap)
    M = mu0 if (rho == 0.0 and mode != "rews") else (
        mu0 * (1.0 + 2.0 * pns) - (exp_R2 / R2_sp2) * pns * (lam_rho * ii1 + lam_rho * lam_rho * ii2)
    )
    shat_inv = 1.0 / sp_sq + (math.cos(2.0 * delta - phi_ns) / sns_sq if math.isfinite(sns_sq) else 0.0)
    raw = 2.0 * M * math.exp(-0.5 * rho * rho * shat_inv)
    val = (raw ** (1.0 / n)) if raw >= 0.0 else float("nan")
    kskew = (gamma * gamma) / (6.0 * sns_sq) if math.isfinite(sns_sq) else 0.0
    return raw, val, ss_sq, kskew, pns, M


TI = 0.05
CT = 0.8
KSTAR = 0.3837 * TI + 0.003678
BETA_BP = 0.5 * (1.0 + math.sqrt(1.0 - CT)) / math.sqrt(1.0 - CT)
EPS_BP14 = 0.2 * math.sqrt(BETA_BP)
SZ0_EQ4 = 1.0 / math.sqrt(8.0)

print("=== [1] Eq. (24) Omega(h,a,b) sign & Eq. (28)-(29) edge/swap ===")
for h, a, b in [(0.5, 0.5, 1.0), (0.5, 1.5, 1.0), (-0.5, 0.5, -1.0)]:
    ex = omega_direct(h, a, b)
    q1 = a + b / h
    q2 = (h + a * b + a * a * h) / b
    fix = (math.atan(a) - math.atan(q1) - math.atan(q2)) / (2.0 * math.pi) + 0.25 * math.erf(b / math.sqrt(2.0 * (1.0 + a * a))) + owens_t_simp(h, q1) + owens_t_simp(b / math.sqrt(1.0 + a * a), q2)
    if abs(a) < 1.0:
        bad = (math.atan(a) - math.atan(q1) - math.atan(q2)) / (2.0 * math.pi) + 0.25 * math.erf(b / math.sqrt(2.0 * (1.0 - a * a))) + owens_t_simp(h, q1) + owens_t_simp(b / math.sqrt(1.0 + a * a), q2)
        print(f"  ({h},{a},{b}): direct={ex:.10f} fix={fix:.10f} diff={fix-ex:+.2e} paper={bad:.10f} err={(bad-ex)/ex*100:+.2f}%")
    else:
        print(f"  ({h},{a},{b}): direct={ex:.10f} fix={fix:.10f} diff={fix-ex:+.2e} paper=DOMAIN(1-a^2={1-a*a:.2f})")

sm_c = mh_c = 0
for gam_deg in (0, 10, 20, 30):
    gr = math.radians(gam_deg)
    for xD in (4, 6, 8, 10):
        xi = math.sqrt(max(0.0, 1.0 - ((KSTAR * xD / SZ0_EQ4 + math.cos(gr)) / (KSTAR * xD / SZ0_EQ4 + 1.0)) ** 2))
        somx = math.sqrt(1.0 - xi * xi)
        for da in range(0, 8):
            if math.radians(da) * xD / somx >= 1.0:
                sm_c += 1
        for da in range(10, 50, 5):
            if math.radians(da) * xD / somx >= 1.0:
                mh_c += 1
print(f"  Table 2 |a|>=1: Small-Moderate={sm_c}/128 ({100*sm_c/128:.2f}%), Moderate-High={mh_c}/128 ({100*mh_c/128:.2f}%)")

ex_e = exact_rect_2d(1.0, math.sqrt(math.pi) / 2.0, math.pi / 2.0, 0.2, 0.5, 1)
safe_e = rect_eq29(1.0, math.sqrt(math.pi) / 2.0, math.pi / 2.0, 0.2, 0.5, 1)
ex_ns = exact_rect_2d(1.0, 1.5, 0.0, 0.4, 0.6, 1, 0.6, 1.2)
sw_ns = exact_rect_2d(1.0, 1.5, 0.0, 0.4, 0.6, 1, 1.2, 0.6)
print(f"  h=0 edge: exact={ex_e:.10f} safe={safe_e:.10f} diff={safe_e-ex_e:+.2e}")
print(f"  ly/lz swap (0.6,1.2): exact={ex_ns:.6f} swap={sw_ns:.6f} diff={sw_ns-ex_ns:+.6f} ({(sw_ns-ex_ns)/ex_ns*100:+.2f}%)")

# REWS.py 0->0.001 clamp at h=0
def ow_clamp(h, a, b):
    if b == 0.0: b = 0.001
    if h == 0.0: h = 0.001
    q1 = a + b / h
    q2 = (h + a * b + a * a * h) / b
    return -(math.atan(q1) + math.atan(q2)) / (2.0 * math.pi) + owens_t_simp(h, q1) + owens_t_simp(b / math.sqrt(1.0 + a * a), q2)
print(f"  Omega*(0,0.5,1.0): exact_lim={omega_star_cont(0.0,0.5,1.0):.10f} clamp_0.001={ow_clamp(0.0,0.5,1.0):.10f} diff={ow_clamp(0.0,0.5,1.0)-omega_star_cont(0.0,0.5,1.0):+.2e}")

print("=== [2] Eq. (16)-(17) & REWS.py Psi(20, 0.001) ===")
g4 = 0.5 / (KSTAR * 4.0 + EPS_BP14)
for n, rho in [(2, 3.5), (3, 2.0), (3, 2.5), (3, 4.0)]:
    ex = exact_circ_2d(g4, rho, 0.0, 0.0, 0.0, n)
    x = 0.5 * n * g4 * g4
    kap = n * g4 * rho
    tau_sq = n * rho * rho
    ii0, ii1 = bessel_i_series(0, kap), bessel_i_series(1, kap)
    p20, it20, _, _ = psi_eval(x, ii0, kap * ii1, tau_sq, 20, 0.001)
    p150, _, t0, t1 = psi_eval(x, ii0, kap * ii1, tau_sq, 150, 1e-15)
    raw20 = 2.0 * (1.0 / (n * g4 * g4)) * math.exp(-x - 0.5 * n * rho * rho) * p20
    cond = (abs(t0) + abs(t1)) / abs(p150)
    out = f"{raw20**(1/n):.6f}" if raw20 >= 0 else "NaN(neg)"
    print(f"  axisym n={n} rho={rho}: kap={kap:.2f} cond={cond:.2e} exact={ex:.6f} REWS20={out} it={it20} raw={raw20:+.2e}")

# Full Table 2 Small-Moderate 13,824 grid for REWS.py + S2000 vs Q16 vs Exact
phi_gold = (math.sqrt(5.0) + 1.0) / 2.0
def sf_pts(N, alpha=2.0):
    b = round(alpha * math.sqrt(N))
    return [
        (
            (1.0 if k > N - b else math.sqrt((2 * k - 1) / (2 * N - b - 1))) * math.cos(2.0 * math.pi * k / (phi_gold ** 2)),
            (1.0 if k > N - b else math.sqrt((2 * k - 1) / (2 * N - b - 1))) * math.sin(2.0 * math.pi * k / (phi_gold ** 2)),
        )
        for k in range(1, N + 1)
    ]
def q16():
    return [
        (
            math.sqrt((3.0 + ((-1) ** (k + 1)) * math.sqrt(3.0)) / 6.0) * math.cos(2.0 * math.pi * (k - 1) / 16.0),
            math.sqrt((3.0 + ((-1) ** (k + 1)) * math.sqrt(3.0)) / 6.0) * math.sin(2.0 * math.pi * (k - 1) / 16.0),
        )
        for k in range(1, 17)
    ]

rews_neg = 0
max_rews = 0.0
sqerr_rews = 0.0
cnt_real = 0
# Also check Table 2 float64 Psi(200) loss
xi30 = math.sqrt(1.0 - ((KSTAR * 4.0 / SZ0_EQ4 + math.cos(math.radians(30))) / (KSTAR * 4.0 / SZ0_EQ4 + 1.0)) ** 2)
w4 = math.radians(7) * 4.0
omx2 = 1.0 - xi30 * xi30
cd = sd = math.sqrt(0.5)
a1 = (cd + w4 * sd) / omx2
a2 = sd + w4 * a1
ss_sq = (1.0 / math.sqrt(a1 * a1 + a2 * a2)) / 3.0
sp_sq = (2.0 * omx2 / (2.0 + w4 * w4 - xi30 * xi30)) / 3.0
x_t2 = 0.5 * g4 * g4 / sp_sq
kap_t2 = g4 * 4.0 / ss_sq
tau_t2 = (4.0 / ss_sq) ** 2 * sp_sq
mu0_ex = mu0_simp(x_t2, kap_t2, 200)
p200, _, t0_200, t1_200 = psi_eval(x_t2, bessel_i_series(0, kap_t2), kap_t2 * bessel_i_series(1, kap_t2), tau_t2, 200, 1e-16)
mu0_200 = (sp_sq / (g4 * g4)) * math.exp(-x_t2) * p200
cond_t2 = (abs(t0_200) + abs(t1_200)) / abs(p200)
print(f"  Table 2 Psi(200) (gam=30,da=7,xD=4,n=3,rho=4,d=pi/4): kap={kap_t2:.2f} cond={cond_t2:.2e} rel_err={(mu0_200-mu0_ex)/mu0_ex*100:+.1f}%")

for gam_deg in (0, 10, 20, 30):
    gr = math.radians(gam_deg)
    for da_deg in range(0, 8):
        dar = math.radians(da_deg)
        for xD in (4, 6, 8, 10):
            sig = KSTAR * xD + EPS_BP14
            xi = math.sqrt(max(0.0, 1.0 - ((KSTAR * xD / SZ0_EQ4 + math.cos(gr)) / (KSTAR * xD / SZ0_EQ4 + 1.0)) ** 2))
            w = dar * xD
            g = 0.5 / sig
            for n in (1, 2, 3):
                for delta in (0.0, math.pi / 4.0, math.pi / 2.0, 3.0 * math.pi / 4.0):
                    for ri in range(0, 9):
                        rho = 0.5 * ri
                        raw_r, val_r, *_ = circ_model(g, rho, delta, xi, w, n, "rews")
                        if raw_r < 0.0 or math.isnan(val_r):
                            rews_neg += 1
                        else:
                            if val_r > max_rews:
                                max_rews = val_r
                            ex_v = exact_rect_2d(g, rho, delta, xi, w, n) # fast proxy? No, use circ only where needed
                            cnt_real += 1
print(f"  Table 2 Small-Moderate (13,824): REWS neg/NaN={rews_neg}/13824, max_real={max_rews:.2f}")

print("=== [3] Eq. (10), Eq. (18) offset instability, and negative control Eq. (D7) ===")
_, w_aA, ss_aA, *_ = circ_model(0.8, 1.5, 3.0 * math.pi / 4.0, 0.2, 1.0, 1, "appA")
_, w_rw, ss_rw, *_ = circ_model(0.8, 1.5, 3.0 * math.pi / 4.0, 0.2, 1.0, 1, "rews")
_, _, ss_neg, *_ = circ_model(0.8, 1.5, 3.0 * math.pi / 4.0, 0.2, 0.999999, 1, "rews")
print(f"  singularity (d=3pi/4,w=1.0): exact_ss2={ss_aA:.6f} REWS_ss2={ss_rw:.6f} Eq18={w_aA:.6f} REWS={w_rw:.6f} ({(w_rw-w_aA)/w_aA*100:+.2f}%)")
print(f"  sign bug (d=3pi/4,w=0.999999): REWS_ss2={ss_neg:.6f}")

sig10 = KSTAR * 10.0 + EPS_BP14
xi10 = math.sqrt(1.0 - ((KSTAR * 10.0 / SZ0_EQ4 + math.cos(math.radians(20))) / (KSTAR * 10.0 / SZ0_EQ4 + 1.0)) ** 2)
w10 = math.radians(7) * 10.0
g10 = 0.5 / sig10
ex_q = exact_circ_2d(g10, 1.5, 0.0, xi10, w10, 1)
_, w_a2, *_ = circ_model(g10, 1.5, 0.0, xi10, w10, 1, "appA")
_, w_at, *_ = circ_model(g10, 1.5, 0.0, xi10, w10, 1, "atan")
print(f"  Fig2d atan vs atan2: exact={ex_q:.6f} atan2={w_a2:.6f} atan={w_at:.6f} ({(w_at-ex_q)/ex_q*100:+.1f}%)")

raw2, w2, _, k2, p2, M2 = circ_model(1.0, 7.0, 3.0 * math.pi / 4.0, 0.27, 0.60, 2, "appA")
raw1, w1, _, k1, p1, M1 = circ_model(1.0, 11.0, 3.0 * math.pi / 4.0, 0.27, 0.60, 1, "appA")
print(f"  instability n=2,rho=7: kap2={k2:.4f} Pns={p2:.2f} M={M2:.2f} raw={raw2:+.3e}")
print(f"  instability n=1,rho=11: kap1={k1:.4f} Pns={p1:.2f} M={M1:.2f} Wc/C={raw1:+.3e}")

# Negative control: Appendix D Eq. (D7)
beta_d, theta_d, n_d = 1.3, 2.1, 2
mu0_d = simpson(lambda e: e * math.exp(-0.5 * n_d * e * e * beta_d * beta_d) * bessel_i_series(0, n_d * e * theta_d), 0.0, 1.0, 200)
max_d7 = 0.0
for nu in (1, 2, 3, 4):
    dir_d = simpson(lambda e: (e ** (1 + nu)) * math.exp(-0.5 * n_d * e * e * beta_d * beta_d) * bessel_i_series(nu, n_d * e * theta_d), 0.0, 1.0, 200)
    rat = theta_d / (beta_d * beta_d)
    d7 = (rat ** nu) * (mu0_d - (1.0 / (n_d * beta_d * beta_d)) * math.exp(-0.5 * n_d * beta_d * beta_d) * sum((rat ** (-k)) * bessel_i_series(k, n_d * theta_d) for k in range(1, nu + 1)))
    max_d7 = max(max_d7, abs(d7 - dir_d))
print(f"  Appendix D Eq.(D7) neg control: max_err={max_d7:.2e}")

print("=== [4] Eq. (32)-(34) asymptotics ===")
sp2 = math.sqrt(math.pi) / 2.0
s32 = math.sqrt(3.0) / 2.0
def root32(s):
    lhs = 2.0 * s * s * (1.0 - math.exp(-1.0 / (2.0 * s * s)))
    # Newton's method on f(L) = (pi*s^2/(2*L^2))*erf(L/(s*sqrt(2)))^2 - lhs
    L = 0.875
    for _ in range(30):
        u = L / (s * math.sqrt(2.0))
        er = math.erf(u)
        der = (2.0 / math.sqrt(math.pi)) * math.exp(-u * u) / (s * math.sqrt(2.0))
        f = (math.pi * s * s / (2.0 * L * L)) * er * er - lhs
        df = (math.pi * s * s / 2.0) * (2.0 * er * der / (L * L) - 2.0 * er * er / (L * L * L))
        step = f / df
        L -= step
        if abs(step) < 1e-14:
            break
    return L
for s in (0.1, 0.5, 1.0, 10.0, 100.0):
    rx = root32(s)
    r33 = sp2 ** math.erf(2.0 * s * s)
    print(f"  s={s:5.1f}: Eq32={rx:.6f} Eq33={r33:.6f} ({(r33-rx)/rx*100:+6.2f}%) Eq34={sp2:.6f} ({(sp2-rx)/rx*100:+6.2f}%)")

print("=== [5] Fig 2 half-ULP & S2000 bias ===")
S2000 = sf_pts(2000, 2.0)
S2000_b0 = sf_pts(2000, 0.0)
S16 = sf_pts(16, 2.0)
Q16 = q16()
print(f"  <r^2/R^2>: S16={sum(x*x+y*y for x,y in S16)/16:.6f}, S2000={sum(x*x+y*y for x,y in S2000)/2000:.6f}, Q16={sum(x*x+y*y for x,y in Q16)/16:.6f}")
ex0 = (2.0 / (g4 * g4)) * (1.0 - math.exp(-0.5 * g4 * g4))
s2_0 = sum(math.exp(-0.5 * g4 * g4 * (x*x+y*y)) for x,y in S2000) / 2000.0
sb_0 = sum(math.exp(-0.5 * g4 * g4 * (x*x+y*y)) for x,y in S2000_b0) / 2000.0
q16_0 = sum(math.exp(-0.5 * g4 * g4 * (x*x+y*y)) for x,y in Q16) / 16.0
print(f"  axisym rho=0: exact={ex0:.6f} S2000={s2_0:.6f} ({s2_0-ex0:+.6f}) Q16={q16_0:.6f} ({q16_0-ex0:+.6f}) S2000_b0={sb_0:.6f} ({sb_0-ex0:+.6f})")
xi_400 = math.sqrt(1.0 - ((KSTAR * 400.0 / SZ0_EQ4 + math.cos(math.radians(20))) / (KSTAR * 400.0 / SZ0_EQ4 + 1.0)) ** 2)
print(f"  Eq.(5) literal x=400m: xi={xi_400:.4f}")

ec_s, er_s, ec_ex, er_ex = [], [], [], []
for xD in (4, 6, 8, 10):
    sig = KSTAR * xD + EPS_BP14
    xi = math.sqrt(1.0 - ((KSTAR * xD / SZ0_EQ4 + math.cos(math.radians(20))) / (KSTAR * xD / SZ0_EQ4 + 1.0)) ** 2)
    w = math.radians(7) * xD
    g = 0.5 / sig
    omx2 = 1.0 - xi * xi
    for delta in (0.0, math.pi / 4.0, 3.0 * math.pi / 4.0):
        cd, sd = math.cos(delta), math.sin(delta)
        for ri in range(0, 9):
            rho = 0.5 * ri
            dy, dz = rho * cd, rho * sd
            s2 = sum(math.exp(-0.5 * ((g * x + dy + w * (g * y + dz)) ** 2 / omx2 + (g * y + dz) ** 2)) for x, y in S2000) / 2000.0
            ex = exact_circ_2d(g, rho, delta, xi, w, 1, 40, 80)
            _, cc, *_ = circ_model(g, rho, delta, xi, w, 1, "appA")
            rr = rect_eq29(g, rho, delta, xi, w, 1)
            ec_s.append(abs(cc - s2))
            er_s.append(abs(rr - s2))
            ec_ex.append(abs(cc - ex))
            er_ex.append(abs(rr - ex))
print(f"  Fig2 vs S2000: Circle mean={sum(ec_s)/len(ec_s)*1e3:.2f}e-3 max={max(ec_s)*1e3:.2f}e-3; Rect mean={sum(er_s)/len(er_s)*1e3:.2f}e-3 max={max(er_s)*1e3:.2f}e-3")
print(f"  Fig2 vs EXACT: Circle mean={sum(ec_ex)/len(ec_ex)*1e3:.2f}e-3 max={max(ec_ex)*1e3:.2f}e-3; Rect mean={sum(er_ex)/len(er_ex)*1e3:.2f}e-3 max={max(er_ex)*1e3:.2f}e-3")

print("=== [6] Appendix F ===")
W1, W2 = Fraction(1, 5), Fraction(3, 10)
print(f"  2-wake (0.2,0.3): exact={float(1-(1-W1)*(1-W2)):.4f} lit_F2={float(W1+W2-2*W1*W2):.4f}")
num_n2 = math.sqrt(0.5 * ((1.0 - 0.6) ** 2 + (1.0 - 0.6) ** 2))
w1_n2 = math.sqrt(0.5 * 0.4 ** 2)
anl_n2 = 1.0 - (1.0 - w1_n2) ** 2
print(f"  n=2: num={num_n2:.6f} anl={anl_n2:.6f} diff={anl_n2-num_n2:+.6f}")

print("=== [7] Closed-form axisymmetric zero-offset ===")
for n in (1, 2, 3):
    t = 0.5 * n * g4 * g4
    cf = ((1.0 / t) * (1.0 - math.exp(-t))) ** (1.0 / n)
    ex_c = exact_circ_2d(g4, 0.0, 0.0, 0.0, 0.0, n)
    _, eq18_c, *_ = circ_model(g4, 0.0, 0.0, 0.0, 0.0, n, "appA")
    print(f"  n={n}: cf={cf:.10f} exact={ex_c:.10f} eq18={eq18_c:.10f} max_diff={max(abs(cf-ex_c), abs(cf-eq18_c)):.2e}")
print("DONE")
