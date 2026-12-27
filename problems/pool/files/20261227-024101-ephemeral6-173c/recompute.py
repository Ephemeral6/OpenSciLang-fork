"""Independent recomputation for legacy-8aa4436c4dc5 (arXiv:2611.35205v1, Table 2 row 3).

Written from the paper's Eqs. (21), (24), (B1)-(B6), Tables 2-4; does not reuse the
original record's script. Run: python -B recompute.py
Requires numpy, scipy.
"""
import math
import sys

import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.special import beta as B, hyp2f1, gamma as G

Q = 11.95          # Halo 02, p. 9
RS = 27.1          # kpc, Table 3 NFW row (Halo 02 density-fit scale)
R200 = 427.0       # kpc, Fig. 1 caption
XV = R200 / RS     # r-hat at R200m
RESULTS = []


def report(name, got, ref, tol, rel=True):
    if ref is None:
        print(f"  {name}: {got:.6g}")
        return True
    d = abs(got - ref) / abs(ref) if rel else abs(got - ref)
    ok = d < tol
    RESULTS.append((name, ok))
    print(f"  {name}: {got:.6g}  (record {ref:.6g}, {'rel' if rel else 'abs'} diff {d:.2e}) -> {'AGREE' if ok else 'DIFFER'}")
    return ok


def consts(C, nu, q=Q):
    b = B(nu + 1.0, 1.5)
    k = 16.0 * math.sqrt(2.0) * math.pi ** 2 * C * math.sqrt(q) * b   # p. 13, x = sqrt(k) r-hat
    rho0 = 4.0 * math.sqrt(2.0) * math.pi * C * q ** 1.5 * b          # Eq. (21) at Psi=1, mu=0
    return k, rho0


def F(psi, nu, mu):
    return hyp2f1(nu + 1.0, mu, nu + 2.5, psi) if mu != 0 else 1.0


def integrate(nu, mu, x0, xmax, rtol=1e-11, atol=1e-14, dense=True):
    """Poisson Eq. (B1) in t = ln x with y = (Psi, m), m = -x^2 dPsi/dx."""
    n = nu + 1.5
    if mu == 0:
        # regular centre: Lane-Emden series
        psi0 = 1 - x0 ** 2 / 6 + n * x0 ** 4 / 120
        m0 = x0 ** 3 / 3 - n * x0 ** 5 / 30
    else:
        # singular cusp, 1-Psi = c x^s (B2): Psi^n F ~ A (1-Psi)^-(mu-3/2)
        a, b, cc = nu + 1.0, mu, nu + 2.5
        A = G(cc) * G(a + b - cc) / (G(a) * G(b))
        s = 2.0 / (mu - 0.5)
        c = (A / (s * (s + 1))) ** (1.0 / (mu - 0.5))
        psi0 = 1 - c * x0 ** s
        m0 = c * s * x0 ** (s + 1)

    def rhs(t, y):
        x = math.exp(t)
        p = y[0]
        src = p ** n * F(p, nu, mu) if p > 0 else 0.0
        return [-y[1] / x, x ** 3 * src]

    def hit(t, y):
        return y[0]
    hit.terminal = True
    hit.direction = -1
    sol = solve_ivp(rhs, (math.log(x0), math.log(xmax)), [psi0, m0], method="DOP853",
                    rtol=rtol, atol=atol, dense_output=dense, events=hit)
    return sol


def slope(sol, x, nu, mu):
    """gamma = -dln rho/dln r at x."""
    psi, m = sol.sol(math.log(x))
    n = nu + 1.5
    dpsi_dlnx = -m / x
    if mu == 0:
        dlnF = 0.0
    else:
        a, b, cc = nu + 1.0, mu, nu + 2.5
        dlnF = (a * b / cc) * hyp2f1(a + 1, b + 1, cc + 1, psi) / hyp2f1(a, b, cc, psi)
    return -(n / psi + dlnF) * dpsi_dlnx


# ---------------------------------------------------------------- positive controls
print("== Positive controls: analytic Lane-Emden ==")
s1 = integrate(-0.5, 0, 1e-4, 3.0)          # n = 1
xs = np.array([0.5, 1.5, 3.0])
err1 = max(abs(s1.sol(np.log(xs))[0] - np.sin(xs) / xs))
s5 = integrate(3.5, 0, 1e-4, 1e6)           # n = 5 Plummer
err5 = max(abs(s5.sol(np.log(xs))[0] - (1 + xs ** 2 / 3) ** -0.5))
m5 = s5.y[1, -1]
print(f"  n=1 max|Psi-sin x/x| = {err1:.2e};  n=5 max|Psi-Plummer| = {err5:.2e}; m(1e6) = {m5:.6f} vs sqrt3 = {math.sqrt(3):.6f}")
RESULTS.append(("LE n=1", err1 < 1e-8)); RESULTS.append(("LE n=5", err5 < 1e-8 and abs(m5 - math.sqrt(3)) < 1e-4))

# ---------------------------------------------------------------- claim 1 (structural)
print("== Claim 1: mu=0 polytrope with n = nu + 3/2 ==")
nu = 5.132
n = nu + 1.5
lam = 2 / (n - 1)
report("n", n, 6.632, 1e-6)
report("damping (n-5)/(n-1)", (n - 5) / (n - 1), 0.28977, 1e-4)
report("lambda", lam, 0.35511, 1e-4)
report("gamma_out = 2n/(n-1)", 2 * n / (n - 1), 2.35511, 1e-4)
report("mass exponent 3-gamma_out", 3 - 2 * n / (n - 1), 0.64489, 1e-4)
# check Eq.(21) reduces: numerical rho-hat via Eq.(19) integral vs closed form
C = 0.391
k, rho0 = consts(C, nu)
psi_t = 0.37
num = 4 * math.sqrt(2) * math.pi * C * Q ** 1.5 * quad(lambda e: e ** nu * math.sqrt(psi_t - e), 0, psi_t, epsabs=1e-14)[0]
print(f"  Eq.(19) numerical rho-hat(0.37) = {num:.10g}; polytrope rho0*Psi^n = {rho0 * psi_t ** n:.10g}")
RESULTS.append(("Eq19 reduces to polytrope", abs(num / (rho0 * psi_t ** n) - 1) < 1e-8))

# ---------------------------------------------------------------- claim 2 (Halo 02 numbers)
print("== Claim 2: Halo 02 integration (q=11.95, r_s=27.1 kpc, R200m=427 kpc) ==")
report("rho-hat(0)", rho0, 15.8087, 1e-4)
report("sigma_r(0) = (nu+5/2)^-1/2", (nu + 2.5) ** -0.5, 0.361977, 1e-5)
# sigma_r^2 from Eq.(24) by quadrature at Psi=0.5
p = 0.5
lhs = (8 * math.sqrt(2) * math.pi / 3) * Q ** 1.5 * C * quad(lambda e: e ** nu * (p - e) ** 1.5, 0, p, epsabs=1e-15)[0]
sig2 = lhs / (rho0 * p ** n)
report("sigma_r^2(0.5) via Eq.(24) quadrature vs Psi/(nu+5/2)", sig2, p / (nu + 2.5), 1e-8)


def halo_numbers(nu, C, q=Q, x0=1e-4, rtol=1e-11):
    k, rho0 = consts(C, nu, q)
    sk = math.sqrt(k)
    xv = sk * XV
    sol = integrate(nu, 0, x0, 1e7, rtol=rtol)
    truncated = sol.status == 1
    out = dict(sk=sk, rho0=rho0, truncated=truncated, xend=math.exp(sol.t[-1]))
    if xv < out["xend"]:
        out["g_vir"] = slope(sol, xv, nu, 0)
        out["M_vir"] = sol.sol(math.log(xv))[1] / sk          # M/(q rho_s r_s^3)
    out["M_end"] = sol.y[1, -1] / sk
    out["psi_min"] = float(sol.y[0].min())
    # local mass exponent at the end
    t2 = sol.t[-1]; t1 = t2 - math.log(10)
    m1, m2 = sol.sol(t1)[1], sol.y[1, -1]
    out["mass_exp_end"] = math.log(m2 / m1) / (t2 - t1)
    out["r_end_Mpc"] = out["xend"] / sk * RS / 1000
    out["sol"] = sol
    return out


h = halo_numbers(5.132, 0.391)
hf = halo_numbers(5.132, 0.391, x0=1e-5, rtol=1e-12)
print(f"  convergence (x0 1e-4 vs 1e-5, rtol 1e-11 vs 1e-12): dM_vir={abs(h['M_vir']-hf['M_vir']):.1e}, dM_end/M={abs(h['M_end']/hf['M_end']-1):.1e}")
print(f"  sqrt(k) = {h['sk']:.6f}; truncated={h['truncated']}; min Psi on [1e-4,1e7] = {h['psi_min']:.3e}")
RESULTS.append(("no truncation to x=1e7", (not h["truncated"]) and h["psi_min"] > 0))
report("gamma(R200m)", h["g_vir"], 1.6377, 1e-3, rel=False)
report("M-hat_vir", h["M_vir"], 0.6069, 1e-3)
report("M-hat(x=1e7)", h["M_end"], 2035.15, 1e-3)
report("r at x=1e7 [Mpc]", h["r_end_Mpc"], 66466.1, 1e-4)
report("M(1e7)/M_vir", h["M_end"] / h["M_vir"], 3353.3, 1e-3)
print(f"  local mass exponent over last decade = {h['mass_exp_end']:.4f} (asymptote 1-lambda = {1-lam:.4f}); slope at 1e7 = {slope(h['sol'], 1e7*0.999999, nu, 0):.5f} (record 2.19285)")
for lbl, nv, rv, rm, re_ in [("-0.019", 5.113, 1.6372, 0.6034, 1992.7), ("+0.019", 5.151, 1.6382, 0.6104, 2078.1)]:
    hh = halo_numbers(nv, 0.391)
    print(f"  nu{lbl}:")
    report(f"  gamma(R200m) nu{lbl}", hh["g_vir"], rv, 1e-3, rel=False)
    report(f"  M-hat_vir nu{lbl}", hh["M_vir"], rm, 1e-3)
    report(f"  M-hat(1e7) nu{lbl}", hh["M_end"], re_, 1e-3)

# ---------------------------------------------------------------- claim 3 (regression)
print("== Claim 3: fixed-C vs free-C power law fitted to Table 3 Form 1 on 400-pt grid ==")


def regress(lo=0.031, hi=0.996, Cf=1.910e-3, nuf=2.347, Cfix=0.391):
    e = np.linspace(lo, hi, 400)
    X = np.log10(e)
    Y = np.log10(Cf) + nuf * np.log10(e / (1 - e))
    c0 = math.log10(Cfix)
    nfix = float(np.sum((Y - c0) * X) / np.sum(X * X))
    msle_fix = float(np.mean((c0 + nfix * X - Y) ** 2))
    A = np.vstack([np.ones_like(X), X]).T
    (cf, nfree), *_ = np.linalg.lstsq(A, Y, rcond=None)
    msle_free = float(np.mean((cf + nfree * X - Y) ** 2))
    return nfix, msle_fix, 10 ** cf, float(nfree), msle_free


nfix, mfix, cfree, nfree, mfree = regress()
report("nu (C fixed 0.391)", nfix, 5.1175, 1e-3, rel=False)
report("proxy MSLE (C fixed)", mfix, 0.5292, 1e-3, rel=False)
report("C_free", cfree, 0.13334, 1e-3)
report("nu_free", nfree, 4.4345, 1e-3, rel=False)
report("proxy MSLE (free)", mfree, 0.4349, 1e-3, rel=False)
report("n_free = nu_free + 3/2", nfree + 1.5, 5.9345, 1e-3, rel=False)
hfree = halo_numbers(nfree, cfree)
report("free-C gamma(R200m)", hfree["g_vir"], 2.1904, 1e-3, rel=False)
report("free-C M-hat_vir", hfree["M_vir"], 0.7270, 1e-3)
report("free-C M-hat(1e7)", hfree["M_end"], 1472.8, 1e-3)
print(f"  exponent shift attributed to fixed intercept: {nfix - nfree:.4f} (record +0.68)")

# ---------------------------------------------------------------- claim 4 (cusp models)
print("== Claim 4: singular cusp integrator; positive control = Table 4 Form 1 ==")


def cusp(nu, mu, C, x0):
    k, _ = consts(C, nu)
    sk = math.sqrt(k)
    sol = integrate(nu, mu, x0, sk * XV * 1.01, rtol=1e-11)
    xv = sk * XV
    return dict(g_in=2 * (mu - 1.5) / (mu - 0.5), g_vir=slope(sol, xv, nu, mu),
                M_vir=sol.sol(math.log(xv))[1] / sk, status=sol.status)


for x0 in (1e-6, 1e-8):
    f1 = cusp(2.347, 2.347, 1.910e-3, x0)
    print(f"  Form 1 (x0={x0:g}): gamma_in={f1['g_in']:.4f} (Table 4 0.917), gamma(R200m)={f1['g_vir']:.4f} (Table 4 3.22), M_vir={f1['M_vir']:.4f}")
report("Form 1 gamma_in (Table 4)", f1["g_in"], 0.917, 6e-4, rel=False)
report("Form 1 gamma(R200m) (Table 4)", f1["g_vir"], 3.22, 6e-3, rel=False)
f2 = cusp(2.499, 2.226, 2.47e-3, 1e-8)
report("Form 2 gamma_in (Table 4)", f2["g_in"], 0.841, 6e-4, rel=False)
report("Form 2 gamma(R200m) (Table 4)", f2["g_vir"], 3.14, 6e-3, rel=False)
L10 = math.log(10)
pr = cusp(L10, L10, 1.920e-3, 1e-8)
pr2 = cusp(L10, L10, 1.920e-3, 1e-6)
print(f"  pysr-ratio (nu=mu=ln10, C=1.920e-3): M_vir={pr['M_vir']:.4f} (x0=1e-6: {pr2['M_vir']:.4f}), gamma(R200m)={pr['g_vir']:.4f}")
report("pysr-ratio M-hat_vir", pr["M_vir"], 1.8890, 2e-3)
report("M_vir ratio fitted/ratio", h["M_vir"] / pr["M_vir"], 0.321, 2e-3, rel=False)
# pysr-power truncation
kp, _ = consts(0.391, L10)
spw = integrate(L10, 0, 1e-4, 1e4)
x1 = math.exp(spw.t_events[0][0])
r_tr = x1 / math.sqrt(kp) * RS
print(f"  pysr-power (nu=ln10, mu=0, C=0.391): n={L10+1.5:.4f}, first zero x1={x1:.4f}, r_trunc={r_tr:.2f} kpc = {r_tr/R200:.4f} R200m")
report("pysr-power r_trunc [kpc]", r_tr, 52.4, 2e-3)
report("pysr-power r_trunc/R200m", r_tr / R200, 0.123, 1e-3, rel=False)

# ---------------------------------------------------------------- claim 5 (score)
print("== Claim 5: Eq.(18) score ==")
report("exp(0.849*2)", math.exp(0.849 * 2), 5.463, 1e-3)
report("2.658/0.483", 2.658 / 0.483, 5.503, 1e-3)

# ---------------------------------------------------------------- negative controls
print("== Negative controls (error injection): each must be flagged DIFFER ==")
neg = []
_, r_bad = consts(0.391, 5.132, q=4 * math.pi)
neg.append(abs(r_bad / 15.8087 - 1) > 1e-3)
print(f"  q=4*pi instead of 11.95: rho-hat(0)={r_bad:.4f} -> {'flagged' if neg[-1] else 'NOT flagged'}")
hb = halo_numbers(5.132, 1.910e-3)
neg.append(abs(hb["M_vir"] / 0.6069 - 1) > 1e-3)
print(f"  C=1.910e-3 instead of 0.391: M-hat_vir={hb['M_vir']:.4f} -> {'flagged' if neg[-1] else 'NOT flagged'}")
sb = integrate(3.0, 0, 1e-4, 1e7)       # n = 4.5 < 5 must truncate
neg.append(sb.status == 1)
print(f"  n=4.5 (<5): truncated at x={math.exp(sb.t[-1]):.4f} -> {'flagged (finite radius)' if neg[-1] else 'NOT flagged'}")
nb = regress(lo=0.03, hi=0.999)[0]
neg.append(abs(nb - 5.1175) > 1e-3)
print(f"  grid [0.03,0.999]: nu_fix={nb:.4f} -> {'flagged' if neg[-1] else 'NOT flagged'}")
nb2 = regress(nuf=2.5)[0]
neg.append(abs(nb2 - 5.1175) > 1e-3)
print(f"  Form 1 nu=2.5: nu_fix={nb2:.4f} -> {'flagged' if neg[-1] else 'NOT flagged'}")
fb = cusp(2.347, 2.347, 1.910e-3 * 2, 1e-8)
neg.append(abs(fb["g_vir"] - 3.22) > 6e-3)
print(f"  Form 1 with C doubled: gamma(R200m)={fb['g_vir']:.4f} -> {'flagged' if neg[-1] else 'NOT flagged'}")

print("== Summary ==")
bad = [nm for nm, ok in RESULTS if not ok]
print(f"  {sum(ok for _, ok in RESULTS)}/{len(RESULTS)} checks agree; negative controls flagged {sum(neg)}/{len(neg)}")
if bad:
    print("  DIFFER:", "; ".join(bad))
sys.exit(0)
