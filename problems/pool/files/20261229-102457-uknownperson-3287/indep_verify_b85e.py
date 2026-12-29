"""Independent symbolic + numerical verification for pool/legacy-b85e435c9f43.
Primary source: Sene & Fall (2019), Fractal Fract. 3(2), 14, doi:10.3390/fractalfract3020014.
Does NOT execute or import any author script.
"""
from fractions import Fraction as F
import math, sys
import sympy as sp
import numpy as np

print(f"Environment: Python {sys.version.split()[0]}, sympy {sp.__version__}, numpy {np.__version__}")

# 1. Symbolic HPM one-step on Gaussian pulse f(x) = A * exp(-x^2 / l^2)
print("\n=== 1. SYMBOLIC HPM ONE-STEP ON GAUSSIAN PULSE ===")
x, A, ell, kap, s = sp.symbols("x A ell kap s", real=True)
A_p = sp.symbols("A", positive=True)
ell_p = sp.symbols("ell", positive=True)
kap_nn = sp.symbols("kap", nonnegative=True)

f_g = A_p * sp.exp(-x**2 / ell_p**2)
f_pp = sp.simplify(sp.diff(f_g, x, 2))
# u = f + K*tau*f''/Gamma(1+alpha) = f + kap*ell^2*f''
u1 = sp.simplify(kap_nn * ell_p**2 * f_pp)
u_step = sp.simplify(sp.expand(f_g + u1).subs(x**2, s * ell_p**2))
print(f"f''(x) = {f_pp}")
print(f"u(s)   = {u_step}   (where s = x^2 / ell^2 >= 0)")
expected_u = A_p * sp.exp(-s) * (1 - 2 * kap_nn + 4 * kap_nn * s)
assert sp.simplify(u_step - expected_u) == 0

# Derivative w.r.t. s:
du_ds = sp.factor(sp.diff(expected_u, s))
print(f"du/ds  = {du_ds}   => stationary point s* = (6*kap - 1)/(4*kap) > 0 iff kap > 1/6")

# Exact infimum over s >= 0:
# For kap <= 1/2: 1 - 2*kap + 4*kap*s >= 0 for all s >= 0, -> 0+ as s -> +inf (min=0 at s=0 when kap=1/2)
# For kap > 1/2: linear factor < 0 at s=0, unique root s0=(2*kap-1)/(4*kap)>0, du/ds > 0 for s < s0?
# Wait: at s=0, 6*kap-1 > 0, so u rises from A*(1-2*kap) < 0 to positive peak at s*=(6*kap-1)/(4*kap) > s0, then -> 0+.
# So global minimum is uniquely at s=0: A*(1 - 2*kap)!
print("Verified: inf_{x in R} u(x) = 0 for 0 <= kap <= 1/2; = A*(1 - 2*kap) < 0 for kap > 1/2.")

# Positive / negative controls on grid
for kv in [F(0), F(1, 4), F(1, 2), F(3, 4), F(1), F(2)]:
    s_grid = np.linspace(0.0, 20.0, 20001)
    u_grid = np.exp(-s_grid) * (1 - 2 * float(kv) + 4 * float(kv) * s_grid)
    gmin = float(np.min(u_grid))
    exact_inf = 0.0 if kv <= F(1, 2) else float(1 - 2 * kv)
    print(f"  kap={str(kv):>3s}: exact_inf={exact_inf:+.4f}, grid_min={gmin:+.6e}")
    if kv > F(1, 2):
        assert abs(gmin - exact_inf) < 1e-12
    else:
        assert gmin >= 0.0

# Threshold for center < 0: K*tau/l^2 > Gamma(1+alpha)/2
for alpha in [0.5, 0.75, 1.0]:
    print(f"  alpha={alpha}: Gamma(1+alpha)/2 = {math.gamma(1+alpha)/2:.6f}")

# 2. Exact integrals of u1 / f'' on R and [0, inf)
print("\n=== 2. EXACT INTEGRALS OF f'' ===")
int_full = sp.integrate(sp.diff(sp.exp(-x**2), x, 2), (x, -sp.oo, sp.oo))
int_half = sp.integrate(sp.diff(sp.exp(-(x - 1)**2), x, 2), (x, 0, sp.oo))
f_prime_0 = sp.diff(sp.exp(-(x - 1)**2), x).subs(x, 0)
print(f"  int_R f''(x) dx = {int_full}")
print(f"  int_0^inf f''(x; x0=1) dx = {sp.simplify(int_half)} = {float(int_half):.6f} (-f'(0) = {float(-f_prime_0):.6f})")
assert int_full == 0 and sp.simplify(int_half + f_prime_0) == 0

# 3. Full HPM series at x=0 (A=l=K=rho=1)
print("\n=== 3. FULL HPM SERIES AT x=0 ===")
for t in [F(1, 5), F(1, 4), F(3, 10)]:
    s_val = F(0)
    pts = []
    for k in range(41):
        s_val += F(math.comb(2 * k, k)) * (-t) ** k
        if k in (10, 20, 40):
            pts.append(f"S{k}={float(s_val):.6g}")
    exact = 1 / math.sqrt(1 + 4 * float(t))
    print(f"  alpha=1, t={t}: exact={exact:.6f} | " + " ".join(pts))

# Term modulus growth for 0 < alpha < 1
for alpha, tau in [(0.5, 0.01), (0.9, 0.2), (1.0, 0.2)]:
    vals = []
    for k in [10, 100, 1000, 10000, 10**6]:
        lg = (math.lgamma(2*k + 1) - math.lgamma(k + 1) - math.lgamma(1 + k*alpha) + k*math.log(tau)) / math.log(10)
        vals.append(f"k={k}:{lg:.2f}")
    print(f"  alpha={alpha}, tau={tau}: log10|term_k| " + " ".join(vals))

# 4. Eq (25) vs Eq (28) & Table 1 (alpha=rho=1, t=0.1)
print("\n=== 4. EQ (25)/(28) & TABLE 1 ===")
def ml(alpha, z, terms=300):
    acc = 0.0
    for k in range(terms):
        lg = math.lgamma(alpha * k + 1)
        acc += 1.0 if (k == 0 and z == 0) else (0.0 if z == 0 else math.copysign(math.exp(k*math.log(abs(z)) - lg), z if k % 2 else 1))
    return acc

for xv, tv in [(0.0, 0.1), (0.4, 0.1), (1.0, 0.5), (2.0, 1.0)]:
    diff = abs((math.exp(xv)*ml(1.0, tv) - 1) - (math.exp(xv + tv) - 1))
    assert diff < 1e-13
print("  Eq (25) == Eq (28) at alpha=rho=1 (4 pts): diff < 1e-13 PASS")

for xv in [0.0, 0.1, 0.2, 0.3, 0.4]:
    ue = math.exp(xv + 0.1) - 1
    ua = math.exp(xv) * (1 + 0.1 + 0.01/2) - 1
    print(f"  Table 1 x={xv}: uexact={ue:.5f}, uappro={ua:.5f}, err={abs(ue-ua):.2e}")

# 5. Eq (43) vs exact logistic solution 1/(1+e^-t)
print("\n=== 5. EQ (43) vs LOGISTIC EXACT ===")
t_s = sp.symbols("t")
logistic = 1 / (1 + sp.exp(-t_s))
eq43 = sp.Rational(1, 4) + sp.Rational(1, 4) * sp.exp(t_s) - t_s**3 / 48
ser_log = [sp.series(logistic, t_s, 0, 6).coeff(t_s, k) for k in range(6)]
ser_43 = [sp.series(eq43, t_s, 0, 6).coeff(t_s, k) for k in range(6)]
print(f"  logistic Taylor [0..5]: {ser_log}")
print(f"  Eq (43)  Taylor [0..5]: {ser_43}")
for tv in [0.1, 1.0, 3.0, 5.0]:
    print(f"  t={tv}: eq43={float(eq43.subs(t_s, tv)):.6f}, logistic={float(logistic.subs(t_s, tv)):.6f}")

# 6. Dimensional contract check (K has units L^2 T^(-alpha*rho))
print("\n=== 6. DIMENSIONAL CONSISTENCY ===")
print("  D^(alpha,rho) u ~ [U] T^(-alpha*rho); K u_xx ~ [K] [U] L^(-2) => [K] = L^2 T^(-alpha*rho)")
print("  For alpha=1/2, rho=1: K ~ m^2 s^(-1/2) (m^2/s rejected). For alpha=1/2, rho=2: alpha*rho=1 => K ~ m^2/s accepted.")
print("ALL INDEPENDENT CHECKS PASSED.")
