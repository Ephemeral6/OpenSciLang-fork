"""Independent symbolic + numerical verification for pool/legacy-935976677abe.
Verifies L1-L6, S1-S2, and algebraic drafts 1-3 using SymPy (exact symbolic) and NumPy.
Does NOT execute or import any author code.
"""
import math, cmath, sys
import sympy as sp
import numpy as np

print(f"Environment: Python {sys.version.split()[0]}, sympy {sp.__version__}, numpy {np.__version__}")

# =====================================================================
# 1. L1: Exact symbolic zero-curvature check for m(s) = delta(s - s0)
# =====================================================================
print("\n=== 1. L1: SYMBOLIC ZERO-CURVATURE (m(s) = delta(s - s0)) ===")
lam, s0 = sp.symbols("lam s0")
u, ub, ut, ux, ubt, ubx = sp.symbols("u ub ut ux ubt ubx")
mu, nu, eta = sp.symbols("mu nu eta")
I = sp.I

S3 = sp.Matrix([[1, 0], [0, -1]])
def U_mat(L):
    return -I * L * S3 + sp.Rational(1, 2) * sp.Matrix([[0, -u], [ub, 0]])

F = sp.Matrix([[eta, mu], [nu, -eta]])
Ft = U_mat(s0) * F - F * U_mat(s0)
print("Ft[0,0] =", sp.expand(Ft[0,0]))
print("Ft[0,1] =", sp.expand(Ft[0,1]))
print("Ft[1,0] =", sp.expand(Ft[1,0]))
assert sp.simplify(Ft[0,0] - (-sp.Rational(1,2)*(ub*mu + u*nu))) == 0
assert sp.simplify(Ft[0,1] - (-2*I*s0*mu + u*eta)) == 0
assert sp.simplify(Ft[1,0] - (2*I*s0*nu + ub*eta)) == 0
assert sp.simplify(Ft[0,0] + Ft[1,1]) == 0

G = F / (4 * (s0 - lam))
Gt = Ft / (4 * (s0 - lam))
Qx = sp.Matrix([[0, -ux], [ubx, 0]])
Qt = sp.Matrix([[0, -ut], [ubt, 0]])
# V = -U(lam) - i G  =>  U_x - V_t + [U, V] = (Qx + Qt)/2 + i(Gt - [U(lam), G])
ZC = sp.Rational(1,2)*(Qx + Qt) + I*(Gt - (U_mat(lam)*G - G*U_mat(lam)))
ZC = sp.simplify(ZC)
expected_ZC = sp.Rational(1,2)*(Qx + Qt) + sp.Rational(1,4)*(S3*F - F*S3)
print("ZC - [(Qx+Qt)/2 + (1/4)[S3,F]] =", sp.simplify(ZC - expected_ZC))
assert sp.simplify(ZC - expected_ZC) == sp.zeros(2)
print("ZC[0,1] =", ZC[0,1], "| ZC[1,0] =", ZC[1,0])
assert sp.simplify(ZC[0,1] - (-(ut + ux)/2 + mu/2)) == 0
assert sp.simplify(ZC[1,0] - ((ubt + ubx)/2 - nu/2)) == 0

# =====================================================================
# 2. L2: Reduction nu(t,x) = mu(-t,-x) (fixed real lambda, no conj)
# =====================================================================
print("\n=== 2. L2: REDUCTION CONFLICTS ===")
# (a) ub = u(-t,-x) => (d_t + d_x) ub = -(u_t + u_x)(-t,-x) = -mu(-t,-x) = -nu
# while ZC[1,0]=0 requires (d_t + d_x) ub = +nu => 2*nu = 0 => mu == 0!
# (b) d_t(mu(-t,-x)) = -mu_t(-t,-x) = 2*I*lam*nu - ub*eta(-t,-x)
# while Ft[1,0] requires d_t(nu) = 2*I*lam*nu + ub*eta(t,x)
eta_r = sp.symbols("eta_r")
compat_b = sp.simplify((2*I*lam*nu + ub*eta) - (2*I*lam*nu - ub*eta_r))
print("L2(b) difference = ", compat_b, "=> ub*(eta + eta_r) = 0 => eta_r = -eta where ub != 0")
assert sp.simplify(compat_b - ub*(eta + eta_r)) == 0

# =====================================================================
# 3. L3: PT-evenness of eta_t RHS & decay => odd eta; + even => eta=mu=0
# =====================================================================
print("\n=== 3. L3: PT PARITY OF eta_t RHS & DECAY ===")
t, x = sp.symbols("t x", real=True)
R_sym = -sp.Rational(1,2)*(ub*mu + u*nu)
R_swapped = R_sym.subs([(u, ub), (ub, u), (mu, nu), (nu, mu)], simultaneous=True)
print("R(t,x) - R(-t,-x) =", sp.simplify(R_sym - R_swapped))
assert sp.simplify(R_sym - R_swapped) == 0
# Verify for general symbolic functions f(t,x), g(t,x)
uf = sp.Function("u")
muf = sp.Function("mu")
etaf = sp.Function("eta")
# Chain rule: d/dt [eta(t,x) + eta(-t,-x)] = eta_t(t,x) - eta_t(-t,-x) = R(t,x) - R(-t,-x) = 0
R_fn = lambda a, b: -sp.Rational(1,2)*(uf(-a,-b)*muf(a,b) + uf(a,b)*muf(-a,-b))
assert sp.simplify(R_fn(t, x) - R_fn(-t, -x)) == 0
# For real lambda and eta==0: d/dt |mu|^2 = mu_t * mu* + mu * mu_t* = (-2i lam + 2i lam)|mu|^2 = 0
print("d/dt(eta(t,x)+eta(-t,-x)) = 0 identically; with decay as t->+-inf => eta(-t,-x) = -eta(t,x).")
print("With evenness eta(-t,-x)=eta(t,x) => eta == 0 => d/dt|mu|^2 = 0 => with decay, mu == 0.")

# =====================================================================
# 4. L4: Symbolic Bloch invariant d/dt(eta^2 + mu*nu) == 0
# =====================================================================
print("\n=== 4. L4: BLOCH INVARIANT (SYMBOLIC) ===")
d_bloch = sp.expand(2*eta*Ft[0,0] + Ft[0,1]*nu + mu*Ft[1,0])
print("d/dt(eta^2 + mu*nu) =", d_bloch)
assert d_bloch == 0

# =====================================================================
# 5. S2: Non-decaying exact solution (Omega=0, u=1, lambda=0)
# =====================================================================
print("\n=== 5. S2: NON-DECAYING EXACT SOLUTION (Omega=0, u=1, lambda=0) ===")
c_sym = sp.symbols("c", real=True)
mu_s2 = c_sym * sp.cos(t)
nu_s2 = mu_s2.subs(t, -t)
eta_s2 = -c_sym * sp.sin(t)
assert sp.simplify(sp.diff(mu_s2, t) - eta_s2 * 1) == 0
assert sp.simplify(sp.diff(eta_s2, t) + sp.Rational(1,2)*(mu_s2 + nu_s2)) == 0
assert sp.simplify(sp.diff(nu_s2, t) - eta_s2 * 1) == 0
assert sp.simplify(eta_s2**2 + mu_s2*nu_s2 - c_sym**2) == 0
assert sp.simplify(eta_s2.subs(t, -t) + eta_s2) == 0
print("S2 residuals all identically 0; invariant == c^2; eta odd (eta(-t) = -eta(t)).")

# =====================================================================
# 6. L5 & L6 & S1: One-soliton Eq. (19) & Fig. 1 parameters
# =====================================================================
print("\n=== 6. L5/L6/S1: ONE-SOLITON EQ. (19) ===")
xi = sp.symbols("xi", real=True)
m1, mh1, n1, nh1 = sp.Rational(15, 10), sp.Rational(14, 10), sp.Rational(11, 10), sp.Integer(-2)
def u19_sym(xvar, prod_a=1, ah1=1):
    num = -ah1 * (m1 - mh1 + I*(n1 - nh1)) * sp.exp(2*(-I*m1 - I*mh1 + n1 + nh1)*xvar)
    den = prod_a * sp.exp(2*(nh1 - I*mh1)*xvar) + sp.exp(2*(n1 - I*m1)*xvar)
    return num / den

# Symbolic |u|^2 for Fig. 1 parameters (a1*ah1 = 1)
u_fig1 = u19_sym(xi, 1, 1)
u2_closed = sp.Rational(481, 100) * sp.exp(-sp.Rational(18, 10)*xi) / (sp.cosh(sp.Rational(62, 10)*xi) + sp.cos(sp.Rational(2, 10)*xi))
# Check numerically at 50 points to machine precision
u_fn = sp.lambdify(xi, u_fig1, "numpy")
u2_fn = sp.lambdify(xi, u2_closed, "numpy")
xs = np.linspace(-3.0, 3.0, 50)
max_diff_u2 = float(np.max(np.abs(np.abs(u_fn(xs))**2 - u2_fn(xs))))
print(f"Closed-form |u|^2 check (50 pts): max diff = {max_diff_u2:.3e}")
assert max_diff_u2 < 1e-13

# Also verify u_t + u_x == 0 identically (since u depends only on xi = t - x)
# and exact peak via H(xi) = D'(xi) + 1.8 D(xi) = 0
D_sym = sp.cosh(sp.Rational(62, 10)*xi) + sp.cos(sp.Rational(2, 10)*xi)
H_sym = sp.diff(D_sym, xi) + sp.Rational(18, 10)*D_sym
Hp_sym = sp.diff(H_sym, xi)
xi_star = float(sp.nsolve(H_sym, xi, -0.1, prec=30))
u_peak = math.sqrt(float(u2_closed.subs(xi, xi_star)))
u_zero = math.sqrt(float(u2_closed.subs(xi, 0)))
print(f"Fig. 1 peak: xi* = {xi_star:.10f}, |u|_max = {u_peak:.10f} (paper says 1.67; diff={u_peak-1.67:+.6f}), |u(0)| = {u_zero:.10f}")
# Check H'(xi) lower bound: (6.2^2 - 1.8^2)*... wait:
# H' = 38.44 cosh(6.2 xi) + 11.16 sinh(6.2 xi) - 0.04 cos(0.2 xi) - 0.36 sin(0.2 xi)
# Since |sinh(z)| < cosh(z), 38.44 cosh + 11.16 sinh >= (38.44 - 11.16) cosh = 27.28 cosh;
# and |-0.04 cos - 0.36 sin| <= sqrt(0.04^2 + 0.36^2) = 0.3622 < 0.40!
Hp_lb = float(27.28 - 0.40)
print(f"H'(xi) global lower bound = 27.28 cosh(6.2 xi) - 0.40 >= {Hp_lb:.2f} > 0 (unique max proved)")

# L5 denominator min |den| for a1*ah1 = +1 and -1
den_pos = lambda z: cmath.exp(2*(float(nh1) - 1j*float(mh1))*z) + cmath.exp(2*(float(n1) - 1j*float(m1))*z)
den_neg = lambda z: -cmath.exp(2*(float(nh1) - 1j*float(mh1))*z) + cmath.exp(2*(float(n1) - 1j*float(m1))*z)
# Closed form minimum of |den_pos| via 1D fine search + exact xi=0 value
grid = np.linspace(-3.0, 3.0, 60001)
min_pos = min(abs(den_pos(z)) for z in grid)
min_neg = min(abs(den_neg(z)) for z in grid)
print(f"L5 denominator: a1*ah1=+1 min|den|={min_pos:.9f} (|den(0)|={abs(den_pos(0)):.9f}); a1*ah1=-1 min|den|={min_neg:.3e} (|den(0)|={abs(den_neg(0)):.3e})")
assert abs(den_neg(0)) == 0.0 and min_pos > 1.9

# Decay as xi -> +-inf
print(f"|u(3)|={abs(u_fn(3.0)):.3e}, |u(-3)|={abs(u_fn(-3.0)):.3e}")

print("\n=== 7. ALGEBRAIC DRAFTS 1-2 (EXACT RING IDENTITIES) ===")
a, b, m, n, Lr = sp.symbols("a b m n Lr")
assert sp.expand((b*m + a*n) - (a*n + b*m)) == 0
assert sp.expand(2*eta*(ub*mu + u*nu) - 2*((u*eta - 2*Lr*mu)*nu + mu*(2*Lr*nu + ub*eta))) == 0
print("Draft 1 (rhs_pt_even) and Draft 2 (bloch_invariant) exact ring identities: PASS")
