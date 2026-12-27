"""Independent check of legacy-cef2298627fa (Bibi & Feroze 2020, Symmetry 12, 359, eq. (4)).
Exact rational arithmetic (fractions) + sympy for the continuous part; numpy only for the sine control."""
from fractions import Fraction as Fr
import random
import numpy as np
import sympy as sp

ok = {}

def solve(A, rhs):
    """Gaussian elimination over Fractions."""
    n = len(A); M = [row[:] + [rhs[i]] for i, row in enumerate(A)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]/M[c][c]
                M[r] = [a - f*b for a, b in zip(M[r], M[c])]
    return [M[i][n]/M[i][i] for i in range(n)]

def cn_step(u, alpha, bc, left=None, right=None, ghost='mirror'):
    """One step of eq. (4). bc='dirichlet': v0=left, vN=right; bc='neumann': ghost nodes at both ends.
    ghost='mirror': w_{-1}=w_1 ; ghost='copy': w_{-1}=w_0 (error injection)."""
    N = len(u) - 1
    def g(z, i):  # value at index i with ghost rule
        if 0 <= i <= N: return z[i]
        if ghost == 'mirror': return z[1] if i < 0 else z[N-1]
        return z[0] if i < 0 else z[N]
    A = [[Fr(0)]*(N+1) for _ in range(N+1)]; b = [Fr(0)]*(N+1)
    for n in range(N+1):
        if bc == 'dirichlet' and n in (0, N):
            A[n][n] = Fr(1); b[n] = left if n == 0 else right; continue
        # RHS of eq.(4) (new level j+1): -a w_{n-1} + 2(1+a) w_n - a w_{n+1}; LHS old level
        b[n] = alpha*g(u, n-1) + 2*(1-alpha)*u[n] + alpha*g(u, n+1)
        for off, coef in ((-1, -alpha), (0, 2*(1+alpha)), (1, -alpha)):
            i = n + off
            if not 0 <= i <= N:
                if ghost == 'mirror': i = 1 if i < 0 else N-1
                else: i = 0 if i < 0 else N
            A[n][i] += coef
    return solve(A, b)

def trap(z, h): return h*(z[0]/2 + sum(z[1:-1]) + z[-1]/2)

# ---- Q1 continuous
X, T = sp.symbols('x t')
w = 1 + X**2 + 2*T
ok['Q1 PDE+IC+BC'] = (sp.diff(w, T) - sp.diff(w, X, 2) == 0 and w.subs(T, 0) == 1 + X**2
                      and sp.expand(w.subs(X, 0) - (1 + 2*T)) == 0 and sp.expand(w.subs(X, 1) - (2 + 2*T)) == 0)
Q = sp.integrate(w, (X, 0, 1)); q = -sp.diff(w, X)
dQ = Q.subs(T, sp.Rational(1, 8)) - Q.subs(T, 0)
fl = sp.Rational(1, 8)*(q.subs(X, 0) - q.subs(X, 1))
print("Q1 Q(t) =", Q, "; dQ =", dQ, "; k*(q(0)-q(1)) =", fl)
ok['Q1 heat balance'] = sp.simplify(Q - (sp.Rational(4, 3) + 2*T)) == 0 and dQ == fl == sp.Rational(1, 4)

# ---- Q2..Q5 discrete, scale 1/24
h, k = Fr(1, 2), Fr(1, 8); alpha = k/h**2
exact = lambda x, t: 24*(1 + x*x + 2*t)
u = [exact(i*h, 0) for i in range(3)]
v = cn_step(u, alpha, 'dirichlet', exact(0, k), exact(1, k))
s = cn_step(u, alpha, 'neumann')
print("alpha =", alpha, "u =", u, "v(dirichlet) =", v, "s(mirror) =", s)
ok['Q2 dirichlet = exact'] = v == [exact(i*h, k) for i in range(3)] == [30, 36, 54]
ok['Q3 mirror'] = s == [29, 33, 37]
Qh = [trap(z, h)/24 for z in (u, v, s)]
print("Q4 trapezoid heat u,v,s =", Qh, "; times 96:", [x*96 for x in Qh])
ok['Q4 trapezoid'] = (Qh == [Fr(132, 96), Fr(156, 96), Fr(132, 96)] and Qh[1] - Qh[0] == Fr(1, 4)
                      and Qh[0] - Fr(4, 3) == Fr(1, 24) and Qh[1] - (Fr(4, 3) + 2*k) == Fr(1, 24))
mean = [sum(z)/72 for z in (u, s)]
print("Q5 equal-weight mean u,s =", mean, "difference", mean[1] - mean[0])
ok['Q5 equal-weight false loss'] = mean == [Fr(102, 72), Fr(99, 72)]

# ---- G1: mirror-ghost CN conserves trapezoid sum for any N, alpha; equal-weight sum generally not
random.seed(1)
cons = True; eqw_changes = 0
for trial in range(40):
    N = random.randint(2, 9); a = Fr(random.randint(1, 30), random.randint(1, 10))
    z = [Fr(random.randint(-50, 50)) for _ in range(N+1)]
    z1 = cn_step(z, a, 'neumann')
    cons &= trap(z1, 1) == trap(z, 1)
    eqw_changes += sum(z1) != sum(z)
print(f"G1 mirror ghost: trapezoid sum conserved in 40/40 random cases: {cons}; equal-weight sum changed in {eqw_changes}/40")
ok['G1 mirror conserves trapezoid'] = cons and eqw_changes > 30

# ---- G2: Dirichlet, trapezoid increment = k * CN average of one-sided boundary fluxes, with
# flux_in = [(w0 - w1)/h - h/2 * (dw0/dt)] ... derive: sum of interior rows. Check the identity
# h*dTrap = k/2 * [ (w1-w0)/h ... ] numerically by brute force instead of guessing a formula:
# summing interior rows of (4) gives  2*sum_int(v-u) = a*[ (u0-u1)+(uN-u_{N-1}) + (v0-v1)+(vN-v_{N-1}) ].
g2 = True
for trial in range(40):
    N = random.randint(2, 9); a = Fr(random.randint(1, 30), random.randint(1, 10))
    z = [Fr(random.randint(-50, 50)) for _ in range(N+1)]
    L, R = Fr(random.randint(-50, 50)), Fr(random.randint(-50, 50))
    z1 = cn_step(z, a, 'dirichlet', L, R)
    lhs = 2*sum(z1[i] - z[i] for i in range(1, N))
    rhs = a*((z[0]-z[1]) + (z[N]-z[N-1]) + (z1[0]-z1[1]) + (z1[N]-z1[N-1]))
    g2 &= lhs == rhs
print("G2 interior-sum flux identity holds in 40/40 random Dirichlet cases:", g2)
ok['G2 interior flux identity'] = g2

# ---- Positive control: paper Example 1
def cn_float(N, kk, steps):
    hh = 1.0/N; a = kk/hh**2; x = np.linspace(0, 1, N+1); z = np.sin(np.pi*x)
    n = N - 1
    A = np.diag([2*(1+a)]*n) + np.diag([-a]*(n-1), 1) + np.diag([-a]*(n-1), -1)
    for _ in range(steps):
        rhs = a*z[:-2] + 2*(1-a)*z[1:-1] + a*z[2:]
        z[1:-1] = np.linalg.solve(A, rhs)
    return x, z
x, z = cn_float(10, 0.01, 50)
err = np.max(np.abs(z - np.exp(-np.pi**2*0.5)*np.sin(np.pi*x)))
x2, z2 = cn_float(20, 0.0025, 200)
err2 = np.max(np.abs(z2 - np.exp(-np.pi**2*0.5)*np.sin(np.pi*x2)))
print(f"control Example 1 (h=0.1,k=0.01,T=0.5): w(0.5,0.5) CN={z[5]:.8f} exact={np.exp(-np.pi**2*0.5):.8f} max err={err:.3e}; h=0.05,k=0.0025: {err2:.3e}, ratio {err/err2:.2f}")
ok['control Example 1 O(h^2)'] = err < 1e-3 and 3.5 < err/err2 < 4.5
# side observation: paper Table 2 (CNM column) prints 0.004517 (x=0.2) and 0.007309 (x=0.4), exact 0.004227 / 0.006840
print(f"side: this CN at x=0.2, 0.4: {z[2]:.6f} {z[4]:.6f}; exact {np.exp(-np.pi**2*0.5)*np.sin(0.2*np.pi):.6f} {np.exp(-np.pi**2*0.5)*np.sin(0.4*np.pi):.6f}; paper Table 2 CNM 0.004517 0.007309")

# ---- Negative controls
vN1 = cn_step(u, k/h, 'dirichlet', exact(0, k), exact(1, k))
print("N1 alpha=k/h:", vN1)
ok['N1 wrong alpha detected'] = vN1 != v
sN2 = cn_step(u, alpha, 'neumann', ghost='copy')
print("N2 ghost w_-1=w_0:", sN2, "trapezoid*96/24:", trap(sN2, h)*96/24, "vs", trap(u, h)*96/24)
ok['N2 copy ghost breaks conservation'] = trap(sN2, h) != trap(u, h)
vN3 = cn_step(u, alpha, 'dirichlet', exact(0, k), 24*(2 + k))
print("N3 f2=2+t: heat increase", trap(vN3, h)/24 - Qh[0])
ok['N3 wrong f2 detected'] = trap(vN3, h)/24 - Qh[0] != Fr(1, 4)

print()
for kk, vv in ok.items():
    print(("PASS " if vv else "FAIL ") + kk)
