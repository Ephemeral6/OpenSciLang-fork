"""Float SDP search for per-bond quadratic minorants M_X (2D triangular lattice).
Not part of the proof. Usage: python search2d.py delta Rfree RF [out.json]"""
import sys, json, math
import numpy as np
import cvxpy as cp
from common2d import *

delta = float(sys.argv[1]); Rfree = float(sys.argv[2]); RF = float(sys.argv[3])
out = sys.argv[4] if len(sys.argv) > 4 else None
rho = 2 * delta * A

def analytic_M(X):
    r = np.linalg.norm(X); q = r * r
    eps = rho / (2 * r)
    Klo = K(q, (r - rho) ** 2)
    assert Klo < 0, (r, Klo)
    g = wp(q) + Klo * (1 + 1 / eps) * rho ** 2
    k = Klo * (1 + eps)
    return g * np.eye(2) + 4 * k * np.outer(X, X)

def tail_tau(RF, Rcut=60.0):
    s = 0.0
    for (m, n, N) in bonds(Rcut):
        X = vec(m, n); r = np.linalg.norm(X)
        if r <= RF + 1e-12:
            continue
        lam = np.linalg.eigvalsh(analytic_M(X))[0]
        L = max(abs(m), abs(n), abs(m + n))
        s += max(0.0, -lam) * L * L
    # integral bound beyond Rcut: mbar<=C r^-8, L^2<=(4/3) r^2/a^2
    C = 12 * (2 + rho / Rcut) ** 2 * (1 - rho / Rcut) ** -10
    ell = A / math.sqrt(3); Acell = math.sqrt(3) / 2 * A * A
    # sum_{|X|>R} |X|^-6 <= (2pi/Acell) int_{R-ell}^inf (s-ell)^-6 s ds
    R0 = Rcut - ell
    I = (R0 - ell) ** -4 / 4 + ell * (R0 - ell) ** -5 / 5
    s += C * (4 / 3) / A ** 2 * 2 * math.pi / Acell * I
    return s / 6

orbs = orbits(RF)
free = [o for o in orbs if A * math.sqrt(o[1]) <= Rfree + 1e-12]
fixed = [o for o in orbs if A * math.sqrt(o[1]) > Rfree + 1e-12]

# variables
var = []
for (rep, N, orb) in free:
    mir = on_mirror(rep)
    var.append((cp.Variable(), cp.Variable(), None if mir else cp.Variable()))
c = cp.Variable()
cons = []

# admissibility samples
ns, nt = 48, 241
ss = np.linspace(rho / ns, rho, ns)
for (rep, N, orb), (al, be, ga) in zip(free, var):
    r = A * math.sqrt(N); q = r * r
    th = np.linspace(0, math.pi if ga is None else 2 * math.pi, nt)
    S, T = np.meshgrid(ss, th)
    S = S.ravel(); T = T.ravel()
    y = q + 2 * S * r * np.cos(T) + S * S
    f = wp(q) + np.array([K(q, yy) for yy in y]) * (2 * r * np.cos(T) + S) ** 2
    co, si = np.cos(T), np.sin(T)
    expr = al * co ** 2 + be * si ** 2
    if ga is not None:
        expr = expr + ga * (2 * co * si)
    cons.append(expr <= f)
    # also at s=0 (half Hessian)
    f0 = wp(q) + 4 * q * (Fp(6, q, q) - 2 * Fp(3, q, q)) * np.cos(th) ** 2
    e0 = al * np.cos(th) ** 2 + be * np.sin(th) ** 2
    if ga is not None:
        e0 = e0 + ga * (2 * np.cos(th) * np.sin(th))
    cons.append(e0 <= f0)

# group matrices for orbit members
def member_g(rep, mn):
    for g in group():
        if act(g, rep) == mn:
            return gmat(g)

basis = []   # for each free orbit: list of (X, Erw, Etw, Ertw)
for (rep, N, orb) in free:
    X0 = vec(*rep); F = frame(X0)
    Er = F @ np.diag([1.0, 0]) @ F.T; Et = F @ np.diag([0, 1.0]) @ F.T
    Ert = F @ np.array([[0, 1.0], [1.0, 0]]) @ F.T
    lst = []
    for mn in orb:
        g = member_g(rep, mn)
        lst.append((vec(*mn), g @ Er @ g.T, g @ Et @ g.T, g @ Ert @ g.T))
    basis.append(lst)
fixedM = [(vec(*mn), analytic_M(vec(*mn))) for (rep, N, orb) in fixed for mn in orb]
nn = [vec(*mn) for mn in [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]]

def kpoints():
    pts = []
    Mlen = 2 * math.pi / (S3 * A)
    for th in np.linspace(0, math.pi / 6, 13):
        tmax = Mlen / math.cos(th - math.pi / 6)
        for t in np.linspace(0.04, 1.0, 26) ** 1.5 * tmax:
            pts.append(t * np.array([math.cos(th), math.sin(th)]))
    return pts

def Dk_expr(k):
    """returns (affine 2x2 expression)/g(k) using cvxpy"""
    gk = sum(1 - math.cos(k @ X) for X in nn)
    D = sum((1 - math.cos(k @ X)) * M for X, M in fixedM)
    expr = D / gk
    for (al, be, ga), lst in zip(var, basis):
        Pa = sum((1 - math.cos(k @ X)) * Er for X, Er, Et, Ert in lst) / gk
        Pb = sum((1 - math.cos(k @ X)) * Et for X, Er, Et, Ert in lst) / gk
        expr = expr + al * Pa + be * Pb
        if ga is not None:
            Pg = sum((1 - math.cos(k @ X)) * Ert for X, Er, Et, Ert in lst) / gk
            expr = expr + ga * Pg
    return expr

def small_expr(nv):
    gk = sum((nv @ X) ** 2 for X in nn) / 2
    D = sum((nv @ X) ** 2 / 2 * M for X, M in fixedM)
    expr = D / gk
    for (al, be, ga), lst in zip(var, basis):
        expr = expr + al * sum((nv @ X) ** 2 / 2 * Er for X, Er, Et, Ert in lst) / gk
        expr = expr + be * sum((nv @ X) ** 2 / 2 * Et for X, Er, Et, Ert in lst) / gk
        if ga is not None:
            expr = expr + ga * sum((nv @ X) ** 2 / 2 * Ert for X, Er, Et, Ert in lst) / gk
    return expr

def psd2(E):
    a, b, d = E[0, 0], E[0, 1], E[1, 1]
    return cp.SOC(a + d - 2 * c, cp.hstack([2 * b, a - d]))

for k in kpoints():
    cons.append(psd2(Dk_expr(k)))
for th in np.linspace(0, math.pi / 6, 31):
    cons.append(psd2(small_expr(np.array([math.cos(th), math.sin(th)]))))

prob = cp.Problem(cp.Maximize(c), cons)
prob.solve(solver=cp.CLARABEL)
tau = tail_tau(RF)
print(f"delta={delta} Rfree={Rfree} RF={RF} status={prob.status} c'={c.value:.6f} tau={tau:.6f} c'-tau={c.value - tau:.6f}")
res = []
for (rep, N, orb), (al, be, ga) in zip(free, var):
    vals = [float(al.value), float(be.value), 0.0 if ga is None else float(ga.value)]
    r = A * math.sqrt(N)
    hr = wp(r * r) + 4 * r * r * (Fp(6, r * r, r * r) - 2 * Fp(3, r * r, r * r))
    print(f"  orbit {rep} N={N} |orb|={len(orb)} alpha={vals[0]:.5f} beta={vals[1]:.5f} gamma={vals[2]:.5f}  (half-Hess rad={hr:.5f} tan={wp(r*r):.5f})")
    res.append({"rep": list(rep), "N": N, "M": vals})
if out:
    json.dump({"delta": delta, "Rfree": Rfree, "RF": RF, "c": float(c.value), "tau": tau, "orbits": res}, open(out, "w"), indent=1)
