"""usage: python ehcp_smooth.py R1 R2 R1b R2b   (second window = cross-check)
High-accuracy numeric e_HCP (not a proof): smooth-cutoff lattice sums.
sum_{x!=0} r^-p = sum r^-p w(r) + rho * int r^-p (1-w(r)) dV + (Fourier remainder, rapidly decaying for a
C^inf window; no explicit bound is given, two windows are compared instead),
w = C^inf step from 1 (r<R1) to 0 (r>R2).  Also: six-point cell example of the record (cell 100).
The printed label "t*1.0607" stands for t* * 0.75*sqrt(2), which is what is computed.
"""
import math, sys
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
from relax import hcp_points

R1, R2 = float(sys.argv[1]), float(sys.argv[2])


def step(x):                      # 1 for x<=0, 0 for x>=1, C^inf
    x = np.clip(x, 0, 1)
    f = lambda t: np.where(t > 0, np.exp(-1 / np.maximum(t, 1e-300)), 0.0)
    return f(1 - x) / (f(1 - x) + f(x))


def Z(g):
    P = hcp_points(R2 + 1, 1.0, g)
    r = np.linalg.norm(P, axis=1); r = r[r < R2]
    w = step((r - R1) / (R2 - R1))
    rho = 2 / (math.sqrt(3) * g)
    out = []
    for p in (6, 12):
        s = math.fsum(r ** -p * w)
        I = quad(lambda t: 4 * math.pi * t * t * t ** -p * (1 - step((t - R1) / (R2 - R1))), R1, R2, epsabs=1e-16, epsrel=1e-14, limit=200)[0]
        I += 4 * math.pi * R2 ** (3 - p) / (p - 3)
        out.append(s + rho * I)
    return out


res = minimize_scalar(lambda g: -(lambda z: z[0] ** 2 / z[1])(Z(g)), bounds=(0.815, 0.818), method="bounded", options={"xatol": 1e-8})
z6, z12 = Z(res.x)
print(f"e_HCP ~ {-z6**2/(2*z12):.13f} at c/a = {2*res.x:.9f}; d_HCP = {(z12/z6)**(1/6)*math.sqrt(1/3+res.x**2):.12f}")
zb6, zb12 = Z(1.632763305 / 2)
print(f"fixed c/a=1.632763305: e = {-zb6**2/(2*zb12):.13f}, 2e = {-zb6**2/zb12:.12f}, d0 = {(zb12/zb6)**(1/6)*math.sqrt(1/3+(1.632763305/2)**2):.12f}")
# smoothing check: other window
R1, R2 = float(sys.argv[3]), float(sys.argv[4])
z6b, z12b = Z(res.x)
print(f"window ({R1:g},{R2:g}): e ~ {-z6b**2/(2*z12b):.13f}")

# six-point example (record section 2), plain sums, cell images |n|_inf <= 3
pts = np.array([[0, 0, 0], [.75, .75, 0], [0, .75, .75], [.75, 0, .75], [40, 0, 0], [40.9, 0, 0]])
A = B = 0.0
rng = range(-3, 4)
for n in [(i, j, k) for i in rng for j in rng for k in rng]:
    sh = 100.0 * np.array(n)
    for i in range(6):
        dvec = pts + sh - pts[i]
        rr = np.linalg.norm(dvec, axis=1)
        rr = rr[rr > 1e-12]
        A += 0.5 * np.sum(rr ** -6.0); B += 0.5 * np.sum(rr ** -12.0)
ts = (B / A) ** (1 / 6)
es = -A * A / (6 * B)
print(f"six-point cell: t* = {ts:.9f}, e* = {es:.12f}")
phi = lambda r: 0.5 * (r ** -12 - 2 * r ** -6)
print(f"  tetra edge t*1.0607 = {ts*math.sqrt(2*.75**2):.5f}, 3 phi = {3*phi(ts*math.sqrt(2*.75**2)):.5f}; dimer t*0.9 = {0.9*ts:.5f}, phi = {phi(0.9*ts):.5f}")
