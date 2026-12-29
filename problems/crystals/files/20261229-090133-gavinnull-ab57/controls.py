"""Positive controls for bai_numeric.py and check of the layer decomposition (Bai, 'Plane coordinates').
Run: python controls.py"""
import numpy as np
from bai_numeric import Plane, energy_two_site, energy_abab, direct_plane_V

# 1. Fourier plane sum vs direct real-space sum
P = Plane(0.93, 1.01, 1.12)
for (s1, s2, z) in [(0.2, 0.7, 0.62), (0.4, 0.1, 0.9), (0.0, 0.0, 1.3), (0.33, 0.5, 1.8)]:
    f = P.plane_V(s1, s2, z)
    d = direct_plane_V(P, s1, s2, z)
    print(f"plane sum  s=({s1},{s2}) z={z}:  Fourier {f:.12f}  direct {d:.12f}  diff {f-d:.1e}")

# 2. relaxed HCP from crystal.py: scale 0.971273861, c/a 1.632763  -> expect -8.611070459
a = 0.971273861 ** 2
h = 0.971273861 * 1.632763 / 2
P = Plane(a, a, a)
E = energy_abab(P, (1/3, 1/3), h)
print(f"\nHCP (relaxed, crystal.py parameters): E = {E:.9f}   (crystal.py: -8.611070459)")
# FCC as ABC is 3-site; as a two-site crystal: square plane, ABAB with p=(1/2,1/2), h^2 = a/2
from scipy.optimize import minimize_scalar
f = lambda x: energy_abab(Plane(x * x, x * x, 2 * x * x), (0.5, 0.5), x / np.sqrt(2))
r = minimize_scalar(f, bounds=(0.9, 1.05), method='bounded', options={'xatol': 1e-10})
print(f"FCC (square-chart ABAB, optimized nn={r.x:.9f}): E = {r.fun:.9f}   (crystal.py: -8.610200157)")

# 3. layer decomposition vs brute-force 3D sum for a generic two-site crystal
def brute(a, b, c, p, q, h, hp, N=40):
    m = (a + b - c) / 2
    u = np.array([np.sqrt(a), 0, 0]); v = np.array([m / np.sqrt(a), np.sqrt(a * b - m * m) / np.sqrt(a), 0])
    pv = p[0] * u + p[1] * v + np.array([0, 0, h])
    qv = q[0] * u + q[1] * v + np.array([0, 0, hp])
    w3 = pv + qv  # third lattice vector of Lambda
    t = pv
    ii = np.arange(-N, N + 1)
    I, J, K = np.meshgrid(ii, ii, np.arange(-N // 2, N // 2 + 1), indexing='ij')
    pts = I[..., None] * u + J[..., None] * v + K[..., None] * w3
    pts = pts.reshape(-1, 3)
    r2a = np.sum(pts ** 2, 1); r2a = r2a[r2a > 0]
    r2b = np.sum((pts + t) ** 2, 1)
    R2 = min(r2a.max(), r2b.max()) * 0.2
    r2a = r2a[r2a < R2]; r2b = r2b[r2b < R2]
    V = lambda x: x ** -6.0 - 2 * x ** -3.0
    dens = 1 / (np.sqrt(a * b - m * m) * (h + hp))  # Lambda points per volume
    tail = 0.5 * 2 * dens * (-2) * 4 * np.pi / (3 * R2 ** 1.5)  # both sublattices, -2 r^-6 beyond R
    return 0.5 * np.sum(V(r2a)) + 0.5 * np.sum(V(r2b)) + tail

for args in [(0.93, 1.01, 1.12, (0.21, 0.37), (0.45, 0.18), 0.71, 0.83),
             (0.90, 0.95, 1.40, (0.5, 0.5), (0.3, 0.6), 0.66, 0.66)]:
    a, b, c, p, q, h, hp = args
    E1 = energy_two_site(Plane(a, b, c), p, q, h, hp)
    print(f"\nlayer formula {E1:.9f}   args={args}")
    for N in (40, 60, 90):
        E2 = brute(*args, N=N)
        print(f"  brute-force 3D sum, index cutoff N={N}: {E2:.9f}  diff {E1-E2:.1e}")
