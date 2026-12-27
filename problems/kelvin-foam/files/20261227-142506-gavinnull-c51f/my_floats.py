# Float cross-checks and Monte Carlo of the Crofton constants (OpenSciLang verification).
import math, numpy as np
from scipy.optimize import minimize_scalar, brentq

s0 = (36 * math.pi) ** (1 / 3)
print("s0 =", repr(s0))

def g2(S, c):
    u = (S * (1 + c * c / 6) / s0) ** 1.5
    return (2 / 3) * S * S - math.pi / 18 * c * S * S / (u - 1)

def g2opt(S):
    r = minimize_scalar(lambda c: g2(S, c), bounds=(1e-4, 6), method='bounded', options={'xatol': 1e-12})
    return r.fun, r.x

def g(S):
    return min(S * S / 3, g2opt(S)[0])

zero = brentq(lambda S: g2opt(S)[0], 5.0, 5.1, xtol=1e-14)
print("zero of g (optimal c) =", zero, "c* =", g2opt(zero)[1])
# parent theorem: max_c s0 (1+c pi/12)^(2/3)/(1+c^2/6)
r = minimize_scalar(lambda c: -s0 * (1 + c * math.pi / 12) ** (2 / 3) / (1 + c * c / 6), bounds=(0, 3), method='bounded', options={'xatol': 1e-12})
print("parent theorem optimum =", -r.fun, "c =", r.x)
print("g(s0) =", g(s0), " g(s0+0.1) =", g(s0 + 0.1))
for z, q, T in [(5.0393, 47.6, 137.5), (5.03, 66.7, 194.5), (5.0, 115.7, 341.5), (4.95, 264.7, 788.5), (4.9, 784, 2346.5)]:
    # largest root of S^2/3 = q(S-z)
    x = (3 * q + math.sqrt(9 * q * q - 12 * q * z)) / 2
    # minimal margin q(S-z)-g(S) on a fine grid
    Ss = np.concatenate([np.linspace(s0, z + 0.05, 4000), np.linspace(z + 0.05, T, 4000)])
    m = min((q * (S - z) - g(S), S) for S in Ss)
    print(f"row z={z} q={q} T={T}: S^2/3 meets line at {x:.4f}; N={math.floor((T - s0) / (z - s0))}; min margin {m[0]:.4g} at S={m[1]:.5f}")
# best slope at z=5.0393 near tangency: max over S in (s0,z) of g/(S-z) and min over (z,..)
print("long box: 4 sqrt(L)+2/L=137.5 -> L =", brentq(lambda L: 4 * math.sqrt(L) + 2 / L - 137.5, 10, 1e5, xtol=1e-12))
print("Thm C: 1.11/(s0+0.1)^2 =", 1.11 / (s0 + 0.1) ** 2)
for n in [3, 10, 100, 10**4, 10**6]:
    e = min(0.0455, math.sqrt(11.1 / n) - s0 / n)
    print(f"  n={n}: eps={e:.6f}, bound={s0 + e:.6f}")

# Monte Carlo: planes H(u,t), dH = 1/2 du dt; measure of planes hitting P = (1/2)(4 pi)(2R) P(hit)
rng = np.random.default_rng(20261227)
def mc(V, E, nsamp=400000):
    V = np.asarray(V, float); V = V - V.mean(0); R = np.linalg.norm(V, axis=1).max()
    u = rng.normal(size=(nsamp, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
    t = rng.uniform(-R, R, nsamp)
    s = V @ u.T - t                       # (nv, nsamp)
    m = np.zeros(nsamp, int)
    for i, j in E:
        m += (s[i] * s[j] < 0)
    hit = m > 0
    meas = 4 * math.pi * R * hit.mean()
    se = 4 * math.pi * R * math.sqrt(hit.mean() * (1 - hit.mean()) / nsamp)
    mm = m[hit]
    return meas, se, mm.mean(), mm.std() / math.sqrt(len(mm)), mm.min()
cube = [(x, y, z) for x in (0, 1) for y in (0, 1) for z in (0, 1)]
cE = [(i, j) for i in range(8) for j in range(i + 1, 8) if sum(a != b for a, b in zip(cube[i], cube[j])) == 1]
print("cube: M_MC, se, mean m, se, min m =", mc(cube, cE), " exact M = 3pi =", 3 * math.pi, " pi*Lambda/M = 4")
tet = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]          # edge 2*sqrt(2)
tE = [(i, j) for i in range(4) for j in range(i + 1, 4)]
a = 2 * math.sqrt(2); al = math.acos(1 / 3)
Mt = 0.5 * 6 * a * (math.pi - al)
print("tetra: M_MC, se, mean m, se, min m =", mc(tet, tE), " exact M =", Mt, " pi*Lambda/M =", math.pi * 6 * a / Mt)
# where the negative controls fail (float, grid step 1e-5 near the tangency, 1e-3 near the top)
for z, q, T in [(5.0393, 47.6, 139), (5.0393, 50, 137.5), (5.0396, 47.6, 137.5)]:
    Ss = np.concatenate([np.arange(s0 + 1e-5, 5.2, 1e-5), np.arange(5.2, T, 1e-3)])
    bad = [S for S in Ss if q * (S - z) - g(S) <= 0]
    print(f"neg z={z} q={q} T={T}: line <= g on S in [{min(bad):.4f}, {max(bad):.4f}]" if bad else "no failure")
