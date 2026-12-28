"""Exact-fraction check of one explicit conservative step for df/dt = d/dv (D df/dv), 1D.

Scheme (written independently of the record under review):
  F_{i+1/2} = -D_{i+1/2} (f_{i+1} - f_i) / dv,   F_{1/2} = F_{N+1/2} = 0 (zero flux)
  f_i' = f_i - dt/dv * (F_{i+1/2} - F_{i-1/2})
  M = sum f_i dv,  E = sum (v_i^2 / 2) f_i dv   (discrete versions of Chavanis 2023 Eq. (40))
Continuous Eq. (41) with constant D in d=1 gives dE/dt = D*M after integrating by parts.
"""
from fractions import Fraction as Fr
import random


def step(f, Dface, dt, dv):
    n = len(f)
    F = [Fr(0)] * (n + 1)  # F[k] is the flux at face k-1/2; F[0] and F[n] stay zero
    for k in range(1, n):
        F[k] = -Dface[k] * (f[k] - f[k - 1]) / dv
    return [f[i] - dt / dv * (F[i + 1] - F[i]) for i in range(n)]


def moments(f, v, dv):
    M = sum(fi * dv for fi in f)
    E = sum(vi * vi / 2 * fi * dv for vi, fi in zip(v, f))
    return M, E


def run(N, r, dv, D, pos=None, amp=Fr(1), v0=Fr(0)):
    dt = r * dv * dv / D
    c = N // 2 if pos is None else pos
    v = [v0 + (i - N // 2) * dv for i in range(N)]
    f = [Fr(0)] * N
    f[c] = amp
    Dface = [D] * (N + 1)
    g = step(f, Dface, dt, dv)
    M0, E0 = moments(f, v, dv)
    M1, E1 = moments(g, v, dv)
    return g, M1 - M0, (E1 - E0) - dt * D * M0


print("== central unit pulse (f_c = 1), constant D ==")
for N in (3, 5, 9, 21):
    for dv, D in ((Fr(1), Fr(1)), (Fr(1, 2), Fr(3)), (Fr(1, 10), Fr(7, 5))):
        for r in (Fr(1, 4), Fr(1, 2), Fr(3, 4), Fr(1), Fr(2)):
            g, dM, dEres = run(N, r, dv, D)
            line = f"N={N:2d} dv={str(dv):4s} D={str(D):3s} r={str(r):3s} min f={str(min(g)):5s} dM={dM} dE-dt*D*M={dEres}"
            if N == 5 and dv == 1:
                line += "  f'=" + str([str(x) for x in g])
            print(line)

print("== shifted grid origin (v0=1/3), N=7, r=3/4: energy identity independent of origin ==")
g, dM, dEres = run(7, Fr(3, 4), Fr(1), Fr(1), v0=Fr(1, 3))
print("min f =", min(g), "dM =", dM, "dE-dt*D*M =", dEres)

print("== unit-mass pulse (f_c = 1/dv), dv=1/2, N=5, r=3/4 ==")
g, dM, dEres = run(5, Fr(3, 4), Fr(1, 2), Fr(1), amp=Fr(2))
print("min f =", min(g), "dM =", dM, "dE-dt*D*M =", dEres)

print("== negative control: pulse in boundary cell (zero-flux face active), N=5, r=3/4 ==")
g, dM, dEres = run(5, Fr(3, 4), Fr(1), Fr(1), pos=0)
print("f' =", [str(x) for x in g], "dM =", dM, "dE-dt*D*M =", dEres)

print("== positivity criterion for variable nonnegative face coefficients ==")
# f' = A f with A_ii = 1 - lam*(D_{i-1/2}+D_{i+1/2}) (boundary faces contribute 0), off-diagonals lam*D >= 0.
# Claim checked: f'>=0 for all f>=0  <=>  lam*max_i(active face sum) <= 1.
random.seed(1)
mismatch = 0
trials = 0
for _ in range(2000):
    N = random.randint(2, 8)
    Dface = [Fr(0)] + [Fr(random.randint(0, 6), random.randint(1, 3)) for _ in range(N - 1)] + [Fr(0)]
    lam = Fr(random.randint(1, 12), random.randint(1, 12))
    dv = Fr(1)
    crit = lam * max(Dface[i] + Dface[i + 1] for i in range(N)) <= 1
    # nonnegativity for all f>=0 is equivalent to nonnegativity of the image of every unit vector
    ok = all(min(step([Fr(int(i == j)) for i in range(N)], Dface, lam, dv)) >= 0 for j in range(N))
    trials += 1
    mismatch += crit != ok
print("random trials:", trials, "criterion/brute-force mismatches:", mismatch)

# ---- Second part, added after reading the record: its other reported cases, recomputed with step() above ----
print("== record cases A/B/C/C2: n=11, dv=1, D=2, unit pulse f[5]=1 ==")
n = 11
v = [Fr(i - 5) for i in range(n)]
e = [Fr(0)] * n
e[5] = Fr(1)
for lab, dt in (("A", Fr(1, 4)), ("B", Fr(1, 8)), ("C", Fr(1)), ("C2", Fr(3, 8))):
    g = step(e, [Fr(2)] * (n + 1), dt, Fr(1))
    print(lab, "min =", min(g), "M:", moments(e, v, 1)[0], "->", moments(g, v, 1)[0],
          "dE =", moments(g, v, 1)[1] - moments(e, v, 1)[1],
          "sum f^2:", sum(x * x for x in e), "->", sum(x * x for x in g))

print("== record case A with the pulse in the left boundary cell (v_0 = -5) ==")
e0 = [Fr(1)] + [Fr(0)] * (n - 1)
g = step(e0, [Fr(2)] * (n + 1), Fr(1, 4), Fr(1))
dE = moments(g, v, 1)[1] - moments(e0, v, 1)[1]
formula = Fr(1, 4) * 2 * (1 + (v[0] - Fr(1, 2)) * e0[0] - (v[-1] + Fr(1, 2)) * e0[-1])
print("dE =", dE, " boundary-corrected formula dt*D*[M+(v0-dv/2)f0-(v_{n-1}+dv/2)f_{n-1}] =", formula)

print("== boundary-corrected dE formula on random nonnegative data, const D ==")
random.seed(2)
bad = 0
for _ in range(500):
    N = random.randint(2, 9)
    dv = Fr(random.randint(1, 4), random.randint(1, 4))
    D = Fr(random.randint(1, 5), random.randint(1, 3))
    dt = Fr(random.randint(1, 9), random.randint(1, 9))
    v0 = Fr(random.randint(-9, 9), random.randint(1, 3))
    vv = [v0 + i * dv for i in range(N)]
    f = [Fr(random.randint(0, 9), random.randint(1, 5)) for _ in range(N)]
    g = step(f, [D] * (N + 1), dt, dv)
    M0, E0 = moments(f, vv, dv)
    dE = moments(g, vv, dv)[1] - E0
    pred = dt * D * (M0 + (vv[0] - dv / 2) * f[0] - (vv[-1] + dv / 2) * f[-1])
    bad += dE != pred
print("mismatches out of 500:", bad)

print("== record case D: D_{i+1/2} = 1 + |2i-9|/4, dt at cfl=1, f0 = [0,0,0,1,3,1,0,0,0,0,0] ==")
Dv = [Fr(0)] + [Fr(1) + Fr(abs(2 * i - 9), 4) for i in range(n - 1)] + [Fr(0)]
dtv = Fr(1) / max(Dv[i] + Dv[i + 1] for i in range(n))
f0 = [Fr(0)] * 3 + [Fr(1), Fr(3), Fr(1)] + [Fr(0)] * 5
g = step(f0, Dv, dtv, Fr(1))
print("dt =", dtv, "min =", min(g), "M:", sum(f0), "->", sum(g), "dE =", moments(g, v, 1)[1] - moments(f0, v, 1)[1],
      "sum f^2:", sum(x * x for x in f0), "->", sum(x * x for x in g), "f1 =", [str(x) for x in g])

print("== record case E: 40 steps, D=2, dt=1/4 (r=1/2), same f0 ==")
g = f0
for _ in range(40):
    g = step(g, [Fr(2)] * (n + 1), Fr(1, 4), Fr(1))
print("min =", min(g), "mass =", sum(g), "float min =", float(min(g)))

print("== sum f^2 non-increase under the CFL condition, random variable faces ==")
random.seed(3)
bad = 0
for _ in range(1000):
    N = random.randint(2, 8)
    Df = [Fr(0)] + [Fr(random.randint(0, 6), random.randint(1, 3)) for _ in range(N - 1)] + [Fr(0)]
    s = max(Df[i] + Df[i + 1] for i in range(N))
    if s == 0:
        continue
    lam = Fr(random.randint(1, 10), 10) / s  # lam * max face sum <= 1
    f = [Fr(random.randint(0, 9)) for _ in range(N)]
    g = step(f, Df, lam, Fr(1))
    bad += sum(x * x for x in g) > sum(x * x for x in f)
print("violations out of 1000:", bad)
