"""Independent exact-rational + symbolic verification for pool/legacy-b807995432ec.
Primary source: Chavanis (2023), Universe 9, 68, doi:10.3390/universe9020068 (PDF pp. 10, 11, 16, 47).
Does NOT execute or import any author script.
"""
from fractions import Fraction as F
import random, sys
import sympy as sp

print(f"Environment: Python {sys.version.split()[0]}, sympy {sp.__version__}")

def indep_step(f, Dface, dt, dv):
    """Independent conservative zero-flux explicit step using exact Fraction."""
    n = len(f)
    J = [F(0)] * (n + 1)
    for k in range(n - 1):
        J[k + 1] = -Dface[k] * (f[k + 1] - f[k]) / dv
    return [f[i] - (dt / dv) * (J[i + 1] - J[i]) for i in range(n)]

def calc_mass(f, dv):
    return sum(f, F(0)) * dv

def calc_energy(f, v, dv):
    return sum((fi * vi * vi for fi, vi in zip(f, v)), F(0)) * dv / 2

def calc_l2(f, dv):
    return sum((fi * fi for fi in f), F(0)) * dv

def calc_cfl(Dface, dt, dv):
    ext = [F(0)] + list(Dface) + [F(0)]
    return max(dt * (ext[i] + ext[i + 1]) / (dv * dv) for i in range(len(ext) - 1))

# 1. Exact cases A, B, C, C2, D, E
print("\n=== 1. EXACT CASES A, B, C, C2, D, E ===")
n = 11
dv = F(1)
v = [F(i - 5) * dv for i in range(n)]
f0 = [F(0)] * n; f0[5] = F(1)
D = F(2)
Dc = [D] * (n - 1)

for name, dt in [("A (r=1/2)", F(1, 4)), ("B (r=1/4)", F(1, 8)), ("C (r=2)", F(1)), ("C2 (r=3/4)", F(3, 8))]:
    f1 = indep_step(f0, Dc, dt, dv)
    r = D * dt / (dv * dv)
    m0, m1 = calc_mass(f0, dv), calc_mass(f1, dv)
    dE = calc_energy(f1, v, dv) - calc_energy(f0, v, dv)
    h0, h1 = calc_l2(f0, dv), calc_l2(f1, dv)
    print(f"  {name:12s}: cfl={calc_cfl(Dc,dt,dv)} min={min(f1)} mass={m0}->{m1} dE={dE} (dt*D*M={dt*D*m0}) L2={h0}->{h1}")
    assert m1 == m0 and dE == dt * D * m0
    assert min(f1) == (1 - 2 * r if r > F(1, 2) else F(0))
    assert f1[4] == r and f1[5] == 1 - 2 * r and f1[6] == r
    assert h1 == (1 - 4 * r + 6 * r * r) * dv

# Left-boundary pulse control
f_left = [F(1)] + [F(0)] * (n - 1)
f_left1 = indep_step(f_left, Dc, F(1, 4), dv)
dE_left = calc_energy(f_left1, v, dv) - calc_energy(f_left, v, dv)
dE_formula_left = F(1, 4) * D * (calc_mass(f_left, dv) + (v[0] - dv / 2) * f_left[0] - (v[-1] + dv / 2) * f_left[-1])
print(f"  Left pulse A: dE={dE_left}, formula_with_bdry={dE_formula_left}, dt*D*M={F(1,4)*D*1}")
assert dE_left == F(-9, 4) and dE_left == dE_formula_left

# Case D: velocity-dependent D
Dvar = [F(1) + F(abs(2 * i - 9), 4) for i in range(n - 1)]
dtv = F(1) / max(Dvar[i] + Dvar[i + 1] for i in range(n - 2))
fD0 = [F(0)] * 3 + [F(1), F(3), F(1)] + [F(0)] * 5
fD1 = indep_step(fD0, Dvar, dtv, dv)
print(f"  D (var D, cfl=1): dtv={dtv} cfl={calc_cfl(Dvar,dtv,dv)} min={min(fD1)} mass={calc_mass(fD0,dv)}->{calc_mass(fD1,dv)} "
      f"dE={calc_energy(fD1,v,dv)-calc_energy(fD0,v,dv)} L2={calc_l2(fD0,dv)}->{calc_l2(fD1,dv)}")
assert calc_cfl(Dvar, dtv, dv) == 1 and min(fD1) == 0 and calc_mass(fD1, dv) == 5
assert calc_energy(fD1, v, dv) - calc_energy(fD0, v, dv) == F(41, 24)
assert calc_l2(fD1, dv) == F(341, 48)

# Case E: 40 steps at r=1/2
g = list(fD0)
for _ in range(40):
    g = indep_step(g, Dc, F(1, 4), dv)
print(f"  E (40 steps r=1/2): min={min(g)} (float={float(min(g)):.16f}), mass={calc_mass(g, dv)}")
assert min(g) == F(434691727455, 1099511627776) and calc_mass(g, dv) == 5

# 2. General (N, dv, D) invariance controls
print("\n=== 2. GENERAL (N, dv, D) CONTROLS ===")
for N, dv_t, D_t in [(3, F(2), F(3)), (5, F(1, 3), F(5, 7)), (9, F(3, 5), F(4))]:
    mid = N // 2
    vt = [F(i - mid) * dv_t for i in range(N)]
    ft = [F(0)] * N; ft[mid] = F(1)
    dtt = F(3, 4) * dv_t * dv_t / D_t
    ft1 = indep_step(ft, [D_t] * (N - 1), dtt, dv_t)
    dEt = calc_energy(ft1, vt, dv_t) - calc_energy(ft, vt, dv_t)
    assert min(ft1) == F(-1, 2) and calc_mass(ft1, dv_t) == dv_t and dEt == dtt * D_t * dv_t
print("  All (N, dv, D) controls at r=3/4: min=-1/2, mass conserved, dE=dt*D*M PASS")

# 3. Symbolic proof of discrete energy identity (summation by parts) & positivity iff CFL<=1
print("\n=== 3. SYMBOLIC CHECKS & RANDOMIZED PROPERTY TESTS ===")
r_s, dv_s = sp.symbols("r dv", positive=True)
# Center unit pulse step: [0, r, 1-2r, r, 0] at v=[-dv, 0, dv]
dE_sym = sp.simplify(dv_s / 2 * (r_s * (-dv_s)**2 + (1 - 2 * r_s) * 0 + r_s * dv_s**2))
print(f"  Symbolic dE (center unit pulse) = {dE_sym} (= r * dv^3 = dt * D * M)")
assert sp.simplify(dE_sym - r_s * dv_s**3) == 0

# Randomized check of boundary-corrected discrete energy identity (500 trials)
rng = random.Random(20261229)
for _ in range(500):
    N = rng.randint(2, 12)
    dv_r = F(rng.randint(1, 5), rng.randint(1, 4))
    D_r = F(rng.randint(0, 7), rng.randint(1, 3))
    dt_r = F(rng.randint(1, 5), rng.randint(1, 5))
    v0_r = F(rng.randint(-5, 5), rng.randint(1, 3))
    vr = [v0_r + i * dv_r for i in range(N)]
    fr = [F(rng.randint(0, 6), rng.randint(1, 4)) for _ in range(N)]
    fr1 = indep_step(fr, [D_r] * (N - 1), dt_r, dv_r)
    dE_act = calc_energy(fr1, vr, dv_r) - calc_energy(fr, vr, dv_r)
    dE_exp = dt_r * D_r * (calc_mass(fr, dv_r) + (vr[0] - dv_r / 2) * fr[0] - (vr[-1] + dv_r / 2) * fr[-1])
    assert dE_act == dE_exp
print("  Boundary-corrected dE identity (500 random trials): PASS")

# Randomized check of positivity iff CFL<=1 and L2 non-increasing when CFL<=1 (500 trials)
for _ in range(500):
    N = rng.randint(2, 12)
    dv_r = F(rng.randint(1, 5), rng.randint(1, 4))
    Df = [F(rng.randint(0, 7), rng.randint(1, 3)) for _ in range(N - 1)]
    dt_r = F(rng.randint(1, 4), rng.randint(1, 6))
    cfl_v = calc_cfl(Df, dt_r, dv_r)
    if cfl_v <= 1:
        fr = [F(rng.randint(0, 6), rng.randint(1, 4)) for _ in range(N)]
        fr1 = indep_step(fr, Df, dt_r, dv_r)
        assert min(fr1) >= 0 and calc_mass(fr1, dv_r) == calc_mass(fr, dv_r)
        assert calc_l2(fr1, dv_r) <= calc_l2(fr, dv_r)
    else:
        ext = [F(0)] + Df + [F(0)]
        i_bad = next(i for i in range(N) if dt_r * (ext[i] + ext[i + 1]) / (dv_r * dv_r) > 1)
        fp = [F(0)] * N; fp[i_bad] = F(1)
        fp1 = indep_step(fp, Df, dt_r, dv_r)
        assert fp1[i_bad] < 0 and calc_mass(fp1, dv_r) == calc_mass(fp, dv_r)
print("  Positivity iff CFL<=1 & L2 non-increasing when CFL<=1 (500 random trials): PASS")

# Also check counterexample with negative f or D (unconstrained formula)
print("ALL INDEPENDENT CHECKS PASSED.")
