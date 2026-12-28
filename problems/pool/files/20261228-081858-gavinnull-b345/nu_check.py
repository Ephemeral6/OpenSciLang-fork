# Independent recomputation of Corcione, Di Bono, Quintino, Appl. Sci. 16(4), 2094 (2026), Eqs. (1)-(11), (13).
# Pure Python (math + fractions); no input files.
import math

def F_ede(Pr):        # Eq. (2)
    return 0.6 * Pr**0.5 / (1 + 2 * Pr**0.5 + 2 * Pr) ** 0.25

def F_cu(Pr):         # Eq. (3)
    return 0.503 * Pr**0.25 / (1 + (0.492 / Pr) ** (9 / 16)) ** (4 / 9)

def nu_full(F, Pr, Ra):          # Eq. (1) with Gr = Ra/Pr (Eq. 7)
    return F(Pr) * (Ra / Pr) ** 0.25

def nu_mcadams(Ra):              # Eq. (6) with f1 = 0.4425
    return 0.4425 * Ra ** 0.25

def nu_bo(Pr, Ra):               # Eqs. (10)-(11) with f2 = 0.565, Bo = Ra*Pr
    return 0.565 * (Ra * Pr) ** 0.25

print("== main case Pr=0.025, Ra=1e8")
Pr, Ra = 0.025, 1e8
Gr, Bo = Ra / Pr, Ra * Pr
print(f"Gr={Gr:.6g} Bo={Bo:.6g} Ra^1/4={Ra**0.25:.6f} Bo^1/4={Bo**0.25:.6f}")
vals = {
    "Eq3 Churchill-Usagi full": nu_full(F_cu, Pr, Ra),
    "Eq2 Ede full": nu_full(F_ede, Pr, Ra),
    "Eq6 McAdams 0.4425 Ra^1/4": nu_mcadams(Ra),
    "Eq10 0.565 Bo^1/4": nu_bo(Pr, Ra),
}
for k, v in vals.items():
    print(f"  {k:28s} Nu = {v:.4f}")
m = vals["Eq6 McAdams 0.4425 Ra^1/4"]
for k in ["Eq3 Churchill-Usagi full", "Eq2 Ede full", "Eq10 0.565 Bo^1/4"]:
    print(f"  McAdams / {k:26s} = {m / vals[k]:.4f}")

print("== controls: asymptotic constants (paper Eq. 4: 0.5027, Eq. 8: 0.6004)")
for name, F in [("Ede", F_ede), ("C-U", F_cu)]:
    big, small = 1e12, 1e-12
    print(f"  {name}: F/Pr^1/4 at Pr=1e12 -> {F(big) / big**0.25:.4f};  F/Pr^1/2 at Pr=1e-12 -> {F(small) / small**0.5:.4f}")

print("== f1 = F/Pr^1/4 and f2 = F/Pr^1/2 (C-U, Eq. 3) vs Pr")
for p in [0.003, 0.01, 0.025, 0.1, 0.7, 1, 7, 100, 1000]:
    f = F_cu(p)
    print(f"  Pr={p:<7g} f1={f / p**0.25:.4f} f2={f / p**0.5:.4f}  McAdams/full={0.4425 / (f / p**0.25):.3f}  Bo-const/full={0.565 / (f / p**0.5):.3f}")

print("== dimensional path via Eq. (13): Ra = U_c^2 x^2/(alpha nu), Bo = U_c^2 x^2/alpha^2")
# illustrative SI input chosen to give Pr=0.025, Ra=1e8 (not from the paper)
nu_k, alpha = 2.5e-7, 1.0e-5           # m^2/s
g, beta, x = 9.81, 1.2e-4, 0.5         # m/s^2, 1/K, m
dT = 1e8 * alpha * nu_k / (g * beta * x**3)
Uc2 = g * beta * dT * x
print(f"  dT={dT:.4f} K  U_c^2={Uc2:.6g} m^2/s^2  Pr={nu_k / alpha:.4g}  Ra={Uc2 * x**2 / (alpha * nu_k):.6g}  Bo={Uc2 * x**2 / alpha**2:.6g}")
print("== negative control: Pr=7 (water), Ra=1e8: McAdams should be close to full")
print(f"  full C-U={nu_full(F_cu, 7, 1e8):.3f}  McAdams={nu_mcadams(1e8):.3f}  Bo-const={nu_bo(7, 1e8):.3f}")

print("== secondary items")
print(f"  Pr=1, Gr=Ra=Bo=1e8: Nu C-U={nu_full(F_cu, 1, 1e8):.4f}  Ede={nu_full(F_ede, 1, 1e8):.4f}")
print(f"  Pr=0.7, Ra=1e8: Nu C-U={nu_full(F_cu, 0.7, 1e8):.3f}  0.565 Bo^1/4={nu_bo(0.7, 1e8):.3f}")
from fractions import Fraction as Fr
s1 = [0.7, 1, 7, 100, 1000]; s2 = [0.001, 0.005, 0.01, 0.025]
f1 = lambda p: F_cu(p) / p**0.25
f2 = lambda p: F_cu(p) / p**0.5
print(f"  f1_CU max/min on {s1}: {max(map(f1, s1)) / min(map(f1, s1)):.4f}")
print(f"  f1_CU max/min on {s2}: {max(map(f1, s2)) / min(map(f1, s2)):.4f}")
print(f"  f2_CU max/min on {s2}: {max(map(f2, s2)) / min(map(f2, s2)):.4f}")
# Eq. (12) -> (13): (1/2) Uc^2 = g b (Tav - Tinf) x with Tav = (Tp+Tinf)/2  =>  Uc^2 = g b (Tp - Tinf) x
for gb, Tp, Ti, xx in [(Fr(3, 11), Fr(350), Fr(290), Fr(2, 5)), (Fr(1), Fr(7, 2), Fr(-1, 3), Fr(9))]:
    Tav = (Tp + Ti) / 2
    assert 2 * gb * (Tav - Ti) * xx == gb * (Tp - Ti) * xx
print("  Eq.12 with Tav=(Tp+Tinf)/2 gives Uc^2 = g*beta*(Tp-Tinf)*x exactly: True")
# Appendix (A24)/(A33): delta^4 ~ x^2 / (gbdT x) -> delta ~ x^(1/4); Ra, Bo ~ x^3
e = Fr(2 - 1, 4)
print(f"  delta_t ~ x^{e}; delta_t/x ~ x^{e - 1} = (x^3)^{(e - 1) / 3}  -> Ra^-1/4 and Bo^-1/4")
# Eqs. (22)/(27): delta_t/x ~ Ra^-gamma -> delta_t ~ x^(1-3 gamma); Eq.(14) wants increasing, concave
for gm in [Fr(1, 5), Fr(1, 4), Fr(1, 3), Fr(2, 5)]:
    p = 1 - 3 * gm
    print(f"  gamma={gm}: exponent {p}, increasing and concave: {0 < p < 1}")
# dimension vectors (m, s, K, kg): Ra = g*beta*dT*x^3/(alpha*nu) must be dimensionless
def dims_Ra(g, b, dT, x, nu, al):
    return tuple(g[i] + b[i] + dT[i] + 3 * x[i] - nu[i] - al[i] for i in range(4))
G, B, T, X, D = (1, -2, 0, 0), (0, 0, -1, 0), (0, 0, 1, 0), (1, 0, 0, 0), (2, -1, 0, 0)
MU, K, ONE = (-1, -1, 0, 1), (1, -3, -1, 1), (0, 0, 0, 0)
print("  dims(Ra) correct inputs:", dims_Ra(G, B, T, X, D, D))
print("  dims(Ra) mu as nu      :", dims_Ra(G, B, T, X, MU, D))
print("  dims(Ra) k as alpha    :", dims_Ra(G, B, T, X, D, K))
print("  dims(Ra) beta*dT as beta:", dims_Ra(G, ONE, T, X, D, D))
print("  2^63 > i64 max (2^63-1):", 2**63 > 2**63 - 1)
