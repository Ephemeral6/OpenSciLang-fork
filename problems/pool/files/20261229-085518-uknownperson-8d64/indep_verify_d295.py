"""Independent recomputation for pool/legacy-d295b7432616.
Tables 1-6 and equations were verified directly from the publisher HTML and PDF
of Hu, Ma, Liang, Song, Fu (2022), Front. Earth Sci. 10:862850,
doi:10.3389/feart.2022.862850 (pp. 3-5, 7-10).
Does NOT execute or import any author script.
"""
import math, sys
import numpy as np

print(f"Environment: Python {sys.version.split()[0]}, numpy {np.__version__}")

L = [100, 200, 400, 600, 800]
N = [2, 4, 6, 8, 10]
T2 = {
    100: [2.745, 1.499, 1.053, 0.739, 0.591],
    200: [1.298, 0.692, 0.518, 0.383, 0.285],
    400: [0.674, 0.397, 0.261, 0.194, 0.143],
    600: [0.432, 0.296, 0.172, 0.128, 0.098],
    800: [0.337, 0.201, 0.133, 0.098, 0.072],
}
T3a = [5.201, 2.404, 1.258, 0.790, 0.625]
T3b = [0.908, 0.889, 0.853, 0.828, 0.821]
T4_d = [0.406, 0.267, 0.156, 0.111, 0.088]
T4_f = [5.019, 3.305, 2.088, 1.362, 1.064]
T4_g = [0.0103, 0.0094, 0.0085, 0.0079, 0.0077]
T5_L = [450.34, 439.29, 419.93, 388.48, 363.17]
T5_E = [0.455, 0.320, 0.215, 0.174, 0.153]
T6 = [2.988, 1.432, 0.775, 0.475, 0.343]

def E(n, l):
    return T2[l][N.index(n)]

def maxrel_pair(pred, obs):
    return max(abs(p - o) / o for p, o in zip(pred, obs))

print("\n=== 1. MONOTONICITY & E*l SCALING ===")
row_mono = all(all(T2[l][i] > T2[l][i+1] for i in range(4)) for l in L)
col_mono = all(all(E(n, L[j]) > E(n, L[j+1]) for j in range(4)) for n in N)
print(f"Table 2 strict row monotonicity (E decreases with n): {row_mono}")
print(f"Table 2 strict col monotonicity (E decreases with l): {col_mono}")

for n in N:
    prods = [E(n, l) * l for l in L]
    x = np.log(L); y = np.log([E(n, l) for l in L])
    slope, intercept = np.polyfit(x, y, 1)
    r2 = 1 - np.sum((y - (slope*x + intercept))**2) / np.sum((y - y.mean())**2)
    print(f"n={n:2d}: E*l={[round(p,1) for p in prods]} max/min={max(prods)/min(prods):.3f} slope={slope:.4f} R2={r2:.5f}")

prods6 = [v * l for v, l in zip(T6, L)]
s6, i6 = np.polyfit(np.log(L), np.log(T6), 1)
r2_6 = 1 - np.sum((np.log(T6) - (s6*np.log(L) + i6))**2) / np.sum((np.log(T6) - np.mean(np.log(T6)))**2)
print(f"45deg T6: E*l={[round(p,1) for p in prods6]} max/min={max(prods6)/min(prods6):.3f} slope={s6:.4f} R2={r2_6:.5f}")

print("\n=== 2. MODEL COMPARISON: E=C(n)/l vs Eq 15 (Table 4) & Eq 25 ===")
for i, n in enumerate(N):
    obs = [E(n, l) for l in L]
    C = sum(o * l for o, l in zip(obs, L)) / 5.0
    m_1p = maxrel_pair([C / l for l in L], obs)
    pred15 = [T4_d[i] + T4_f[i] * math.exp(-T4_g[i] * l) for l in L]
    m_15 = maxrel_pair(pred15, obs)
    print(f"  n={n:2d}: C={C:.2f}, E=C/l maxrel={m_1p:.4f}, Eq15(Table4) maxrel={m_15:.4f}, Eq15[l=100]={pred15[0]:.3f} vs T2={obs[0]:.3f}")
C6 = sum(v * l for v, l in zip(T6, L)) / 5.0
print(f"  45deg: C={C6:.2f}, E=C/l maxrel={maxrel_pair([C6/l for l in L], T6):.4f}, Eq25 maxrel={maxrel_pair([0.434+5.97*math.exp(-l/116.64) for l in L], T6):.4f}")

print("\n=== 3. EQ 6 REFIT (LOG-LOG) vs TABLE 3 ===")
for j, l in enumerate(L):
    x = np.log(N); y = np.log(T2[l])
    s, c = np.polyfit(x, y, 1)
    print(f"  l={l}: a={math.exp(c):.3f} (T3 {T3a[j]:.3f}), b={-s:.3f} (T3 {T3b[j]:.3f})")

print("\n=== 4. EQ 8, EQ 9, EQ 18/19 ===")
for l in (100, 800):
    print(f"  Eq 8 l={l}: printed={-1.289*l+0.914:.3f}, with 1e-4={-1.289e-4*l+0.914:.4f}")
w_eq9 = max(abs(661.549 * l**(-1.053) * n**(1.289e-4*l - 0.914) - E(n, l)) / E(n, l) for l in L for n in N)
print(f"  Eq 9 max rel err = {w_eq9:.4f}")
for tag, c0 in [("Eq19 0.0108", 0.0108), ("Eq18 0.011", 0.011)]:
    w = max(abs(0.621*math.exp(-0.2145*n) + 7.626*math.exp(3.375e-4*n*l - c0*l - 0.2103*n) - E(n, l)) / E(n, l) for l in L for n in N)
    print(f"  {tag} max rel err = {w:.4f}")

print("\n=== 5. CONCLUSION 1-4 vs BODY & TABLE 2 ===")
w1, w1_pt = max((abs(((23.67*math.exp(-0.0008*l) - 1.366*n)*math.exp(-0.0056*l) - 0.135*n + 2.07) - E(n, l)) / E(n, l), (n, l)) for l in L for n in N)
c1_2_100 = (23.67*math.exp(-0.0008*100) - 1.366*2)*math.exp(-0.0056*100) - 0.135*2 + 2.07
print(f"  Concl.1 (with parens): at (2,100)={c1_2_100:.5f} (T2=2.745), maxrel={w1:.5f} at {w1_pt}")

def c2_prod(n, l):
    return (24.237 - 1.379*n) * math.exp(-0.0055*l) * math.exp(0.0463*n) - 0.139*n + 2.222
def c2_nest(n, l):
    return (24.237 - 1.379*n) * math.exp(-0.0055*l * math.exp(0.0463*n)) - 0.139*n + 2.222

w2p, w2p_pt = max((abs(c2_prod(n, l) - E(n, l)) / E(n, l), (n, l)) for l in L for n in N)
w2n, w2n_pt = max((abs(c2_nest(n, l) - E(n, l)) / E(n, l), (n, l)) for l in L for n in N)
print(f"  Concl.2 (product reading, original record): maxrel={w2p:.5f} at {w2p_pt} (pred={c2_prod(*w2p_pt):.5f} vs T2={E(*w2p_pt):.3f})")
print(f"  Concl.2 (nested reading, printed PDF p.9):  maxrel={w2n:.5f} at {w2n_pt} (pred={c2_nest(*w2n_pt):.5f} vs T2={E(*w2n_pt):.3f})")
print(f"  Concl.3 L(n)=-28.98n+978.442: {[round(-28.98*n+978.442, 1) for n in N]} vs Eq23 {[round(-11.26*n+479.787, 1) for n in N]} vs T5 {T5_L}")
print(f"  Concl.4 Ew(n)=-0.143n+2.321: {[round(-0.143*n+2.321, 3) for n in N]} vs Eq24 {[round(0.736*n**-0.667, 3) for n in N]} vs T5 {T5_E}")

print("\n=== 6. THRESHOLD GAMMA (EQ 22 & TABLE 5) & SAME n/l PAIRS & C/l THRESHOLD ===")
for i, n in enumerate(N):
    gam = T4_g[i] * T4_f[i] * math.exp(-T4_g[i] * T5_L[i])
    cem = T4_d[i] + T4_f[i] * math.exp(-T4_g[i] * T5_L[i])
    print(f"  n={n:2d}: gamma={gam:.6e} GPa/mm, CEM={cem:.3f} (T5 {T5_E[i]:.3f})")

for (n1, l1), (n2, l2) in [((2, 100), (4, 200)), ((4, 200), (8, 400)), ((2, 200), (4, 400)), ((2, 400), (4, 800))]:
    print(f"  n/l={n1/l1:.4f}: E({n1},{l1})={E(n1,l1)} E({n2},{l2})={E(n2,l2)} ratio={E(n1,l1)/E(n2,l2):.3f}")

for n in N:
    C = sum(E(n, l) * l for l in L) / 5.0
    print(f"  E=C/l with gamma=5e-4, n={n:2d}: C={C:.2f}, l_c={math.sqrt(C/5e-4):.1f} mm, E(l_c)={C/math.sqrt(C/5e-4):.3f} GPa")
