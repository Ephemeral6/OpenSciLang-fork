"""Independent recomputation for Hu et al. (2022), Front. Earth Sci. 10:862850.
Inputs transcribed from the article's HTML full text (Tables 2, 4, 5; Eqs 15, 22-24;
Conclusions 1-4). E in GPa, l in mm."""
import numpy as np
from scipy.optimize import minimize_scalar

L = np.array([100., 200., 400., 600., 800.])
N = [2, 4, 6, 8, 10]
T2 = np.array([  # rows: l; cols: n
    [2.745, 1.499, 1.053, 0.739, 0.591],
    [1.298, 0.692, 0.518, 0.383, 0.285],
    [0.674, 0.397, 0.261, 0.194, 0.143],
    [0.432, 0.296, 0.172, 0.128, 0.098],
    [0.337, 0.201, 0.133, 0.098, 0.072]])
T4 = {2: (0.406, 5.019, 0.0103), 4: (0.267, 3.305, 0.0094), 6: (0.156, 2.088, 0.0085),
      8: (0.111, 1.362, 0.0079), 10: (0.088, 1.064, 0.0077)}
T5_L = {2: 450.34, 4: 439.29, 6: 419.93, 8: 388.48, 10: 363.17}
T5_E = {2: 0.455, 4: 0.32, 6: 0.215, 8: 0.174, 10: 0.153}

print("1) Row monotonicity of Table 2 (fixed l, increasing n)")
for i, l in enumerate(L):
    r = T2[i]
    d = np.diff(r)
    print("  l=%4d  E=%s  strictly decreasing=%s  max ratio E(n+2)/E(n)=%.3f" %
          (l, r, bool((d < 0).all()), (r[1:] / r[:-1]).max()))
print("  column monotonicity (fixed n, increasing l):",
      all((np.diff(T2[:, j]) < 0).all() for j in range(5)))

print("\n2) E*l per n, log-log slope, one-parameter fit E=C/l")
for j, n in enumerate(N):
    E = T2[:, j]
    El = E * L
    slope, icpt = np.polyfit(np.log(L), np.log(E), 1)
    # C by three criteria
    C_log = np.exp(np.mean(np.log(El)))                       # LSQ in log space
    C_lin = np.sum(E / L) / np.sum(1 / L**2)                  # LSQ in linear space
    f = lambda C: np.max(np.abs(C / L - E) / E)
    C_mm = minimize_scalar(f, bounds=(El.min(), El.max()), method="bounded",
                           options={"xatol": 1e-10}).x       # minimax relative error
    err = lambda C: 100 * np.max(np.abs(C / L - E) / E)
    print("  n=%2d  E*l=%s  max/min=%.4f  slope=%.4f  maxrelerr%%: logLSQ=%.2f linLSQ=%.2f minimax=%.2f (C=%.2f)"
          % (n, np.round(El, 1), El.max() / El.min(), slope, err(C_log), err(C_lin), err(C_mm), C_mm))

print("\n3) Eq 15 E(l)=d+f*exp(-g*l) with Table 4 parameters vs Table 2")
for j, n in enumerate(N):
    d, fpar, g = T4[n]
    pred = d + fpar * np.exp(-g * L)
    rel = 100 * (pred - T2[:, j]) / T2[:, j]
    print("  n=%2d pred=%s relerr%%=%s  max|rel|=%.2f%%" % (n, np.round(pred, 4), np.round(rel, 2), np.abs(rel).max()))

print("\n4) Conclusion 1 and 2 formulas vs Table 2 / Eq 9 / Eq 19")
c1 = lambda n, l: (23.67 * np.exp(-0.0008 * l) - 1.366 * n) * np.exp(-0.0056 * l) - 0.135 * n + 2.07
c2 = lambda n, l: (24.237 - 1.379 * n) * np.exp(-0.0055 * l * np.exp(0.0463 * n)) - 0.139 * n + 2.222
eq9 = lambda n, l: 661.549 * l**(-1.053) * n**(1.289e-4 * l - 0.914)
eq19 = lambda n, l: 0.621 * np.exp(-0.2145 * n) + 7.626 * np.exp(3.375e-4 * n * l - 0.0108 * l - 0.2103 * n)
for (n, l) in [(2, 100), (10, 100), (2, 800), (10, 800)]:
    j = N.index(n); i = list(L).index(l)
    print("  n=%2d l=%3d  Table2=%.3f  Concl1=%.4f  Concl2=%.4f  Eq9=%.4f  Eq19=%.4f"
          % (n, l, T2[i, j], c1(n, l), c2(n, l), eq9(n, l), eq19(n, l)))

print("\n5) Eq 8 printed b=-1.289 l+0.914 vs Table 3 b (0.908..0.821)")
for l in L:
    print("  l=%3d  printed=%.3f  with x1e-4=%.4f" % (l, -1.289 * l + 0.914, -1.289e-4 * l + 0.914))

print("\n6) CSEM / CEM: Eq 23, Eq 24, Conclusions 3, 4 vs Table 5; implied gamma from Eq 22")
for n in N:
    d, fpar, g = T4[n]
    Lc = T5_L[n]
    gamma = g * fpar * np.exp(-g * Lc)         # |k| at l = L(n) (Eq 20) -> threshold gamma
    cem = d + fpar * np.exp(-g * Lc)            # Eq 15 at CSEM
    print("  n=%2d  T5 L=%.2f  Eq23=%.3f  Concl3=%.3f | T5 Ew=%.3f  Eq15(L)=%.4f  Eq24=%.4f  Concl4=%.3f | gamma=%.4e"
          % (n, Lc, -11.26 * n + 479.787, -28.98 * n + 978.442, T5_E[n], cem,
             0.736 * n**-0.667, -0.143 * n + 2.321, gamma))
# sensitivity of implied gamma to rounding of L (+-0.005 mm) and g (+-0.00005)
gs = []
for n in N:
    d, fpar, g = T4[n]
    for dg in (-5e-5, 0, 5e-5):
        for df in (-5e-4, 0, 5e-4):
            gs.append((g + dg) * (fpar + df) * np.exp(-(g + dg) * T5_L[n]))
print("  gamma range under table rounding of f,g: %.4e .. %.4e" % (min(gs), max(gs)))
# Linear fit of Table 5 CSEM vs n, and power fit of CEM vs n
p = np.polyfit(N, [T5_L[n] for n in N], 1)
q = np.polyfit(np.log(N), np.log([T5_E[n] for n in N]), 1)
print("  OLS Table5 L(n) = %.3f n + %.3f ;  power fit Ew = %.4f n^%.4f" % (p[0], p[1], np.exp(q[1]), q[0]))
