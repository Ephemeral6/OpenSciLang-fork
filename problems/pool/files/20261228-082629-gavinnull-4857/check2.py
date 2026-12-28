"""Supplementary independent checks (Hu et al. 2022, Front. Earth Sci. 10:862850).
E in GPa, l in mm. Inputs transcribed from the article HTML."""
import numpy as np
from scipy.optimize import curve_fit

L = np.array([100., 200., 400., 600., 800.])
N = np.array([2., 4., 6., 8., 10.])
T2 = np.array([[2.745, 1.499, 1.053, 0.739, 0.591],
               [1.298, 0.692, 0.518, 0.383, 0.285],
               [0.674, 0.397, 0.261, 0.194, 0.143],
               [0.432, 0.296, 0.172, 0.128, 0.098],
               [0.337, 0.201, 0.133, 0.098, 0.072]])
T6 = np.array([2.988, 1.432, 0.775, 0.475, 0.343])
nn, ll = np.meshgrid(N, L)  # same shape as T2

def worst(pred):
    r = np.abs(pred - T2) / T2
    i, j = np.unravel_index(r.argmax(), r.shape)
    return r.max(), int(N[j]), int(L[i]), pred[i, j], T2[i, j]

print("a) E=C/l with C = arithmetic mean of E*l (alternative criterion)")
for j, n in enumerate(N):
    C = np.mean(T2[:, j] * L)
    print("  n=%2d C=%.2f maxrel=%.4f" % (n, C, np.max(np.abs(C / L - T2[:, j]) / T2[:, j])))
C6 = np.mean(T6 * L)
s6 = np.polyfit(np.log(L), np.log(T6), 1)[0]
print("  45deg (Table 6): E*l=%s max/min=%.3f slope=%.4f C=%.1f maxrel(C/l)=%.3f  Eq25 maxrel=%.3f" % (
    np.round(T6 * L, 1), (T6 * L).max() / (T6 * L).min(), s6, C6, np.max(np.abs(C6 / L - T6) / T6),
    np.max(np.abs(0.434 + 5.97 * np.exp(-L / 116.64) - T6) / T6)))

print("b) Eq 6 refit E=a n^-b per l: log-linear OLS and nonlinear LSQ vs Table 3")
T3a = [5.201, 2.404, 1.258, 0.790, 0.625]; T3b = [0.908, 0.889, 0.853, 0.828, 0.821]
for i, l in enumerate(L):
    s, c = np.polyfit(np.log(N), np.log(T2[i]), 1)
    p, _ = curve_fit(lambda n, a, b: a * n**(-b), N, T2[i], p0=(3, 0.9))
    print("  l=%3d logOLS a=%.3f b=%.3f | NLS a=%.3f b=%.3f | Table3 a=%.3f b=%.3f" % (
        l, np.exp(c), -s, p[0], p[1], T3a[i], T3b[i]))

print("c) max relative error over the 25 cells")
eq9 = 661.549 * ll**(-1.053) * nn**(1.289e-4 * ll - 0.914)
eq19 = 0.621 * np.exp(-0.2145 * nn) + 7.626 * np.exp(3.375e-4 * nn * ll - 0.0108 * ll - 0.2103 * nn)
eq19b = 0.621 * np.exp(-0.2145 * nn) + 7.626 * np.exp(3.375e-4 * nn * ll - 0.011 * ll - 0.2103 * nn)
c1 = (23.67 * np.exp(-0.0008 * ll) - 1.366 * nn) * np.exp(-0.0056 * ll) - 0.135 * nn + 2.07
c2_nested = (24.237 - 1.379 * nn) * np.exp(-0.0055 * ll * np.exp(0.0463 * nn)) - 0.139 * nn + 2.222
c2_product = (24.237 - 1.379 * nn) * np.exp(-0.0055 * ll) * np.exp(0.0463 * nn) - 0.139 * nn + 2.222
for name, P in [("Eq9", eq9), ("Eq19 (0.0108)", eq19), ("Eq19 with 0.011", eq19b), ("Concl1", c1),
                ("Concl2 as e^(-0.0055 l e^(0.0463n)) [HTML MathML]", c2_nested),
                ("Concl2 as e^(-0.0055l)*e^(0.0463n)", c2_product)]:
    w = worst(P)
    print("  %-50s max=%.4f at n=%d l=%d (pred %.5f vs %.3f)" % ((name,) + w))

print("d) equal joint density n/l pairs")
idx = lambda n, l: T2[list(L).index(l), list(N).index(n)]
for (a, b), (c, d) in [((2, 100), (4, 200)), ((4, 200), (8, 400)), ((2, 200), (4, 400)), ((2, 400), (4, 800))]:
    print("  E(%d,%d)=%.3f E(%d,%d)=%.3f ratio=%.3f" % (a, b, idx(a, b), c, d, idx(c, d), idx(a, b) / idx(c, d)))

print("e) if E=C/l (C=mean E*l), |dE/dl|=C/l^2=5e-4 -> l_c=sqrt(C/5e-4)")
for j, n in enumerate(N):
    C = np.mean(T2[:, j] * L)
    print("  n=%2d l_c=%.1f mm" % (n, np.sqrt(C / 5e-4)))

print("f) Eq 24 refit Ew=c n^p to Table 5 by nonlinear LSQ")
Ew = np.array([0.455, 0.32, 0.215, 0.174, 0.153])
p, _ = curve_fit(lambda n, c, q: c * n**q, N, Ew, p0=(0.7, -0.7))
pred = p[0] * N**p[1]
print("  c=%.4f p=%.4f R2=%.4f ; Eq24 R2=%.4f" % (p[0], p[1], 1 - np.sum((pred - Ew)**2) / np.sum((Ew - Ew.mean())**2),
      1 - np.sum((0.736 * N**-0.667 - Ew)**2) / np.sum((Ew - Ew.mean())**2)))
