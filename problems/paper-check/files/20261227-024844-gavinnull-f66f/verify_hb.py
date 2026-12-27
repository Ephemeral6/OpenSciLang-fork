"""Independent checks of arXiv:2311.01218v1 (Han & Bester), written for the OpenSciLang
verification of record 20261227-020858-ephemeral6-0472.  Python 3.11, numpy, scipy, mpmath.
Usage:  python verify_hb.py            (all checks, ~10 s)
        python verify_hb.py --inject   (error-injection controls)"""
import sys, math, itertools
import numpy as np
import mpmath as mp
from scipy.linalg import expm
from scipy.optimize import brentq, least_squares

INJECT = "--inject" in sys.argv
KB = 8.617333262e-2   # meV / K
HBAR = 6.582119569e-13  # meV s

# ---------------- A. Eq. (7), taken literally, also for ng < ne (negative upper index)
def genlag(n, a, x):
    """L_n^(a)(x) = sum_k (-1)^k binom(n+a, n-k) x^k / k!, generalized binomial (any integer a)."""
    tot = mp.mpf(0)
    for k in range(n + 1):
        m = n - k
        b = mp.mpf(1)
        for j in range(m):
            b *= (n + a - j)
        b /= mp.factorial(m)
        tot += (-1) ** k * b * mp.mpf(x) ** k / mp.factorial(k)
    return tot

def eq7(ne, ng, S, flip=False):
    a = ng - ne
    pref = mp.factorial(ng) / mp.factorial(ne) if flip else mp.factorial(ne) / mp.factorial(ng)
    return float(mp.e ** (-S) * pref * mp.mpf(S) ** a * genlag(ne, a, S) ** 2)

def fc_numeric(S, nmax=10, N=160):
    """|<m|D(sqrt S)|n>|^2 from the displacement operator in a truncated Fock basis."""
    a = np.diag(np.sqrt(np.arange(1, N)), 1)
    D = expm(math.sqrt(S) * (a.T - a))
    return np.abs(D[:nmax + 1, :nmax + 1]) ** 2

print("A. Eq.(7) vs displacement-operator overlaps (ne=0..4, ng=0..8, both ne<=ng and ne>ng)")
worst = 0.0
for S in (0.05, 0.12, 0.7, 2.0):
    M = fc_numeric(S)
    for ne in range(5):
        for ng in range(9):
            worst = max(worst, abs(eq7(ne, ng, S, flip=INJECT) - M[ne, ng]))
print(f"   max |Eq7 - numeric| = {worst:.2e}" + ("   [INJECTED: factorial ratio inverted]" if INJECT else ""))

# ---------------- B. toy model of Fig. 2: n1*w1 + n2*w2 + n3*w3 = 6 w1
def toy(w=(1, 2, 3)):
    return [n for n in itertools.product(range(7), repeat=3) if sum(k * x for k, x in zip(n, w)) == 6]
print("B. toy model, w1:w2:w3 = 1:2:3 ->", len(toy()), "final states:", toy())
print("   literal text 'dE = 2 hbar w1' (w3 = 3 w1 would be required by 6w1=2w3):",
      "with w3 = w1 the model is ill-defined; with w3=4w1 ->", len(toy((1, 2, 4))), "states")

# ---------------- C. single-mode Eq. (11)-(12)
def line_weights(S, hw, T, nemax=60, ngmax=90, nemax_override=None):
    """Weights W_p of lines at E0 - E = p*hw (p = ng - ne), Boltzmann over ne (Eq. 11)."""
    nem = nemax_override if nemax_override is not None else nemax
    M = fc_numeric(S, nmax=ngmax, N=260)
    beta = 1.0 / (KB * T) if T > 0 else np.inf
    f = np.array([math.exp(-beta * hw * n) if T > 0 else float(n == 0) for n in range(nem + 1)])
    f /= f.sum()
    W = {}
    for ne in range(nem + 1):
        for ng in range(ngmax + 1):
            W[ng - ne] = W.get(ng - ne, 0.0) + f[ne] * M[ne, ng]
    return W

hw_fig = 13.92  # meV, Stokes peak position measured on Fig. 5(a) vector curves
print("C1. single-mode Eq.(12) weights, hw = 13.92 meV, S = 0.12")
for T in (50, 100, 140, 150, 200, 250, 300):
    W = line_weights(0.12, hw_fig, T, nemax_override=(1 if INJECT else None))
    print(f"   T={T:3d} K  sum W={sum(W.values()):.9f}  W(-1)/W(+1)={W[-1]/W[1]:.4f}  exp(-hw/kT)={math.exp(-hw_fig/(KB*T)):.4f}"
          + ("  [INJECTED: ne<=1]" if INJECT else ""))

# anti-Stokes/Stokes peak heights measured on Fig. 5(a) (output of fig5_vec.py, heights in pt,
# far-wing baseline); a ZPL Lorentz tail of 0.077 pt at |dE|=13.9 meV (FWHM 2 meV, ZPL height 15.16) is subtracted.
fig5a = {300: (3.10, 1.83), 250: (3.01, 1.60), 200: (2.87, 1.31), 150: (2.65, 0.94), 100: (2.36, 0.53)}
tail = 15.16 * 1.0 / (13.92 ** 2 + 1.0)
print(f"C2. Fig.5(a) anti-Stokes/Stokes height ratio (ZPL tail {tail:.3f} pt subtracted) vs exp(-hw/kT)")
for T, (hs, ha) in fig5a.items():
    r = (ha - tail) / (hs - tail)
    print(f"   T={T:3d} K  figure {r:.3f}   Eq.(12) {math.exp(-hw_fig/(KB*T)):.3f}   ratio {r/math.exp(-hw_fig/(KB*T)):.3f}")

def spectrum(S, hw, T, gamma, E):
    W = line_weights(S, hw, T)
    return sum(w * gamma ** 2 / ((E + p * hw) ** 2 + gamma ** 2) for p, w in W.items() if w > 1e-14)
    # E = photon energy relative to E0; line p sits at E = -p*hw (anti-Stokes p<0 at E>0)

def as_peak(S, hw, T, gamma):
    E = np.linspace(0.5, 25, 4901)
    A = spectrum(S, hw, T, gamma, E)
    i = [k for k in range(1, len(E) - 1) if A[k] > A[k - 1] and A[k] >= A[k + 1]]
    Az = spectrum(S, hw, T, gamma, np.array([0.0]))[0]
    if not i:
        return None, A[np.argmin(abs(E - hw))] / Az
    k = i[0]
    return (E[k], A[k] / Az, (A[k] - A[:k].min()) / Az), None

S0 = (1.93 - tail) / 15.16  # Stokes/ZPL height ratio of Fig. 5(a) at T = 0 K
print(f"C3. onset of a separate anti-Stokes maximum, single mode hw={hw_fig}, Lorentz FWHM 5 meV (gamma=2.5 in Eq.12)")
print(f"    S from Fig.5(a) T=0 K Stokes/ZPL heights = {S0:.3f}; also S = 0.08 and 0.16 as bracket")
for S in (0.08, S0, 0.16):
    on = None
    for T in range(60, 301, 2):
        pk, _ = as_peak(S, hw_fig, T, 2.5)
        if pk is not None:
            on = T; break
    print(f"   S={S:.3f}: first T (2 K grid) with a separate anti-Stokes maximum = {on} K")
for T in (70, 140, 300):
    pk, h14 = as_peak(S0, hw_fig, T, 2.5)
    if pk:
        print(f"   S={S0:.3f}, T={T} K: max at +{pk[0]:.2f} meV, height/ZPL {pk[1]:.3f}, contrast {pk[2]:.4f}")
    else:
        print(f"   S={S0:.3f}, T={T} K: no separate maximum, height/ZPL at +hw {h14:.3f}")
print("    Fig.5(b) vector curves (fig5_vec.py): 70 K none (0.045); 140 K max +13.68, 0.084, contrast 0.013;"
      " 300 K max +13.92, 0.148, contrast 0.055")

print("C4. CdSe peak A (hw = 4.5 meV): W(-1)/W(+1) = exp(-hw/kT)")
for T in (8, 20, 30):
    print(f"   T={T:2d} K  {math.exp(-4.5/(KB*T)):.4f}")

# ---------------- D. Lamb free-sphere scaling for the Si coherent acoustic mode
# Si elastic constants (assumed, standard room-temperature values): C11, C12, C44 in GPa; rho kg/m^3
C11, C12, C44, rho = 165.7, 63.9, 79.6, 2329.0
K = (C11 + 2 * C12) / 3
GV = (C11 - C12 + 3 * C44) / 5
GR = 5 * (C11 - C12) * C44 / (4 * C44 + 3 * (C11 - C12))
G = (GV + GR) / 2
vL = math.sqrt((K + 4 * G / 3) * 1e9 / rho); vT = math.sqrt(G * 1e9 / rho)
# l=0 (breathing) mode of a free sphere: xi*cot(xi) = 1 - (xi^2/4)(vL/vT)^2, xi = omega R / vL
f0 = lambda x: x / math.tan(x) - 1 + (x * x / 4) * (vL / vT) ** 2
xi0 = brentq(f0, 0.5, 3.1)
print(f"D. Lamb l=0, Si Hill average: vL={vL:.0f} m/s vT={vT:.0f} m/s xi={xi0:.4f}  (hbar*w*R = {HBAR*xi0*vL*1e10:.1f} meV*A)")
R_fig = np.array([8.6, 9.6, 11.9, 14.9])           # Fig. 3 labels
N_si = np.array([87, 147, 281, 465])
a_si = 5.431
R_eq = (3 * N_si / (4 * math.pi * 8 / a_si ** 3)) ** (1 / 3)  # equal-volume radius of N Si atoms
w_text = np.array([19.2, 15.0, 14.6, 14.0])        # p.5 text
w_fig = np.array([19.20, 15.12, 14.16, 13.91])     # Fig. 3 vector-curve maxima (fig3_vec.py)
if INJECT:
    w_text = 165.0 / R_fig; w_fig = 165.0 / R_fig
    print("   [INJECTED: ideal 1/R data, positive control]")
for lab, R in (("R(Fig.3)", R_fig), ("R_eq", R_eq)):
    for wl, w in (("text", w_text), ("figure", w_fig)):
        wR = w * R
        def res(p): return p[0] / (R + p[1]) - w
        fit = least_squares(res, [w[0] * R[0], 0.0], bounds=([0, -min(R) + 0.5], [1e4, 20]))
        alpha = -np.polyfit(np.log(R), np.log(w), 1)[0]
        print(f"   {lab:8s} {wl:6s} wR = {np.array2string(wR, precision=1)} meV*A, spread {(wR.max()/wR.min()-1)*100:5.1f}%;"
              f" best A/(R+d): d={fit.x[1]:6.2f} A, max |resid| {abs(fit.fun).max():.2f} meV; power-law exponent {alpha:.2f}")
    print(f"   {lab:8s} Lamb l=0 prediction: {np.array2string(HBAR*xi0*vL*1e10/R, precision=1)} meV")
print("   R_eq =", np.array2string(R_eq, precision=2), "A")
print("   local exponents d ln w / d ln R (text values, Fig.3 R):",
      np.array2string(-np.diff(np.log(w_text)) / np.diff(np.log(R_fig)), precision=2))
w_cd = np.array([18.7, 12.9, 9.2]); R_cd = np.array([7.8, 9.6, 11.6])
print("   CdSe (data only, no Lamb claim in this paper): wR =", np.array2string(w_cd * R_cd, precision=1),
      " exponent", round(-np.polyfit(np.log(R_cd), np.log(w_cd), 1)[0], 2))
