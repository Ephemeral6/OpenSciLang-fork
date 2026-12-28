"""Independent check: re-fitting K_I from one fixed Eq.(3) displacement field
with a different Young's modulus at fixed Poisson ratio.
Source: Haddadi & Tabarraei, C 2025, 11(3), 40, Eq. (3) (plane stress,
kappa = (3 - nu)/(1 + nu)); E, nu from Sec. 2.1; K values from Sec. 3.
"""
import numpy as np

def field(K1, K2, E, nu, r, th):
    kap = (3 - nu) / (1 + nu)
    pre = (1 + nu) / E * np.sqrt(r / (2 * np.pi))
    ux = pre * (K1 * np.cos(th / 2) * (kap - 1 + 2 * np.sin(th / 2) ** 2)
                + K2 * np.sin(th / 2) * (kap + 1 + 2 * np.cos(th / 2) ** 2))
    uy = pre * (K1 * np.sin(th / 2) * (kap + 1 - 2 * np.cos(th / 2) ** 2)
                - K2 * np.cos(th / 2) * (kap - 1 - 2 * np.sin(th / 2) ** 2))
    return ux, uy

def fit_K(ux, uy, E, nu, r, th):
    # least squares for (K_I, K_II) given assumed E, nu
    a1x, a1y = field(1.0, 0.0, E, nu, r, th)
    a2x, a2y = field(0.0, 1.0, E, nu, r, th)
    A = np.column_stack([np.r_[a1x, a1y], np.r_[a2x, a2y]])
    b = np.r_[ux, uy]
    return np.linalg.lstsq(A, b, rcond=None)[0]

# boundary ring r = 65 Angstrom (SI units: Pa, m, Pa*sqrt(m))
r = 65e-10 * np.ones(360)
th = np.linspace(-np.pi, np.pi, 361)[:-1] + 1e-9
MPa = 1e6
K_even, K_odd = 9.0 * MPa, 11.9 * MPa          # Sec. 3, 300 K, phi = 0
E = {"even_x": 657e9, "even_y": 919e9, "odd": 860e9}   # Sec. 2.1
nu = {"even_x": 0.035, "even_y": 0.061, "odd": 0.072}  # Sec. 2.1

print("reported ratio 11.9/9 =", round(K_odd / K_even, 6))

# 1) linearity: same field, refit with E' at fixed nu -> K' = K * E'/E
ux, uy = field(K_even, 0.0, E["even_x"], nu["even_x"], r, th)
for key in ("even_x", "even_y", "odd"):
    k1, k2 = fit_K(ux, uy, E[key], nu["even_x"], r, th)
    print(f"2-even field (E=657,nu=0.035) refit E={E[key]/1e9:.0f} GPa:"
          f" K_I={k1/MPa:.6f} MPa*m^0.5, K_II={k2/MPa:.2e},"
          f" K/K0={k1/K_even:.6f}, E'/E={E[key]/E['even_x']:.6f}")

# 2) ratio under different modulus assignments (nu fixed per structure)
print("\nscenarios: original calibration -> recalibration, ratio K_odd/K_even")
cases = [
    ("even 657 / odd 860 -> both 860", E["even_x"], E["odd"], E["odd"], E["odd"]),
    ("even 919 / odd 860 -> both 860", E["even_y"], E["odd"], E["odd"], E["odd"]),
    ("even 657 / odd 860 -> even 919 / odd 860", E["even_x"], E["odd"], E["even_y"], E["odd"]),
    ("even 919 / odd 860 -> even 657 / odd 860", E["even_y"], E["odd"], E["even_x"], E["odd"]),
    ("common 860 -> common 657 (uniform rescale)", E["odd"], E["odd"], E["even_x"], E["even_x"]),
]
for name, Ee0, Eo0, Ee1, Eo1 in cases:
    uxe, uye = field(K_even, 0, Ee0, nu["even_x"], r, th)
    uxo, uyo = field(K_odd, 0, Eo0, nu["odd"], r, th)
    ke = fit_K(uxe, uye, Ee1, nu["even_x"], r, th)[0]
    ko = fit_K(uxo, uyo, Eo1, nu["odd"], r, th)[0]
    print(f"  {name}: K_even={ke/MPa:.4f}, K_odd={ko/MPa:.4f}, ratio={ko/ke:.6f}"
          f" (closed form {K_odd/K_even*(Eo1/Eo0)/(Ee1/Ee0):.6f})")

# 3) negative control: changing nu instead of E is not a pure rescale
k1, k2 = fit_K(ux, uy, E["even_x"], 0.30, r, th)
print(f"\ncontrol: same field refit with nu=0.30 (E fixed): K_I={k1/MPa:.6f},"
      f" K_II={k2/MPa:.3e}")
a1x, a1y = field(k1, k2, E["even_x"], 0.30, r, th)
res = np.sqrt(np.mean((np.r_[a1x, a1y] - np.r_[ux, uy]) ** 2)) / np.sqrt(np.mean(np.r_[ux, uy] ** 2))
print(f"control: relative rms residual with nu=0.30: {res:.4e} (nonzero => not a pure rescale)")

# 4) side arithmetic items
import sympy as sp
n = sp.symbols("nu")
print("\n(1+nu)*(kappa+1), plane stress, simplified:", sp.simplify((1 + n) * ((3 - n) / (1 + n) + 1)))
R = 65e-10
for lab, K, Ev, v in (("2-even K=9 E=657", 9e6, 657e9, 0.035),
                      ("2-even K=9 E=860", 9e6, 860e9, 0.035),
                      ("2-odd K=11.9 E=860", 11.9e6, 860e9, 0.072)):
    uyv = field(K, 0, Ev, v, np.array([R]), np.array([np.pi]))[1][0]
    print(f"{lab}: u_y(R=65 A, theta=pi) = {uyv*1e10:.4f} A, u_y/R = {uyv/R:.4f}, u_y/(2R) = {uyv/R/2:.4f}")
print("sqrt(100/65) =", round(np.sqrt(100 / 65), 4))
print("Fig.13a text: mode I drop 1-5.2/10 =", round(1 - 5.2 / 10, 4), "; mode II drop 1-9.5/11.5 =", round(1 - 9.5 / 11.5, 4))
for key in ("even_x", "even_y", "odd"):
    g = (K_odd ** 2 / E["odd"]) / (K_even ** 2 / E[key])
    print(f"G=K^2/E ratio odd/even with E_even={E[key]/1e9:.0f}: {g:.4f}")
