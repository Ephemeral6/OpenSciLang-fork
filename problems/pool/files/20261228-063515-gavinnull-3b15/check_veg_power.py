"""Independent check of the Morison vegetation term in Zou, Zhu, Zhao, Water 2019, 11, 2561, Eq. (4).

Inputs: Table 2 of the paper (Wu et al. experiment): a = 3.2 mm, N = 3182 stems/m^2, C_D = 1.7,
C_m = 1 (Section 2.1), rho = 1000 kg/m^3.  Wave cases from Table 2.
Parts:
 1. force-density and power-density prefactors in SI units;
 2. phase average of drag power and inertia power for u = U cos(wt) (closed form vs quadrature);
 3. negative controls: unit errors and double counting of N;
 4. identifiability toy: linear-theory energy-flux balance over a constant-depth emergent patch
    (Dalrymple et al. 1984 dissipation); a run with an extra unknown linear damping kappa and a
    re-fitted C_D reproduces the wave-height decay of the pure-drag run.
 5. recomputation of further numbers stated in the record under review (second harmonic, water-column
    inertia work, time-scheme energy factors, double counting).
The depth h = 0.18 m and patch width 3.7 m in part 4 are illustrative, not the paper's sloping geometry.
Uses numpy, scipy and sympy.
"""
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq, minimize_scalar

rho, g = 1000.0, 9.81
a, N, CD, Cm = 3.2e-3, 3182.0, 1.7, 1.0

print("== 1. prefactors (SI) ==")
lam = N * a                      # frontal area per unit volume, 1/m
phi = N * np.pi * a**2 / 4       # solid volume fraction, -
Kd = 0.5 * rho * CD * N * a      # F_drag = Kd u|u|,   kg/m^4
Ki = rho * (Cm + 1) * phi        # F_in = Ki du/dt,    kg/m^3
print(f"N*a = {lam:.4f} 1/m ; solid fraction N*pi*a^2/4 = {phi:.5f}")
print(f"drag prefactor 0.5*rho*CD*N*a = {Kd:.2f} kg/m^4")
print(f"inertia prefactor rho*(Cm+1)*N*pi*a^2/4 = {Ki:.3f} kg/m^3")

print("== 2. phase-averaged power for u = U cos(wt) ==")
for U in (0.05, 0.10, 0.20):
    T = 1.8
    w = 2 * np.pi / T
    u = lambda t: U * np.cos(w * t)
    dudt = lambda t: -U * w * np.sin(w * t)
    Pd_num = quad(lambda t: Kd * u(t) * abs(u(t)) * u(t), 0, T, limit=200)[0] / T
    Pi_num = quad(lambda t: Ki * dudt(t) * u(t), 0, T, limit=200)[0] / T
    Pd_ana = Kd * 4 / (3 * np.pi) * U**3
    Fmax = Kd * U**2
    print(f"U={U:.2f} m/s: |F_drag|max={Fmax:.3f} N/m^3, <P_drag> quad={Pd_num:.6f} "
          f"closed={Pd_ana:.6f} W/m^3 (rel diff {abs(Pd_num-Pd_ana)/Pd_ana:.1e}), <P_in>={Pi_num:.1e} W/m^3")

print("== 3. negative controls (factor relative to correct <P_drag>) ==")
print(f"a entered in mm instead of m          : x{(a*1e3)/a:.0f}")
print(f"N entered per cm^2 (0.3182) instead of per m^2: x{0.3182/N:.1e}")
print(f"N counted twice (lambda=N*a then *N)   : x{N:.0f}")
print(f"radius used instead of diameter        : x{0.5:.1f}")

print("== 4. identifiability toy (linear theory, constant depth) ==")
h, width = 0.18, 3.7


def kh_of(T):
    s = (2 * np.pi / T) ** 2 * h / g
    return brentq(lambda x: x * np.tanh(x) - s, 1e-6, 50)


def rhs_factory(T, cd, kappa):
    kh = kh_of(T); k = kh / h; sig = 2 * np.pi / T
    n = 0.5 * (1 + 2 * kh / np.sinh(2 * kh)); cg = n * sig / k
    sh, ch = np.sinh(kh), np.cosh(kh)
    def rhs(x, y):
        H = y[0]
        eps_v = (2 / (3 * np.pi)) * rho * cd * a * N * (g * k / (2 * sig))**3 \
            * (sh**3 + 3 * sh) / (3 * k * ch**3) * H**3          # Dalrymple et al. (1984)
        E = rho * g * H**2 / 8
        eps_n = 2 * kappa * E * cg                                  # amplitude decay exp(-kappa x)
        return [-(eps_v + eps_n) / (rho * g * H / 4 * cg)]          # d(E cg)/dx = -eps
    return rhs, k, kh


xs = np.linspace(0, width, 75)
for case, H0, T in ((2, 0.0533, 1.8), (4, 0.0782, 2.4)):
    rhs, k, kh = rhs_factory(T, CD, 0.0)
    ref = solve_ivp(rhs, (0, width), [H0], t_eval=xs, rtol=1e-10, atol=1e-12).y[0]
    sh = np.sinh(kh)
    at = (4 / (9 * np.pi)) * CD * a * N * H0 * k * (sh**3 + 3 * sh) / ((np.sinh(2 * kh) + 2 * kh) * sh)
    ana = H0 / (1 + at * xs)
    print(f"case {case}: kh={kh:.3f}, H(end)/H0={ref[-1]/H0:.4f}, max|ODE-closed form|/H0={np.max(abs(ref-ana))/H0:.1e}")
    for share in (0.1, 0.3):
        # choose kappa so that pure linear damping alone would give `share` of the drag-only height loss
        kappa = -np.log(1 - share * (1 - ref[-1] / H0)) / width
        def mis(cd):
            r2, _, _ = rhs_factory(T, cd, kappa)
            y = solve_ivp(r2, (0, width), [H0], t_eval=xs, rtol=1e-10, atol=1e-12).y[0]
            return np.max(abs(y - ref))
        best = minimize_scalar(mis, bounds=(0.1, CD), method="bounded", options={"xatol": 1e-6})
        print(f"   extra damping kappa={kappa:.4f} 1/m with C_D={best.x:.3f}: max|dH|={best.fun*1e3:.3f} mm "
              f"({best.fun/H0*100:.2f}% of H0)")

print("== 5. recomputation of further numbers stated in the record under review ==")
import sympy as sp
T = 1.2; w = 2 * np.pi / T; U1, U2 = 0.10, 0.03
u2 = lambda t: U1 * np.cos(w * t) + U2 * np.cos(2 * w * t)
du2 = lambda t: -U1 * w * np.sin(w * t) - 2 * U2 * w * np.sin(2 * w * t)
brk = np.linspace(0, T, 50)[1:-1]
print(f"u=0.10cos+0.03cos2, T=1.2 s: <P_drag>={quad(lambda t: Kd*u2(t)*abs(u2(t))*u2(t), 0, T, limit=400, points=brk)[0]/T:.6f} W/m^3, "
      f"<P_in>={quad(lambda t: Ki*du2(t)*u2(t), 0, T, limit=400)[0]/T:.1e} W/m^3")
t, W, A, B, C, hh, th = sp.symbols("t omega A U1 U2 h theta", positive=True)
us = B * sp.cos(W * t) + C * sp.cos(2 * W * t)
col = sp.simplify(sp.integrate(sp.expand_trig((hh + A * sp.cos(W * t - th)) * us * sp.diff(us, t)),
                               (t, 0, 2 * sp.pi / W)) * W / (2 * sp.pi))
print("column <(h+eta) u du/dt> =", sp.factor(col),
      f"; with A=0.04 m, theta=pi/2, times inertia prefactor: {float(col.subs({A: 0.04, B: U1, C: U2, W: w, th: sp.pi/2, hh: 0.4}))*Ki:.6e} W/m^2")
n = 100; z = 1j * 2 * np.pi / n
gb = max(np.roots([3 - 2 * z, -4, 1]), key=abs)   # BDF2 principal root for y' = i w y
print(f"linear oscillator, {n} steps/period, energy factor per period: implicit Euler {abs(1/(1-z))**(2*n):.8f}, "
      f"BDF2 {abs(gb)**(2*n):.8f}, Crank-Nicolson {abs((1+z/2)/(1-z/2))**(2*n):.12f}")
print(f"N counted twice: {N*Kd*4/(3*np.pi)*0.1**3:.3f} W/m^3 ; solid fraction with a=3.2 m: {N*np.pi*3.2**2/4:.1f}")
