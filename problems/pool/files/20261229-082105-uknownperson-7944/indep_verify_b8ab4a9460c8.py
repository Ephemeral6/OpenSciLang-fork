import cmath
import math
import time
from fractions import Fraction as F
import numpy as np
from scipy.integrate import solve_ivp
import sympy as sp


def wrapped_cauchy(N, R):
    r = (1.0 - R) / (1.0 + R)
    return np.array([2.0 * math.atan(r * math.tan(math.pi * (j + 0.5) / N - math.pi / 2.0)) for j in range(N)])


def main():
    t0 = time.perf_counter()
    print("=== [A & H] Exact Fraction frequency/period cases ===")
    def omega_f(w0, eps, R):
        return w0 + eps * (1 + R * R) / 2

    cases = [
        (F(1), F(0), F(1, 2)),
        (F(1), F(1, 10), F(1, 2)),
        (F(1), F(1, 10), F(0)),
        (F(1), F(1, 10), F(1)),
        (F(1), F(1, 100), F(1, 2)),
        (F(-1, 16), F(1, 10), F(1, 2)),
        (F(0), F(1, 10), F(1, 2)),
        (F(-1), F(1, 10), F(1, 2)),
        (F(-1, 10), F(1), F(1, 2)),
    ]
    for w0, eps, R in cases:
        W = omega_f(w0, eps, R)
        rat = (w0 / W) if W != 0 else None
        print(f"  w0={str(w0):>5s} eps={str(eps):>5s} R={str(R):>3s} -> Omega={str(W):>7s}  signed T/T0={rat}")
    assert omega_f(F(1), F(1, 10), F(1, 2)) == F(17, 16)
    assert omega_f(F(-1, 16), F(1, 10), F(1, 2)) == 0

    print("\n=== [B] SymPy exact proof: eq.(13)/(15)/(16) & literal middle-term mismatch ===")
    x, y, eps_s, w0_s, g_s = sp.symbols("x y eps w0 gamma", real=True)
    Z_s = x + sp.I * y
    H_s = eps_s * Z_s
    G_s = sp.I * H_s
    oa_gen = (sp.I * w0_s - g_s) * Z_s + sp.Rational(1, 2) * (G_s - sp.conjugate(G_s) * Z_s**2)
    final16 = -g_s * Z_s + sp.I * Z_s * (w0_s + eps_s / 2 * (1 + x**2 + y**2))
    diff_oa = sp.simplify(sp.expand(oa_gen - final16))
    assert diff_oa == 0
    print(f"  OA(G=iH) - final eq.(16) = {diff_oa}")
    lit_mid = (sp.I * w0_s - g_s) * Z_s + eps_s / 2 * (H_s - sp.conjugate(H_s) * Z_s**2)
    at_half = sp.simplify((lit_mid - (sp.I * w0_s - g_s) * Z_s).subs({x: sp.Rational(1, 2), y: 0, eps_s: sp.Rational(1, 10)}))
    rhs_half = sp.simplify((final16 - (sp.I * w0_s - g_s) * Z_s).subs({x: sp.Rational(1, 2), y: 0, eps_s: sp.Rational(1, 10)}))
    print(f"  At Z=1/2, eps=1/10: literal_mid={at_half} vs final={rhs_half}")
    assert at_half == sp.Rational(3, 1600) and rhs_half == sp.I / 32
    # Check eq.(13) == Im(i*eps*Z*e^{-ix_k}) for random points
    rng = np.random.default_rng(123)
    worst13 = 0.0
    mism_mid = 0.0
    for _ in range(500):
        N_r = int(rng.integers(2, 8))
        xs = rng.uniform(0, 2 * math.pi, N_r)
        ep = float(rng.uniform(-2, 2))
        Zr = np.mean(np.exp(1j * xs))
        k = int(rng.integers(N_r))
        lhs = ep * np.mean(np.cos(xs - xs[k]))
        rhs = (1j * ep * Zr * np.exp(-1j * xs[k])).imag
        worst13 = max(worst13, abs(lhs - rhs))
        z_rand = complex(rng.uniform(0, 1) * np.exp(1j * rng.uniform(0, 2 * math.pi)))
        l_m = ep / 2 * (ep * z_rand - ep * z_rand.conjugate() * z_rand**2)
        f_m = 1j * z_rand * ep / 2 * (1 + abs(z_rand) ** 2)
        mism_mid = max(mism_mid, abs(l_m - f_m))
    print(f"  Random check (500 pts): max|eq13-eq15|={worst13:.2e}  max|lit_mid-final|={mism_mid:.4f}")

    print("\n=== [C] Exact divergence formula (cos global vs symmetric sin diffusive) ===")
    # Analytic: for f_k = w_k + sum_j Im(Q_kj exp(i(x_j - x_k))),
    # df_k/dx_k = -sum_{j!=k} Re(Q_kj exp(i(x_j - x_k)))
    N_d = 5
    A = rng.uniform(0.1, 1.0, (N_d, N_d))
    A = 0.5 * (A + A.T)
    np.fill_diagonal(A, 0.0)
    xd = rng.uniform(0, 2 * math.pi, N_d)
    eps_d = 0.3
    Q_cos = 1j * eps_d / N_d * np.ones((N_d, N_d))
    div_cos = -sum(np.real(Q_cos[k, j] * np.exp(1j * (xd[j] - xd[k]))) for k in range(N_d) for j in range(N_d) if j != k)
    Q_sin = eps_d / N_d * A
    div_sin = -sum(np.real(Q_sin[k, j] * np.exp(1j * (xd[j] - xd[k]))) for k in range(N_d) for j in range(N_d) if j != k)
    div_sin_inphase = -eps_d / N_d * float(np.sum(A))
    print(f"  global cos exact div = {div_cos:.2e} | sym diffusive sin div = {div_sin:.6f} | in-phase div = {div_sin_inphase:.6f} (< 0)")
    assert abs(div_cos) < 1e-15 and div_sin_inphase < 0

    print("\n=== [D] Independent DOP853 in co-rotating complex frame u_j = exp(i(x_j - w0*t)), N=200 ===")
    N = 200
    x0 = wrapped_cauchy(N, 0.5)
    u0 = np.exp(1j * x0)
    y0 = np.concatenate([u0.real, u0.imag])
    for eps in [0.0, 0.01, 0.1]:
        def rhs_u(t, y):
            u = y[:N] + 1j * y[N:]
            W = np.mean(u)
            du = 0.5j * eps * (W + np.conj(W) * u * u)
            return np.concatenate([du.real, du.imag])

        ts = np.linspace(0.0, 20.0, 201)
        sol = solve_ivp(rhs_u, (0.0, 20.0), y0, method="DOP853", t_eval=ts, rtol=1e-10, atol=1e-12)
        assert sol.success
        U = sol.y[:N, :] + 1j * sol.y[N:, :]
        W_t = np.mean(U, axis=0)
        R_t = np.abs(W_t)
        ph = np.unwrap(np.angle(W_t))
        dOmega = (ph[-1] - ph[0]) / 20.0
        Omega_num = 1.0 + dOmega
        Omega_th = 1.0 + eps * (1.0 + 0.25) / 2.0
        assert abs(Omega_num - Omega_th) < 1e-9
        print(f"  eps={eps:<4g}: |Z| in [{R_t.min():.10f}, {R_t.max():.10f}]  Omega_num={Omega_num:.12f}  Omega_OA={Omega_th:.12f}  T/T0={1/Omega_num:.12f}")

    print("\n=== [E] Cauchy frequencies (gamma=0.05) 100x20 grid DOP853 (lightweight <5s) ===")
    NW, NP, gam = 100, 20, 0.05
    wq = 1.0 + gam * np.tan(math.pi * (np.arange(NW) + 0.5) / NW - math.pi / 2.0)
    pq = wrapped_cauchy(NP, 0.5)
    om_g = np.repeat(wq, NP)
    xg = np.tile(pq, NW)
    R0g = abs(np.mean(np.exp(1j * xg)))

    def rhs_g(t, x):
        Z = np.mean(np.exp(1j * x))
        return om_g + 0.1 * np.real(Z * np.exp(-1j * x))

    sol_g = solve_ivp(rhs_g, (0.0, 10.0), xg, method="RK45", t_eval=[2, 4, 6, 8, 10], rtol=1e-7, atol=1e-9)
    assert sol_g.success
    for i, t_v in enumerate([2, 4, 6, 8, 10]):
        Rv = abs(np.mean(np.exp(1j * sol_g.y[:, i])))
        Rth = R0g * math.exp(-gam * t_v)
        print(f"  t={t_v:2d}: |Z|={Rv:.6f}  R0*exp(-gamma t)={Rth:.6f}  diff={Rv-Rth:+.6f}")

    print("\n=== [F] Two-oscillator Kuramoto-Daido (F=sin+0.7cos) DOP853 ===")
    def rhs2(t, v):
        d = v[0] - v[1]
        fv = math.sin(d) + 0.7 * math.cos(d)
        return [1.3 - fv, 1.0 - fv]
    sol2 = solve_ivp(rhs2, (0.0, 50.0), [0.4, 0.0], method="DOP853", rtol=1e-12, atol=1e-14)
    dpsi = (sol2.y[0, -1] - sol2.y[1, -1]) - 0.4
    print(f"  psi(50)-psi(0) = {dpsi:.14f}  expected = 15.0  err = {abs(dpsi-15.0):.2e}")
    assert abs(dpsi - 15.0) < 1e-11

    print("\n=== [G] Integer bit-width bounds (exact) ===")
    def num_f(w0n, en, rn, rd):
        return 2 * w0n * rd * rd + en * (rd * rd + rn * rn)
    def den_f(d, rd):
        return 2 * d * rd * rd
    i64_max, i64_min = 2**63 - 1, -(2**63)
    old_hi = num_f(2**31 - 1, 2**31 - 1, 65535, 65535)
    old_lo = num_f(-(2**31), -(2**31), 65535, 65535)
    corners = [num_f(w, e, rn, rd) for w in (-(2**15), 2**15 - 1) for e in (-(2**15), 2**15 - 1) for rn in (0, 255) for rd in (1, 255) if rn <= rd]
    hi, lo = max(corners), min(corners)
    md = den_f(255, 255)
    print(f"  old i32/u16: hi={old_hi} (>i64:{old_hi>i64_max}), lo={old_lo} (<i64:{old_lo<i64_min})")
    print(f"  new i16/u8 : [{lo}, {hi}] (within +-2^33: {-2**33<=lo and hi<=2**33}), max_den={md} (<2^32:{md<2**32})")
    print(f"  new cross-products: max|w0n*den|={2**15*md}, max|d*num|={255*max(hi,-lo)} (<i64:{255*max(hi,-lo)<i64_max})")
    assert (old_hi > i64_max) and (old_lo < i64_min) and (-2**33 <= lo) and (hi <= 2**33) and (255 * max(hi, -lo) < i64_max)

    print(f"\nElapsed: {time.perf_counter() - t0:.2f} s")


if __name__ == "__main__":
    main()
