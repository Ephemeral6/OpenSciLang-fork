"""Independent verification of Zhao & Liu (2015) Photonics 2(2), 459-467
(DOI: 10.3390/photonics2020459) discrete Gauss-law / charge-current pairing
for OpenSciLang pool/legacy-5a0c37c5e919.

Pure standard library, single-threaded, exact Fraction arithmetic.
No author-supplied code is executed or imported.
"""

from fractions import Fraction as Fr
import math
import random


def rand_frac(rng: random.Random) -> Fr:
    return Fr(rng.randint(-9, 9), rng.randint(1, 7))


def test_3d_identities():
    print("== 1. 3D periodic Yee grid (4x4x4) exact rational identities ==", flush=True)
    M = 4
    rng = random.Random(20261229)
    # Node current j = (jx, jy, jz)
    jx = [[[rand_frac(rng) for _ in range(M)] for _ in range(M)] for _ in range(M)]
    jy = [[[rand_frac(rng) for _ in range(M)] for _ in range(M)] for _ in range(M)]
    jz = [[[rand_frac(rng) for _ in range(M)] for _ in range(M)] for _ in range(M)]

    # Edge average A(j) per Eqs. (12)-(14)
    Jx = [[[(jx[i][j][k] + jx[(i + 1) % M][j][k]) / 2 for k in range(M)] for j in range(M)] for i in range(M)]
    Jy = [[[(jy[i][j][k] + jy[i][(j + 1) % M][k]) / 2 for k in range(M)] for j in range(M)] for i in range(M)]
    Jz = [[[(jz[i][j][k] + jz[i][j][(k + 1) % M]) / 2 for k in range(M)] for j in range(M)] for i in range(M)]

    max_err_avg = Fr(0)
    for i in range(M):
        for j in range(M):
            for k in range(M):
                div_yee = (
                    (Jx[i][j][k] - Jx[i - 1][j][k])
                    + (Jy[i][j][k] - Jy[i][j - 1][k])
                    + (Jz[i][j][k] - Jz[i][j][k - 1])
                )
                div_c = (
                    (jx[(i + 1) % M][j][k] - jx[i - 1][j][k]) / 2
                    + (jy[i][(j + 1) % M][k] - jy[i][j - 1][k]) / 2
                    + (jz[i][j][(k + 1) % M] - jz[i][j][k - 1]) / 2
                )
                max_err_avg = max(max_err_avg, abs(div_yee - div_c))

    # Face H field and discrete D_yee(curl_h H) == 0
    Hx = [[[rand_frac(rng) for _ in range(M)] for _ in range(M)] for _ in range(M)]
    Hy = [[[rand_frac(rng) for _ in range(M)] for _ in range(M)] for _ in range(M)]
    Hz = [[[rand_frac(rng) for _ in range(M)] for _ in range(M)] for _ in range(M)]
    max_err_curl = Fr(0)
    for i in range(M):
        for j in range(M):
            for k in range(M):
                cx = (Hz[i][j][k] - Hz[i][j - 1][k]) - (Hy[i][j][k] - Hy[i][j][k - 1])
                cy = (Hx[i][j][k] - Hx[i][j][k - 1]) - (Hz[i][j][k] - Hz[i - 1][j][k])
                cz = (Hy[i][j][k] - Hy[i - 1][j][k]) - (Hx[i][j][k] - Hx[i][j - 1][k])
                cx_m = (Hz[i - 1][j][k] - Hz[i - 1][j - 1][k]) - (Hy[i - 1][j][k] - Hy[i - 1][j][k - 1])
                cy_m = (Hx[i][j - 1][k] - Hx[i][j - 1][k - 1]) - (Hz[i][j - 1][k] - Hz[i - 1][j - 1][k])
                cz_m = (Hy[i][j][k - 1] - Hy[i - 1][j][k - 1]) - (Hx[i][j][k - 1] - Hx[i][j - 1][k - 1])
                max_err_curl = max(max_err_curl, abs((cx - cx_m) + (cy - cy_m) + (cz - cz_m)))

    print(f"  3D max|D_yee(A(j)) - D_c(j)| = {max_err_avg}", flush=True)
    print(f"  3D max|D_yee(curl_h(H))|     = {max_err_curl}", flush=True)


def test_1d_counterexample():
    print("\n== 2. 1D periodic N=6 impulse and constant-current controls ==", flush=True)
    N = 6
    dt = Fr(1, 2)
    j_imp = [Fr(1)] + [Fr(0)] * (N - 1)
    Sj = [(j_imp[(i + 1) % N] + 2 * j_imp[i] + j_imp[i - 1]) / 4 for i in range(N)]
    dc_j = (j_imp[2] - j_imp[0]) / 2
    dc_Sj = (Sj[2] - Sj[0]) / 2
    dR = dt * (dc_Sj - dc_j)
    # Closed-form drift dt*(D_c(Sj) - D_c(j)) = (j_{i+2} - 2j_{i+1} + 2j_{i-1} - j_{i-2})/16
    drift_formula = (j_imp[(1 + 2) % N] - 2 * j_imp[(1 + 1) % N] + 2 * j_imp[0] - j_imp[(1 - 2) % N]) / 16
    print(f"  impulse i=1: D_c(j)={dc_j}, D_c(Sj)={dc_Sj}, single-step dR={dR}, formula={drift_formula}", flush=True)

    # Constant current -> zero drift
    j_const = [Fr(3, 5)] * N
    Sj_c = [(j_const[(i + 1) % N] + 2 * j_const[i] + j_const[i - 1]) / 4 for i in range(N)]
    max_const = max(abs((j_const[(i + 1) % N] - j_const[i - 1]) / 2 - (Sj_c[(i + 1) % N] - Sj_c[i - 1]) / 2) for i in range(N))
    print(f"  constant current max|D_c(j) - D_c(Sj)| = {max_const}", flush=True)


def test_2d_te_t1_t2_t3():
    print("\n== 3. 2D TE periodic 6x6 exact rational tests (T1, T2, T3) ==", flush=True)
    N = 6
    dt = Fr(1, 2)

    def div_w(Ex, Ey, ex, ey):
        return [
            [
                ex[i][j] * Ex[i][j] - ex[i - 1][j] * Ex[i - 1][j]
                + ey[i][j] * Ey[i][j] - ey[i][j - 1] * Ey[i][j - 1]
                for j in range(N)
            ]
            for i in range(N)
        ]

    def max_abs_diff(A, B):
        return max(abs(A[i][j] - B[i][j]) for i in range(N) for j in range(N))

    def advance_fields(Ex, Ey, Hz, ex, ey, Jx, Jy):
        for i in range(N):
            for j in range(N):
                Hz[i][j] -= dt * ((Ey[(i + 1) % N][j] - Ey[i][j]) - (Ex[i][(j + 1) % N] - Ex[i][j]))
        for i in range(N):
            for j in range(N):
                Ex[i][j] += (dt / ex[i][j]) * ((Hz[i][j] - Hz[i][j - 1]) - Jx[i][j])
                Ey[i][j] += (dt / ey[i][j]) * (-(Hz[i][j] - Hz[i - 1][j]) - Jy[i][j])

    # T1 & T2 share rng sequence (seed=20151) as specified in protocol
    rng = random.Random(20151)
    ones = [[Fr(1)] * N for _ in range(N)]
    Z = [[Fr(0)] * N for _ in range(N)]
    Ex = [[rand_frac(rng) for _ in range(N)] for _ in range(N)]
    Ey = [[rand_frac(rng) for _ in range(N)] for _ in range(N)]
    Hz = [[rand_frac(rng) for _ in range(N)] for _ in range(N)]
    d0 = div_w(Ex, Ey, ones, ones)
    for _ in range(40):
        advance_fields(Ex, Ey, Hz, ones, ones, Z, Z)
    print(f"  T1 (40 steps, vacuum): max|divE(0)|={max(abs(x) for r in d0 for x in r)}, max|divE(40)-divE(0)|={max_abs_diff(div_w(Ex, Ey, ones, ones), d0)}", flush=True)

    strips = [Fr(1), Fr(1), Fr(19, 5), Fr(9, 4), Fr(9, 4), Fr(1)]
    ex = [[strips[i] if strips[i] == strips[(i + 1) % N] else (strips[i] + strips[(i + 1) % N]) / 2 for _ in range(N)] for i in range(N)]
    ey = [[strips[i] for _ in range(N)] for i in range(N)]
    Ex2 = [[rand_frac(rng) for _ in range(N)] for _ in range(N)]
    Ey2 = [[rand_frac(rng) for _ in range(N)] for _ in range(N)]
    Hz2 = [[rand_frac(rng) for _ in range(N)] for _ in range(N)]
    dw0 = div_w(Ex2, Ey2, ex, ey)
    dp0 = div_w(Ex2, Ey2, ones, ones)
    for _ in range(40):
        advance_fields(Ex2, Ey2, Hz2, ex, ey, Z, Z)
    print(f"  T2 (40 steps, media):  max|div(epsE)(40)-div(epsE)(0)|={max_abs_diff(div_w(Ex2, Ey2, ex, ey), dw0)}, max|divE(40)-divE(0)|={float(max_abs_diff(div_w(Ex2, Ey2, ones, ones), dp0)):.6f}", flush=True)

    # T3: Variant A vs Variant B + closed-form accumulated drift check
    def run_t3(filtered: bool):
        r = random.Random(7)
        Ex3 = [[rand_frac(r) for _ in range(N)] for _ in range(N)]
        Ey3 = [[rand_frac(r) for _ in range(N)] for _ in range(N)]
        Hz3 = [[rand_frac(r) for _ in range(N)] for _ in range(N)]
        n3 = [[rand_frac(r) for _ in range(N)] for _ in range(N)]
        R0 = [[div_w(Ex3, Ey3, ones, ones)[i][j] - n3[i][j] for j in range(N)] for i in range(N)]
        worst = Fr(0)
        worst_step = 0
        cum_drift = [[Fr(0)] * N for _ in range(N)]
        for step in range(1, 31):
            jx = [[rand_frac(r) for _ in range(N)] for _ in range(N)]
            jy = [[rand_frac(r) for _ in range(N)] for _ in range(N)]
            Jx = [[(jx[i][j] + jx[(i + 1) % N][j]) / 2 for j in range(N)] for i in range(N)]
            Jy = [[(jy[i][j] + jy[i][(j + 1) % N]) / 2 for j in range(N)] for i in range(N)]
            advance_fields(Ex3, Ey3, Hz3, ones, ones, Jx, Jy)
            if filtered:
                fx = [[(Jx[i][j] + Jx[i - 1][j]) / 2 for j in range(N)] for i in range(N)]
                fy = [[(Jy[i][j] + Jy[i][j - 1]) / 2 for j in range(N)] for i in range(N)]
                # Check closed-form drift operator
                for i in range(N):
                    for j in range(N):
                        dx_dr = (jx[(i + 2) % N][j] - 2 * jx[(i + 1) % N][j] + 2 * jx[i - 1][j] - jx[i - 2][j]) / 16
                        dy_dr = (jy[i][(j + 2) % N] - 2 * jy[i][(j + 1) % N] + 2 * jy[i][j - 1] - jy[i][j - 2]) / 16
                        cum_drift[i][j] += dx_dr + dy_dr
            else:
                fx, fy = jx, jy
            for i in range(N):
                for j in range(N):
                    n3[i][j] -= dt * ((fx[(i + 1) % N][j] - fx[i - 1][j]) / 2 + (fy[i][(j + 1) % N] - fy[i][j - 1]) / 2)
            R = [[div_w(Ex3, Ey3, ones, ones)[i][j] - n3[i][j] for j in range(N)] for i in range(N)]
            dev = max_abs_diff(R, R0)
            if filtered:
                # Verify R - R0 == +cum_drift identically
                assert all(R[i][j] - R0[i][j] == cum_drift[i][j] for i in range(N) for j in range(N))
            if dev > worst:
                worst = dev
                worst_step = step
        return worst, worst_step

    wA, sA = run_t3(False)
    wB, sB = run_t3(True)
    print(f"  T3 variant A (same-source): max|R-R0| = {wA}", flush=True)
    print(f"  T3 variant B (filtered):    max|R-R0| = {wB} ({float(wB):.12f}) at step {sB} (matches closed-form drift operator)", flush=True)


def test_t4_t5():
    print("\n== 4. CFL (T4) and Thomas-Fermi parameters (T5) ==", flush=True)
    c = 299792458.0
    dx = 2.5e-9
    dt = 4.167e-18
    S = c * dt / dx
    S_bad = c * 5.0e-18 / dx
    lim = 1.0 / math.sqrt(3.0)
    print(f"  T4: c*dt/dx = {S:.13f} <= 1/sqrt(3) = {lim:.13f} -> {S <= lim}; dt=5e-18 gives {S_bad:.6f} -> {S_bad <= lim}; ppw = {1500/2.5:.1f}", flush=True)

    hbar = 1.054571817e-34
    me = 9.1093837015e-31
    e = 1.602176634e-19
    eps0 = 8.8541878128e-12
    zeta = (3.0 * math.pi ** 2) ** (2.0 / 3.0) * hbar ** 2 / (5.0 * me)
    wp = 1.367e16
    ne = wp ** 2 * eps0 * me / e ** 2
    p = zeta * ne ** (5.0 / 3.0)
    lhs = e * p / me
    rhs = zeta * (e ** (-2.0 / 3.0)) * ((e * ne) ** (5.0 / 3.0)) / me
    print(f"  T5: zeta = {zeta:.15e} J m^2, n_e = {ne:.15e} m^-3, p = {p:.10e} Pa", flush=True)
    print(f"      |q_e*p/m_e| = {lhs:.15e}, rhs = {rhs:.15e}, rel_diff = {abs(lhs-rhs)/rhs:.3e}", flush=True)


def main():
    test_3d_identities()
    test_1d_counterexample()
    test_2d_te_t1_t2_t3()
    test_t4_t5()


if __name__ == "__main__":
    main()
