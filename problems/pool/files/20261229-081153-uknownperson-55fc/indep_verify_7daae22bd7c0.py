import math
import time
from fractions import Fraction as F
import numpy as np
import sympy as sp


def sym_pde_checks():
    print("=== PART 1: SymPy PDE verification of exact solutions ===")
    t, r = sp.symbols("t r", positive=True)
    # 2D radial Barenblatt with lambda(u) = u: u = 2/sqrt(t+1) - r^2/(8(t+1))
    s = t + 1
    ub = 2 / sp.sqrt(s) - r**2 / (8 * s)
    res_b = sp.simplify(sp.diff(ub, t) - (ub / r) * sp.diff(ub, r) - sp.diff(ub, r) ** 2 - ub * sp.diff(ub, r, 2))
    assert res_b == 0
    assert sp.simplify(sp.diff(ub, r).subs(r, 0)) == 0
    print(f"  Barenblatt PDE residual = {res_b}, du/dr(r=0) = 0")

    # Steady nonlinear solution with lambda(u) = u: u = sqrt(1 + ln r)
    us = sp.sqrt(1 + sp.log(r))
    res_s = sp.simplify((us / r) * sp.diff(us, r) + sp.diff(us, r) ** 2 + us * sp.diff(us, r, 2))
    assert res_s == 0
    print(f"  Steady u=sqrt(1+ln r) PDE residual = {res_s}")


def u_bar(t, r):
    s = t + 1.0
    return 2.0 / math.sqrt(s) - (r * r) / (8.0 * s)


def dense_solve_frac(A, b):
    # Independent Gaussian elimination with exact Fractions (distinct from Thomas algorithm)
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        assert M[piv][col] != 0
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        for j in range(col, n + 1):
            M[col][j] /= pv
        for r in range(n):
            if r != col and M[r][col] != 0:
                fac = M[r][col]
                for j in range(col, n + 1):
                    M[r][j] -= fac * M[col][j]
    return [M[i][n] for i in range(n)]


def run_barenblatt(N, M, mode):
    dr = 1.0 / N
    dt = 0.5 / M
    q = dt / (dr * dr)
    rs = np.linspace(0.0, 1.0, N + 1)
    u = np.array([u_bar(0.0, float(r)) for r in rs])
    for step in range(M):
        uR = u_bar((step + 1) * dt, 1.0)
        if mode == "alt":
            A = np.zeros((N + 1, N + 1))
            b = np.zeros(N + 1)
            A[0, 0], A[0, 1] = 1.0 + 2.0 * u[0] * q, -2.0 * u[0] * q
            b[0] = u[0] + 2.0 * u[0] * q * (u[1] - u[0])
            for j in range(1, N):
                A[j, j - 1], A[j, j], A[j, j + 1] = -0.5 * u[j] * q, 1.0 + u[j] * q, -0.5 * u[j] * q
                df = u[j + 1] - u[j - 1]
                b[j] = u[j] + (u[j] / (2.0 * j)) * q * df + 0.25 * q * df * df + 0.5 * u[j] * q * (u[j + 1] - 2.0 * u[j] + u[j - 1])
            A[N, N], b[N] = 1.0, uR
            u = np.linalg.solve(A, b)
        else:
            c0 = 1.0 if mode == "std_eq30" else 2.0
            mid = (mode == "cn2")
            x = u.copy()
            x[N] = uR
            for _ in range(30):
                f = np.zeros(N + 1)
                J = np.zeros((N + 1, N + 1))
                l0 = 0.5 * (x[0] + u[0]) if mid else u[0]
                dl0 = 0.5 if mid else 0.0
                f[0] = u[0] - x[0] + c0 * l0 * q * (x[1] + u[1] - x[0] - u[0])
                J[0, 0] = -1.0 - c0 * l0 * q + c0 * dl0 * q * (x[1] + u[1] - x[0] - u[0])
                J[0, 1] = c0 * l0 * q
                for j in range(1, N):
                    lj = 0.5 * (x[j] + u[j]) if mid else u[j]
                    dlj = 0.5 if mid else 0.0
                    sv = x[j + 1] - x[j - 1] + u[j + 1] - u[j - 1]
                    lap = x[j + 1] - 2.0 * x[j] + x[j - 1] + u[j + 1] - 2.0 * u[j] + u[j - 1]
                    f[j] = u[j] - x[j] + (lj / (4.0 * j)) * q * sv + 0.0625 * q * sv * sv + 0.5 * lj * q * lap
                    J[j, j - 1] = -(lj / (4.0 * j)) * q - 0.125 * q * sv + 0.5 * lj * q
                    J[j, j] = -1.0 - lj * q + dlj * q * (sv / (4.0 * j) + 0.5 * lap)
                    J[j, j + 1] = (lj / (4.0 * j)) * q + 0.125 * q * sv + 0.5 * lj * q
                f[N], J[N, N] = x[N] - uR, 1.0
                h = np.linalg.solve(J, f)
                x -= h
                if np.linalg.norm(h) < 1e-14:
                    break
            u = x
    errs = np.abs(u - np.array([u_bar(0.5, float(r)) for r in rs]))
    return float(np.max(errs)), float(errs[0])


def part_2_orders_and_r0():
    print("\n=== PART 2: Temporal order (Barenblatt N=20), r=0 Eq.(30) & spatial order ===")
    prev = {}
    for M in [20, 40, 80, 160, 320]:
        ea, _ = run_barenblatt(20, M, "alt")
        es, _ = run_barenblatt(20, M, "std_fix")
        _, er0 = run_barenblatt(20, M, "std_eq30")
        ec, _ = run_barenblatt(20, M, "cn2")
        pa = math.log2(prev["a"] / ea) if prev else float("nan")
        ps = math.log2(prev["s"] / es) if prev else float("nan")
        pc = math.log2(prev["c"] / ec) if prev else float("nan")
        print(f"  M={M:4d}: alt={ea:.3e} (p={pa:.3f}) | std_fix={es:.3e} (p={ps:.3f}) | CN2={ec:.3e} (p={pc:.3f}) | eq30_r0={er0:.4e}")
        prev = {"a": ea, "s": es, "c": ec}
    for M in [1280, 5120]:
        _, er0 = run_barenblatt(20, M, "std_eq30")
        print(f"  Eq.(30) r=0 floor check M={M}: {er0:.4e}")

    # Spatial order on exact steady state u = sqrt(1 + ln r) on [1, 2]
    prev_sp = None
    for N in [10, 20, 40, 80]:
        dr = 1.0 / N
        dt = 1e-3
        q = dt / (dr * dr)
        rs = np.linspace(1.0, 2.0, N + 1)
        uex = np.sqrt(1.0 + np.log(rs))
        u = uex.copy()
        for _ in range(500):
            A = np.zeros((N + 1, N + 1))
            b = np.zeros(N + 1)
            A[0, 0], b[0] = 1.0, uex[0]
            for j in range(1, N):
                A[j, j - 1], A[j, j], A[j, j + 1] = -0.5 * u[j] * q, 1.0 + u[j] * q, -0.5 * u[j] * q
                df = u[j + 1] - u[j - 1]
                b[j] = u[j] + (u[j] * dt / (2.0 * rs[j] * dr)) * df + 0.25 * q * df * df + 0.5 * u[j] * q * (u[j + 1] - 2.0 * u[j] + u[j - 1])
            A[N, N], b[N] = 1.0, uex[N]
            u = np.linalg.solve(A, b)
        err = float(np.max(np.abs(u - uex)))
        psp = math.log2(prev_sp / err) if prev_sp else float("nan")
        print(f"  Steady spatial N={N:2d}: max_err={err:.3e} (p={psp:.3f})")
        prev_sp = err


def part_3_jacobian():
    print("\n=== PART 3: Broken Jacobian Eq.(32) vs restored -1 ===")
    N, dr, R, H, uinf = 5, 0.2, 1.0, 1.0, 0.5
    for lbl, lam_f, gam_f, dt in [
        ("linear lam=1, q=0.05", lambda v: 1.0, lambda v: 0.0, 0.002),
        ("linear lam=1, q=0.50", lambda v: 1.0, lambda v: 0.0, 0.020),
        ("nonlinear lam=1+0.1u, dt=0.002", lambda v: 1.0 + 0.1 * v, lambda v: 0.1, 0.002),
    ]:
        res = []
        for fix in [False, True]:
            q = dt / (dr * dr)
            u = np.ones(N + 1)
            lam = np.array([lam_f(v) for v in u])
            gam = np.array([gam_f(v) for v in u])
            x = u.copy()
            mx = 0.0
            last = 0.0
            it_end = 20
            for it in range(1, 21):
                f = np.zeros(N + 1)
                J = np.zeros((N + 1, N + 1))
                f[0] = u[0] - x[0] + lam[0] * q * (x[1] + u[1] - x[0] - u[0])
                J[0, 0], J[0, 1] = -1.0 - lam[0] * q, lam[0] * q
                for j in range(1, N):
                    sv = x[j + 1] - x[j - 1] + u[j + 1] - u[j - 1]
                    f[j] = u[j] - x[j] + (lam[j] / (4.0 * j)) * q * sv + (gam[j] / 16.0) * q * sv * sv + 0.5 * lam[j] * q * (x[j + 1] - 2.0 * x[j] + x[j - 1] + u[j + 1] - 2.0 * u[j] + u[j - 1])
                    J[j, j - 1] = -(lam[j] / (4.0 * j)) * q - (gam[j] / 8.0) * q * sv + 0.5 * lam[j] * q
                    J[j, j] = (-1.0 if fix else 0.0) - lam[j] * q
                    J[j, j + 1] = (lam[j] / (4.0 * j)) * q + (gam[j] / 8.0) * q * sv + 0.5 * lam[j] * q
                sN = x[N] + u[N] - 2.0 * uinf
                f[N] = u[N] - x[N] - (H * lam[N] * dt / (2.0 * R)) * sN + (H * H * gam[N] * dt / 4.0) * sN * sN + lam[N] * q * (x[N - 1] + u[N - 1] - (1.0 + dr * H) * (x[N] + u[N]) + 2.0 * dr * H * uinf)
                J[N, N - 1] = lam[N] * q
                J[N, N] = -1.0 - (H * lam[N] * dt / (2.0 * R)) + (H * H * gam[N] * dt / 2.0) * sN - (1.0 + dr * H) * lam[N] * q
                h = np.linalg.solve(J, f)
                x -= h
                last = float(np.linalg.norm(h))
                mx = max(mx, last)
                if last < 1e-12 or last > 1e12:
                    it_end = it
                    break
            res.append((it_end, last, mx))
        print(f"  {lbl:30s}: broken(it={res[0][0]:2d}, last={res[0][1]:.2e}, max={res[0][2]:.2e}) | fixed(it={res[1][0]}, last={res[1][1]:.2e})")


def alt_exact(u0, q, lam, gam):
    N = len(u0) - 1
    A = [[F(0)] * (N + 1) for _ in range(N + 1)]
    b = [F(0)] * (N + 1)
    A[0][0], A[0][1] = 1 + 2 * lam[0] * q, -2 * lam[0] * q
    b[0] = u0[0] + 2 * lam[0] * q * (u0[1] - u0[0])
    for j in range(1, N):
        A[j][j - 1], A[j][j], A[j][j + 1] = -lam[j] * q / 2, 1 + lam[j] * q, -lam[j] * q / 2
        df = u0[j + 1] - u0[j - 1]
        b[j] = u0[j] + (lam[j] * q / (2 * j)) * df + (gam[j] * q / 4) * df * df + (lam[j] * q / 2) * (u0[j + 1] - 2 * u0[j] + u0[j - 1])
    A[N][N - 1], A[N][N] = -lam[N] * q, 1 + lam[N] * q
    b[N] = u0[N] + lam[N] * q * (u0[N - 1] - u0[N])
    return dense_solve_frac(A, b)


def fvbe_exact(u0, q, lam_f):
    N = len(u0) - 1
    V = [F(1, 4)] + [F(2 * j) for j in range(1, N)] + [F(N) - F(1, 4)]
    A = [[F(0)] * (N + 1) for _ in range(N + 1)]
    b = [V[j] * u0[j] for j in range(N + 1)]
    for j in range(N + 1):
        A[j][j] = V[j]
        if j > 0:
            cL = F(2 * j - 1) * lam_f[j - 1] * q
            A[j][j - 1] = -cL
            A[j][j] += cL
        if j < N:
            cR = F(2 * j + 1) * lam_f[j] * q
            A[j][j + 1] = -cR
            A[j][j] += cR
    u1 = dense_solve_frac(A, b)
    return u1, sum(V[j] * u0[j] for j in range(N + 1)), sum(V[j] * u1[j] for j in range(N + 1))


def part_4_positivity_and_sb():
    print("\n=== PART 4: Exact Fraction positivity/mass, blowup & Antimony bar ===")
    u_neg = alt_exact([F(1), F(0), F(0)], F(1), [F(1)] * 3, [F(0)] * 3)
    u_ctl = alt_exact([F(1), F(0), F(0)], F(1, 4), [F(1)] * 3, [F(0)] * 3)
    u_nl = alt_exact([F(1), F(0), F(0)], F(1), [F(2), F(1), F(1)], [F(1)] * 3)
    assert u_neg == [F(-7, 17), F(-2, 17), F(-1, 17)]
    assert u_ctl == [F(49, 142), F(5, 142), F(1, 142)]
    assert u_nl == [F(-17, 27), F(-1, 27), F(-1, 54)]
    print(f"  N=2 lam=1 q=1  : {[str(v) for v in u_neg]} (ALL < 0)")
    print(f"  N=2 lam=1 q=1/4: {[str(v) for v in u_ctl]} (ALL > 0)")
    print(f"  N=2 lam=1+u q=1: {[str(v) for v in u_nl]} (ALL < 0)")

    u04 = [F(0), F(0), F(1), F(0), F(0)]
    u14 = alt_exact(u04, F(4), [F(1)] * 5, [F(0)] * 5)
    m0 = sum((F(1, 2) if j in (0, 4) else F(1)) * j * u04[j] for j in range(5))
    m1 = sum((F(1, 2) if j in (0, 4) else F(1)) * j * u14[j] for j in range(5))
    assert max(u14) == F(1662, 1273) and m1 == F(4578, 1273)
    print(f"  N=4 Alt q=4: max={max(u14)} ({float(max(u14)):.6f}), trap-mass {m0} -> {m1} ({float(m1):.6f})")

    ufv2, m02, m12 = fvbe_exact([F(1), F(0), F(0)], F(1), [F(1), F(1)])
    ufv4, m04, m14 = fvbe_exact(u04, F(4), [F(1)] * 4)
    assert m02 == m12 and m04 == m14 and min(ufv2) > 0 and min(ufv4) > 0 and max(ufv4) <= 1
    print(f"  FV-BE N=2 q=1: {[str(v) for v in ufv2]}, mass {m02}=={m12}")
    print(f"  FV-BE N=4 q=4: min={float(min(ufv4)):.6f}, max={float(max(ufv4)):.6f}, mass {m04}=={m14}")

    # Nonlinear Alt blowup
    N, dr, dt = 10, 0.1, 0.2
    q = dt / (dr * dr)
    u = np.array([1.0 + 0.5 * (j * dr) ** 2 for j in range(N + 1)])
    mp_s = de_s = bl_s = None
    for st in range(1, 30):
        A = np.zeros((N + 1, N + 1))
        b = np.zeros(N + 1)
        A[0, 0], A[0, 1] = 1.0 + 2.0 * u[0] * q, -2.0 * u[0] * q
        b[0] = u[0] + 2.0 * u[0] * q * (u[1] - u[0])
        for j in range(1, N):
            A[j, j - 1], A[j, j], A[j, j + 1] = -0.5 * u[j] * q, 1.0 + u[j] * q, -0.5 * u[j] * q
            df = u[j + 1] - u[j - 1]
            b[j] = u[j] + (u[j] / (2.0 * j)) * q * df + 0.25 * q * df * df + 0.5 * u[j] * q * (u[j + 1] - 2.0 * u[j] + u[j - 1])
        A[N, N - 1], A[N, N] = -u[N] * q, 1.0 + u[N] * q
        b[N] = u[N] + u[N] * q * (u[N - 1] - u[N])
        u = np.linalg.solve(A, b)
        if mp_s is None and np.max(u) > 1.5:
            mp_s = (st, float(np.max(u)))
        if de_s is None and np.min(u) < 0.0:
            de_s = (st, float(np.min(u)))
        if bl_s is None and np.max(np.abs(u)) > 1e6:
            bl_s = (st, float(np.max(np.abs(u))))
            break
    print(f"  Nonlinear Alt blowup: max>1.5 step={mp_s[0]} ({mp_s[1]:.6f}); min<0 step={de_s[0]} ({de_s[1]:+.6f}); blowup step={bl_s[0]} ({bl_s[1]:.3e})")

    # Section 5 Antimony bar
    D0, rg, R, dr, dt, H, uinf = 56.0, 8.31, 0.1, 0.004, 1.0, 1.0, 400.0
    q_sb = dt / (dr * dr)
    for Q in [2.07e5, 2.00e5]:
        u = np.full(26, 900.0)
        lam900 = D0 * math.exp(-Q / (rg * 900.0))
        Fo = lam900 * 4000.0 / (R * R)
        for _ in range(4000):
            lam = D0 * np.exp(-Q / (rg * u))
            gam = lam * Q / (rg * u * u)
            A = np.zeros((26, 26))
            b = np.zeros(26)
            A[0, 0], A[0, 1] = 1.0 + 2.0 * lam[0] * q_sb, -2.0 * lam[0] * q_sb
            b[0] = u[0] + 2.0 * lam[0] * q_sb * (u[1] - u[0])
            for j in range(1, 25):
                A[j, j - 1], A[j, j], A[j, j + 1] = -0.5 * lam[j] * q_sb, 1.0 + lam[j] * q_sb, -0.5 * lam[j] * q_sb
                df = u[j + 1] - u[j - 1]
                b[j] = u[j] + (lam[j] / (2.0 * j)) * q_sb * df + 0.25 * gam[j] * q_sb * df * df + 0.5 * lam[j] * q_sb * (u[j + 1] - 2.0 * u[j] + u[j - 1])
            A[25, 24], A[25, 25] = -lam[25] * q_sb, 1.0 + lam[25] * q_sb * (1.0 + dr * H)
            b[25] = u[25] - (H * lam[25] * dt / R) * (u[25] - uinf) + (H * H * gam[25] * dt) * (u[25] - uinf) ** 2 + lam[25] * q_sb * (u[24] - (1.0 + dr * H) * u[25] + 2.0 * dr * H * uinf)
            u = np.linalg.solve(A, b)
        print(f"  Antimony Q={Q:.2e}: lam(900)={lam900:.3e} Fo={Fo:.4e} u(0)={u[0]:.4f} u(0.1)={u[25]:.4f}")


if __name__ == "__main__":
    t0 = time.perf_counter()
    sym_pde_checks()
    part_2_orders_and_r0()
    part_3_jacobian()
    part_4_positivity_and_sb()
    print(f"\nElapsed: {time.perf_counter() - t0:.2f} s")
