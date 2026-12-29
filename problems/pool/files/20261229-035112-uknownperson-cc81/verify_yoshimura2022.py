"""Independent clean-room verification of legacy-b1e3a8366e91 (Yoshimura 2022, GMD 15, 2561-2597).

No author Fortran code is executed. All primary values tested against independent derivations
using Python standard library only (math, fractions).
"""

from fractions import Fraction
import math


def solve_dense(A, b):
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        M[col], M[piv] = M[piv], M[col]
        div = M[col][col]
        for j in range(col, n + 1):
            M[col][j] /= div
        for r in range(n):
            if r != col:
                fac = M[r][col]
                for j in range(col, n + 1):
                    M[r][j] -= fac * M[col][j]
    return [M[i][n] for i in range(n)]


def solve_tridiag(a, b, c, rhs):
    n = len(rhs)
    aa, bb, cc, rr = a[:], b[:], c[:], rhs[:]
    for i in range(1, n):
        fac = aa[i] / bb[i - 1]
        bb[i] -= fac * cc[i - 1]
        rr[i] -= fac * rr[i - 1]
    x = [0.0] * n
    x[-1] = rr[-1] / bb[-1]
    for i in range(n - 2, -1, -1):
        x[i] = (rr[i] - cc[i] * x[i + 1]) / bb[i]
    return x


def solve_tridiag_c(a, b, c, rhs):
    n = len(rhs)
    aa, bb, cc, rr = a[:], b[:], c[:], rhs[:]
    for i in range(1, n):
        fac = aa[i] / bb[i - 1]
        bb[i] -= fac * cc[i - 1]
        rr[i] -= fac * rr[i - 1]
    x = [0j] * n
    x[-1] = rr[-1] / bb[-1]
    for i in range(n - 2, -1, -1):
        x[i] = (rr[i] - cc[i] * x[i + 1]) / bb[i]
    return x


def check_f1_eq64():
    print("[F1] Eq. (64) even-row sign alternation (m=3, N=10, nmax=8)")
    m, N = 3, 10
    nmax = N - 2
    chi_true = {n: 1.0 / (n + 1.0) for n in range(1, nmax + 1)}
    psi_true = {n: ((-1.0) ** n) / (n + 2.0) for n in range(1, nmax + 1)}
    gc = lambda k: chi_true.get(k, 0.0)
    gp = lambda k: psi_true.get(k, 0.0)
    u_ts, v_tc = {}, {}
    for k in range(0, N + 1):
        if k == 1:
            u_ts[k] = -m * (gc(2) / 2.0) + (3.0 * gp(1) - gp(3)) / 4.0
            v_tc[k] = m * (gp(2) / 2.0) - (3.0 * gc(1) - gc(3)) / 4.0
        else:
            u_ts[k] = -m * (-gc(k - 1) + gc(k + 1)) / 2.0 + k * (-gp(k - 2) + 2.0 * gp(k) - gp(k + 2)) / 4.0
            v_tc[k] = m * (-gp(k - 1) + gp(k + 1)) / 2.0 - k * (-gc(k - 2) + 2.0 * gc(k) - gc(k + 2)) / 4.0
    E = [[0.0] * nmax for _ in range(nmax)]
    for i in range(nmax):
        n = i + 1
        vals = {
            n - 4: (n - 2) ** 2,
            n - 3: 2 * m,
            n - 2: -4 * m * m - 4 * n * n + 8 * n - 8,
            n - 1: -2 * m,
            n: 8 * m * m + 6 * n * n + 8,
            n + 1: -2 * m,
            n + 2: -4 * m * m - 4 * n * n - 8 * n - 8,
            n + 3: 2 * m,
            n + 4: (n + 2) ** 2,
        }
        if n == 1:
            vals[1], vals[2], vals[3] = 12 * m * m + 18, -4 * m, -4 * m * m - 21
        elif n == 2:
            vals[1] = -4 * m
        elif n == 3:
            vals[1] = -4 * m * m - 21
        for k, v in vals.items():
            if 1 <= k <= nmax:
                E[i][k - 1] = float(v)

    def rhs(y, alt):
        gy = lambda k: y.get(k, 0.0)
        b = []
        for i in range(nmax):
            n = i + 1
            if n == 1:
                val = -16.0 * m * gy(0) - 12.0 * gy(1) + 8.0 * m * gy(2) + 12.0 * gy(3)
            else:
                val = 4.0 * (n - 2) * gy(n - 2) - 8.0 * m * gy(n - 1) - 8.0 * n * gy(n) + 8.0 * m * gy(n + 1) + 4.0 * (n + 2) * gy(n + 2)
            b.append(-val if (alt and n % 2 == 0) else val)
        return b

    y1 = {k: (u_ts[k] if k % 2 == 0 else v_tc[k]) for k in range(0, N + 1)}
    y2 = {k: (-v_tc[k] if k % 2 == 0 else -u_ts[k]) for k in range(0, N + 1)}
    x1_t = [chi_true[k] if k % 2 == 1 else psi_true[k] for k in range(1, nmax + 1)]
    x2_t = [psi_true[k] if k % 2 == 1 else chi_true[k] for k in range(1, nmax + 1)]
    rel = lambda a, b: max(abs(x - y) for x, y in zip(a, b)) / max(abs(y) for y in b)
    r1p, r1f = rel(solve_dense(E, rhs(y1, False)), x1_t), rel(solve_dense(E, rhs(y1, True)), x1_t)
    r2p, r2f = rel(solve_dense(E, rhs(y2, False)), x2_t), rel(solve_dense(E, rhs(y2, True)), x2_t)
    print(f"  Sys1 printed={r1p*100:.2f}%  corrected={r1f:.2e}")
    print(f"  Sys2 printed={r2p*100:.2f}%  corrected={r2f:.2e}")


def check_f2_f3():
    ER, OMG, H = 6.37122e6, 7.292e-5, 1000.0
    R = ER / 3.0
    lc, pc = 1.5 * math.pi, 0.5 * math.pi - 0.05

    def g_eval(lam, phi, use_global_theta):
        c = max(-1.0, min(1.0, math.sin(pc) * math.sin(phi) + math.cos(pc) * math.cos(phi) * math.cos(lam - lc)))
        r = ER * math.acos(c)
        if r >= R:
            return 0.0
        w1, w2 = math.pi * r / R, math.pi * ER / R
        if use_global_theta:
            th = 0.5 * math.pi - phi
            w3 = -(math.cos(th) / math.sin(th)) * (H / (2.0 * ER * ER)) * w2 * (1.0 + math.cos(w1)) * math.sin(w1)
        else:
            w3 = -(math.cos(r / ER) / math.sin(r / ER)) * (H / (2.0 * ER * ER)) * w2 * (1.0 + math.cos(w1)) * math.sin(w1) if r > 0.0 else -H * (math.pi / R) ** 2
        return w3 + (H / (2.0 * ER * ER)) * w2 * w2 * (math.sin(w1) ** 2 - (1.0 + math.cos(w1)) * math.cos(w1))

    print("[F2] Eq. (94) off-pole Laplacian")
    gt_c, gp_c = g_eval(lc, pc, False), g_eval(lc, pc, True)
    gt_np = g_eval(lc, 0.5 * math.pi, False)
    J0, I0 = 64, 128
    ns = ds = 0.0
    for j in range(J0):
        th = math.pi * (j + 0.5) / J0
        phi = 0.5 * math.pi - th
        w = math.sin(th)
        for i in range(I0):
            lam = 2.0 * math.pi * i / I0
            gt, gp = g_eval(lam, phi, False), g_eval(lam, phi, True)
            ns += w * (gp - gt) ** 2
            ds += w * gt * gt
    print(f"  center_ratio={gp_c/gt_c:.6f}  NP_true={gt_np:.6e}  Grid[0]_L2_err={100*math.sqrt(ns/ds):.2f}%")

    print("[F3] Eq. (101) 2*Omega x r colatitude swap")
    for name, alpha in [("alpha=0", 0.0), ("alpha=pi/2-0.05", 0.5 * math.pi - 0.05)]:
        ns = ds = mx = 0.0
        max_3d_diff = 0.0
        for j in range(J0):
            th = math.pi * (j + 0.5) / J0
            phi = 0.5 * math.pi - th
            w = math.sin(th)
            for i in range(I0):
                lam = 2.0 * math.pi * i / I0
                rx, ry, rz = ER * math.cos(phi) * math.cos(lam), ER * math.cos(phi) * math.sin(lam), ER * math.sin(phi)
                ox, oy, oz = -2.0 * OMG * math.sin(alpha), 0.0, 2.0 * OMG * math.cos(alpha)
                cx, cy, cz = oy * rz - oz * ry, oz * rx - ox * rz, ox * ry - oy * rx
                u3 = -cx * math.sin(lam) + cy * math.cos(lam)
                v3 = -cx * math.sin(phi) * math.cos(lam) - cy * math.sin(phi) * math.sin(lam) + cz * math.cos(phi)
                uc = 2.0 * OMG * ER * (math.sin(th) * math.cos(alpha) + math.cos(lam) * math.cos(th) * math.sin(alpha))
                vc = -2.0 * OMG * ER * math.sin(lam) * math.sin(alpha)
                max_3d_diff = max(max_3d_diff, abs(u3 - uc), abs(v3 - vc))
                up = 2.0 * OMG * ER * (math.cos(th) * math.cos(alpha) + math.cos(lam) * math.sin(th) * math.sin(alpha))
                d2 = (up - uc) ** 2
                ns += w * d2
                ds += w * (uc * uc + vc * vc)
                mx = max(mx, math.sqrt(d2))
        print(f"  {name}: 3D_vs_code={max_3d_diff:.2e}  L2_err={100*math.sqrt(ns/ds):.2f}%  max_err={mx:.2f} m/s")


def check_f4():
    print("[F4] Appendices B, I")
    J0 = 8
    J = J0 - 1
    th = [math.pi * (j + 1) / J0 for j in range(J)]
    gh = [0.0] + [(2.0 / J0) * sum(math.sin(t) * math.sin(n * t) for t in th) for n in range(1, J + 1)]
    g_p = [0.0] * (J + 2)
    g_p[J - 1], g_p[J - 2] = 2.0 * gh[J], 2.0 * gh[J - 1]
    for k in range(J - 3, 0, -1):
        g_p[k] = 2.0 * gh[k + 1] + g_p[k + 2]
    g_p[0] = 2.0 * gh[1] + g_p[2]
    g_f0 = gh[1] + 0.5 * g_p[2]
    dt, grav, G0 = 3600.0, 9.80616, 1.0e-4
    dx_true = 0.5 * grav * dt * dt * G0
    dx_signbug = -dt * ((-grav * dt * G0 / 4.0) - (-grav * dt * G0 / 4.0))
    print(f"  Eq.(B10-B11) g==1: printed_g0={g_p[0]:.6f}  code_g0={g_f0:.6f}")
    print(f"  Eq.(I6) signbug_dx={dx_signbug:.3f} m  true_dx={dx_true:.3f} m")
    print(f"  Eq.(I6) dim(term2)=L^1 T^-1 != L^1; Eq.(I14) dim(dt*g*Rh)=L^2 T^-1 != T^-1")


def check_f5_f6_f7():
    print("[F5] Table S2/S3a/S4b/Table8 quick ratios")
    print(f"  Table S3a (J0=64, DFS[1]): actual/printed = {1.569991668729e-5 / 1.5700e-6:.4f}x")
    print(f"  Table S4b (J0=64, Old DFS[0]): printed/actual = {(-6.0548e-5) / (-2.553804047064e-5):.4f}x")
    print(f"  Table 8 row 3: printed N=259 vs floor(2*320/3) = {(2*320)//3}")

    ER, OMG, GRAV = 6.37122e6, 7.292e-5, 9.80616

    def m0_helm(q_in, gamma):
        N = len(q_in) - 1
        g2 = gamma / (ER * ER)
        ev, od = list(range(0, N + 1, 2)), list(range(1, N + 1, 2))
        def run_p(idxs, is_ev):
            k = len(idxs)
            a, b, c = [-1.0] * k, [2.0] * k, [-1.0] * k
            if is_ev and k > 1:
                a[1] = -2.0
            if not is_ev:
                b[0] = 1.0
            rhs = [b[i] * q_in[n] + (a[i] * q_in[idxs[i - 1]] if i > 0 else 0.0) + (c[i] * q_in[idxs[i + 1]] if i + 1 < k else 0.0) for i, n in enumerate(idxs)]
            la = [a[i] - g2 * (n - 1) * (n - 2) for i, n in enumerate(idxs)]
            lb = [b[i] - g2 * (-2 * n * n) for i, n in enumerate(idxs)]
            lc = [c[i] - g2 * (n + 1) * (n + 2) for i, n in enumerate(idxs)]
            return solve_tridiag(la, lb, lc, rhs)
        out = [0.0] * (N + 1)
        for i, n in enumerate(ev):
            out[n] = run_p(ev, True)[i]
        for i, n in enumerate(od):
            out[n] = run_p(od, False)[i]
        return out

    q_rhs = [0.0] * 21
    q_rhs[2] = 1.0
    xe = m0_helm(q_rhs, 0.04 * ER * ER)
    xs = m0_helm(q_rhs, 0.01 * ER * ER)
    print(f"[F6] stale_LU_cache(4x gamma)={100*abs(xs[2]-xe[2])/abs(xe[2]):.2f}%  COSLAT_INV(pi/2)={1.0/math.cos(0.5*math.pi):.3e}  ACOS2LAT_INV={(1.0/math.cos(0.5*math.pi))**2/ER:.3e}")

    # Complex biharmonic control (PC5) on P_2
    q_p2 = [0j] * 11
    q_p2[0], q_p2[2] = 0.25 + 0j, 0.75 + 0j
    gam4 = 0.005 * ER ** 4
    def m0_hc(qi, gc):
        N = len(qi) - 1
        g2c = gc / (ER * ER)
        ev = list(range(0, N + 1, 2))
        k = len(ev)
        a, b, c = [-1+0j]*k, [2+0j]*k, [-1+0j]*k
        a[1] = -2+0j
        rhs = [b[i]*qi[n] + (a[i]*qi[ev[i-1]] if i>0 else 0j) + (c[i]*qi[ev[i+1]] if i+1<k else 0j) for i, n in enumerate(ev)]
        la = [a[i] - g2c*(n-1)*(n-2) for i, n in enumerate(ev)]
        lb = [b[i] - g2c*(-2*n*n) for i, n in enumerate(ev)]
        lc = [c[i] - g2c*(n+1)*(n+2) for i, n in enumerate(ev)]
        sol = solve_tridiag_c(la, lb, lc, rhs)
        out = [0j]*(N+1)
        for i, n in enumerate(ev):
            out[n] = sol[i]
        return out
    q2 = m0_hc(m0_hc(q_p2, complex(0, -math.sqrt(gam4))), complex(0, math.sqrt(gam4)))
    ed = 1.0 / (1.0 + 36.0 * gam4 / ER**4)
    print(f"[PC5] biharmonic_P2_err={max(abs(q2[0]-0.25*ed), abs(q2[2]-0.75*ed)):.2e}")

    # Track probe (F7)
    J0, N, dt = 64, 42, 3600.0
    th = [math.pi * (j + 0.5) / J0 for j in range(J0)]
    dct = lambda v: [((1.0 if n == 0 else 2.0) / J0) * sum(v[j] * math.cos(n * th[j]) for j in range(J0)) for n in range(J0)]
    idct = lambda c: [sum(c[n] * math.cos(n * th[j]) for n in range(N + 1)) for j in range(J0)]
    h0 = 5960.0
    hs = [2000.0 * (1.0 - abs(t - math.pi / 3.0) / (math.pi / 9.0)) if abs(t - math.pi / 3.0) < math.pi / 9.0 else 0.0 for t in th]
    q_hs = dct(hs)[:N + 1]
    q1 = m0_helm([GRAV * h0] + [0.0] * N, 1e5 * dt)
    dh1 = max(abs(q1[n] - (GRAV * h0 if n == 0 else 0.0)) for n in range(N + 1)) / GRAV
    q0 = [GRAV * (h0 if n == 0 else 0.0) - GRAV * q_hs[n] for n in range(N + 1)]
    q0a = m0_helm(q0, 1e5 * dt)
    h0a = idct([(q0a[n] + GRAV * q_hs[n]) / GRAV for n in range(N + 1)])
    dh0 = max(abs(v - h0) for v in h0a)
    dv0 = max(abs(GRAV * sum(-n * ((q0a[n] + GRAV * q_hs[n]) / GRAV) * math.sin(n * t) for n in range(1, N + 1)) / ER) * dt for t in th)
    bell = [500.0 * (1.0 + math.cos(math.pi * t / (1.0 / 3.0))) if t < 1.0 / 3.0 else 0.0 for t in th]
    step = [1000.0 if t < 0.5 * math.pi else 0.0 for t in th]
    xi = Fraction(1, 2)
    xxf, xxg = (2 - xi) * (1 + xi) * Fraction(1, 2), -(1 - xi) * xi * Fraction(1, 6)
    wl = ((2 - xi) * xxg, (1 - xi) * xxf, xi * xxf, (1 + xi) * xxg)
    w2d = sum(wl[i] * wl[j] for i in range(4) for j in range(4) if wl[i] * wl[j] < 0)
    dv_em = GRAV * (2000.0 / (ER * math.pi / 9.0)) * dt
    print(f"[F7] PROG_H=1 dh={dh1:.2e} m | PROG_H=0+hdiff dh={dh0:.4f} m, dv={dv0:.4f} m/s")
    print(f"[F7] Gibbs bell_min={min(idct(dct(bell))):.4f} m, step_min={min(idct(dct(step))):.2f} m | lag3_2D={float(w2d):.6f} | emergent_dv={dv_em:.2f} m/s")


if __name__ == "__main__":
    check_f1_eq64()
    check_f2_f3()
    check_f4()
    check_f5_f6_f7()
    print("DONE.")
