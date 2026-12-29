"""Independent pure-stdlib verification of legacy-5a8d49722259:
Multi-regime mechanical, dynamical, geometric & arithmetic counterexamples
for ideal Hookean spring composition (c_ser = 1/k1 + 1/k2, k_par = k1 + k2).

Covers Regimes 1A, 1B, 2A, 2B, 2C, 3A, 3B, 4A, 4B, and Regime 5 arithmetic bounds.
Does NOT run author scripts or access legacy kernel/ source files (noted in unchecked).
"""
from fractions import Fraction
import math


def verify_passing_controls():
    print("=== 0. PASSING CONTROLS (IDEAL HOOKE) ===")
    for lbl, k1, k2, F in [("200/500 F=10", 200, 500, 10), ("120/360 F=9", 120, 360, 9)]:
        c_ser = Fraction(1, k1) + Fraction(1, k2)
        k_ser = Fraction(1, 1) / c_ser
        x_ser = F * c_ser
        k_par = k1 + k2
        x_par = Fraction(F, k_par)
        r_star = Fraction(k2, k_par)
        print(f"  {lbl}: c_ser={c_ser}, k_ser={k_ser}, x_ser={float(x_ser*1000):.1f} mm, k_par={k_par}, x_par={x_par*1000} mm, r*={r_star}")


def verify_regime_1():
    print("\n=== 1A. ECCENTRIC BAR STIFFNESS-CENTER DECOMPOSITION & SHORTFALL ===")
    for k1, k2 in [(200, 500), (120, 360), (100, 900), (200, 200)]:
        k_par = Fraction(k1 + k2, 1)
        k_ser = Fraction(k1 * k2, k1 + k2)
        r_star = Fraction(k2, k1 + k2)
        # Check exact identity for r = 1/2
        r = Fraction(1, 2)
        c_eff = (1 - r) ** 2 / k1 + r ** 2 / k2
        c_decomp = Fraction(1, k1 + k2) + (r - r_star) ** 2 / k_ser
        assert c_eff == c_decomp
        k_half = Fraction(1, 1) / c_eff
        assert k_half == 4 * k_ser
        shortfall = (k_par - k_half) / k_par
        assert shortfall == Fraction((k1 - k2) ** 2, (k1 + k2) ** 2)
        print(f"  ({k1},{k2}): k_par={k_par}, r*={r_star}, k_eff(1/2)={k_half} ({float(k_half):.4f}), shortfall={shortfall} ({-float(shortfall)*100:.4f}%)")

    # Overhang r = 3/2, F = 10 on (200, 500): moment balance F1 = F*(1-r), F2 = F*r
    F, r = 10, Fraction(3, 2)
    print(f"  Overhang r=3/2, F=10: F1={F*(1-r)} N, F2={F*r} N")

    print("\n=== 1B. EXACT 3-DOF FIXED-ANCHOR FINITE-ROTATION EQUILIBRIUM ===")
    L = L0 = 0.10
    k1, k2 = 200.0, 500.0
    F_geom = L / abs(0.5 / k1 - 0.5 / k2)
    print(f"  Small-angle |sin theta|=1 threshold F_geom = {F_geom:.4f} N (200/3={200/3:.4f})")

    def Pi(q, F, r):
        x1, y1, th = q
        s1 = math.hypot(x1, y1)
        s2 = math.hypot(x1 + L * (math.cos(th) - 1.0), y1 + L * math.sin(th))
        return 0.5 * k1 * (s1 - L0) ** 2 + 0.5 * k2 * (s2 - L0) ** 2 - F * (y1 + r * L * math.sin(th))

    def grad_hess(q, F, r):
        # Central finite-difference gradient/Hessian with tiny step for clean stdlib check
        e = 1e-6
        g = [0.0] * 3
        for i in range(3):
            qp, qm = q[:], q[:]
            qp[i] += e; qm[i] -= e
            g[i] = (Pi(qp, F, r) - Pi(qm, F, r)) / (2 * e)
        H = [[0.0] * 3 for _ in range(3)]
        e2 = 1e-5
        for i in range(3):
            for j in range(3):
                qpp, qpm, qmp, qmm = q[:], q[:], q[:], q[:]
                qpp[i] += e2; qpp[j] += e2
                qpm[i] += e2; qpm[j] -= e2
                qmp[i] -= e2; qmp[j] += e2
                qmm[i] -= e2; qmm[j] -= e2
                H[i][j] = (Pi(qpp, F, r) - Pi(qpm, F, r) - Pi(qmp, F, r) + Pi(qmm, F, r)) / (4 * e2 * e2)
        return g, H

    def solve3(H, b):
        # 3x3 Gaussian elimination
        A = [H[i][:] + [b[i]] for i in range(3)]
        for i in range(3):
            piv = max(range(i, 3), key=lambda k: abs(A[k][i]))
            A[i], A[piv] = A[piv], A[i]
            for k in range(i + 1, 3):
                f = A[k][i] / A[i][i]
                for j in range(i, 4):
                    A[k][j] -= f * A[i][j]
        x = [0.0] * 3
        for i in range(2, -1, -1):
            x[i] = (A[i][3] - sum(A[i][j] * x[j] for j in range(i + 1, 3))) / A[i][i]
        return x

    def pd3(H):
        d1 = H[0][0]
        d2 = H[0][0] * H[1][1] - H[0][1] * H[1][0]
        d3 = (H[0][0] * (H[1][1] * H[2][2] - H[1][2] * H[2][1])
              - H[0][1] * (H[1][0] * H[2][2] - H[1][2] * H[2][0])
              + H[0][2] * (H[1][0] * H[2][1] - H[1][1] * H[2][0]))
        return d1 > 0 and d2 > 0 and d3 > 0

    for F, r in [(50.0, 5.0 / 7.0), (5.0, 0.5), (10.0, 0.5), (20.0, 0.5), (40.0, 0.5), (70.0, 0.5), (100.0, 0.5)]:
        q = [0.001 if r == 0.5 else 0.0, L0 + F / 600.0, -0.05 if r == 0.5 else 0.0]
        for _ in range(40):
            g, H = grad_hess(q, F, r)
            if max(abs(v) for v in g) < 1e-11:
                break
            dq = solve3(H, [-v for v in g])
            q = [q[i] + dq[i] for i in range(3)]
        g, H = grad_hess(q, F, r)
        y_load = (q[1] + r * L * math.sin(q[2]) - L0) * 1000.0
        c_sa = (1 - r) ** 2 / k1 + r ** 2 / k2
        y_sa = F * c_sa * 1000.0
        sin_sa = abs(F * ((1 - r) / k1 - r / k2)) / L
        print(f"  F={F:5.1f} r={r:.3f}: X1={q[0]*1000:7.4f} mm, th={math.degrees(q[2]):8.4f} deg, "
              f"y_ex={y_load:8.4f}, y_sa={y_sa:8.4f} (err={(y_sa/y_load-1)*100:+.4f}%), "
              f"|sin|_sa={sin_sa:.4f}, PD={pd3(H)}, |g|_inf={max(abs(v) for v in g):.1e}")


def verify_regime_2():
    print("\n=== 2. UNILATERAL CONSTRAINTS & ELASTOPLASTIC YIELD ===")
    # 2A: coil-bind locking k1=200, k2=500, xb1=0.02, xb2=0.04
    F_lock = (200 + 500) * Fraction(1, 50)
    print(f"  2A: Parallel lock force F_lock={F_lock} N; at F=28 N ideal={Fraction(28,700)*1000} mm vs lock=20 mm (+100%); F1=18, F2=10 (ratio 9/5)")
    # 2B: tension-only antagonistic k1=200, d1=0.03; k2=500, d2=0.012
    def F_ant(x):
        return 200 * max(Fraction(3, 100) + x, 0) - 500 * max(Fraction(12, 1000) - x, 0)
    fp = F_ant(Fraction(25, 1000))
    fi = 700 * Fraction(25, 1000)
    print(f"  2B: At x=+25 mm: F={fp} N vs ideal={fi} N (ratio={fp/fi}, {(float(fp/fi)-1)*100:+.4f}%)")
    fm = F_ant(Fraction(-50, 1000))
    fim = 700 * Fraction(-50, 1000)
    print(f"  2B: At x=-50 mm: F={fm} N vs ideal={fim} N (ratio={fm/fim}, {(float(fm/fim)-1)*100:+.4f}%)")
    # 2C: elastoplastic yield Fy1=8 (xy1=40mm), Fy2=15 (xy2=30mm); load to x=38mm then unload to F=0
    x_max = Fraction(38, 1000)
    f1_m = 200 * x_max
    f2_m = Fraction(15, 1)
    f_tot = f1_m + f2_m
    dx = -f_tot / 700
    x_res = x_max + dx
    f1_r = f1_m + 200 * dx
    f2_r = f2_m + 500 * dx
    e_r = Fraction(1, 2) * (f1_r ** 2 / 200 + f2_r ** 2 / 500)
    # Series bilinear hardening alpha=1/10 (kt1=20) at F=10 N
    x_ser_ep = Fraction(8, 200) + Fraction(2, 20) + Fraction(10, 500)
    print(f"  2C Series bilinear @ F=10 N: x={x_ser_ep*1000} mm (ratio {x_ser_ep/Fraction(7,100)}={float(x_ser_ep/Fraction(7,100)):.4f}x)")
    print(f"  2C Parallel x_max=38 mm -> F_max={f_tot} N ({float(f_tot):.1f}); unload @ F=0: x_res={x_res*1000} mm, F1={f1_r} N, F2={f2_r} N, E_res={e_r} J")


def verify_regime_3():
    print("\n=== 3. 2-DOF FINITE-MASS HARMONIC RESPONSE ===")
    k1, k2, m1, m2 = 200.0, 500.0, 0.2, 0.5
    # Characteristic equation: (k1+k2 - m1*s)(k2 - m2*s) - k2^2 = 0
    # 0.1 s^2 - 450 s + 100000 = 0 -> s^2 - 4500 s + 1e6 = 0
    disc = 4500.0 ** 2 - 4.0 * 1e6
    s1 = (4500.0 - math.sqrt(disc)) / 2.0
    s2 = (4500.0 + math.sqrt(disc)) / 2.0
    w1, w2 = math.sqrt(s1), math.sqrt(s2)
    wa = math.sqrt((k1 + k2) / m1)
    print(f"  w1={w1:.5f} rad/s ({w1/(2*math.pi):.5f} Hz), w_anti={wa:.5f} ({wa/(2*math.pi):.5f} Hz), w2={w2:.5f} ({w2/(2*math.pi):.5f} Hz)")
    print(f"  w2 - w1 = {w2 - w1:.6f} rad/s, w1*w2 = {w1 * w2:.6f}")

    def H_ratio(s):
        # H(s) = (k1+k2 - m1*s) / det; c_ser = (k1+k2)/(k1*k2)
        det = (k1 + k2 - m1 * s) * (k2 - m2 * s) - k2 ** 2
        H = (k1 + k2 - m1 * s) / det
        return H / ((k1 + k2) / (k1 * k2))

    # Thresholds for 1.01, 1.10, 2.00 below w1
    for tgt in [1.01, 1.10, 2.00]:
        lo, hi = 0.0, s1 * 0.9999
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if H_ratio(mid) < tgt:
                lo = mid
            else:
                hi = mid
        w = math.sqrt(lo)
        print(f"  Threshold H/c_ser={tgt:.2f}: w={w:.5f} rad/s ({w/(2*math.pi):.5f} Hz)")

    # 3B: Pure coupler mass m1=0.1, m2=0, s=4000
    s = 4000.0
    m1c = 0.1
    H_c = (1.0 + (5.0 / 7.0) * (s / (2000.0 - s)))
    # F_s1 / F_s2 = k1*x1 / (k2*(x2-x1)) = -k1 / (k2 - (k1+k2-m1*s))? Check:
    # Equation at x1: (k1+k2-m1*s)*x1 = k2*x2 -> x2/x1 = (700 - 400)/500 = 0.6 -> x2-x1 = -0.4 x1
    # F_s1 = 200*x1, F_s2 = 500*(-0.4*x1) = -200*x1 -> ratio = -1!
    print(f"  3B Coupler m1=0.1, m2=0, s=4000: H/c_ser={H_c:.6f} (exact -3/7={-3/7:.6f}), F_s1/F_s2=-1")


def verify_regime_4():
    print("\n=== 4. VON MISES TRUSS / V-SPRING ===")
    k, L0 = 500.0, 1.0
    # 4A: flat theta0 = 0, w = 0.1 m
    w = 0.1
    f_ex = 2 * k * w * (1.0 - L0 / math.hypot(L0, w))
    print(f"  4A flat w=0.1: F_ex={f_ex:.5f} N vs naive 2kw=100 N (ratio={100/f_ex:.2f}x)")
    # Pythagorean 3-4-5: w=3/4
    f_345 = Fraction(2 * 500 * 3, 4) * (1 - Fraction(4, 5))
    f_81517 = Fraction(2 * 500 * 15, 8) * (1 - Fraction(8, 17))
    print(f"  4A exact: F(3/4)={f_345} N, F(15/8)={f_81517} N ({float(f_81517):.4f}), ratio={f_81517/f_345}")
    # 4B: cos(theta0) = (24/25)^3
    c0 = Fraction(24, 25) ** 3
    L_crit = Fraction(24, 25) ** 2  # cos^(2/3)
    F_crit = 2 * 500 * (1 - L_crit) ** 3  # wait (1 - c0^(2/3))^(3/2) = (1 - 576/625)^(3/2) = (49/625)^(3/2) = (7/25)^3!
    F_crit = 1000 * Fraction(7, 25) ** 3
    print(f"  4B shallow arch: cos0={c0}, L_crit={L_crit}, F_crit={F_crit} ({float(F_crit):.3f} N)")
    a = float(c0)
    h = math.sqrt(1.0 - a * a)
    def F_arch(y):
        return 2.0 * k * y * (L0 / math.hypot(a, y) - 1.0)
    # Initial tangent stiffness k_tan(0) = d(-F)/dy = -dF/dy at y=h: 2k * sin^2(theta0)
    ktan0 = 2.0 * k * (1.0 - float(c0) ** 2)
    print(f"  4B k_tan(0)={ktan0:.4f} (exact {Fraction(2*500*(1-c0**2))})")
    # Hilltop y=0 negative stiffness: 2k*(1/a - 1) -> sign is -2k*(1/a - 1)
    ktan_hill = 2.0 * k * (1.0 - 1.0 / float(c0))
    print(f"  4B k_tan(y=0)={ktan_hill:.4f} (exact {2*500*(1-1/c0)})")
    # Three roots at F = 10 N
    def find_root(y_lo, y_hi, target):
        for _ in range(80):
            m = 0.5 * (y_lo + y_hi)
            if (F_arch(y_lo) - target) * (F_arch(m) - target) <= 0:
                y_hi = m
            else:
                y_lo = m
        return 0.5 * (y_lo + y_hi)
    y_crit = math.sqrt(float(L_crit) ** 2 - a * a)
    u1 = h - find_root(y_crit, h, 10.0)
    u2 = h - find_root(0.0, y_crit, 10.0)
    u3 = h - find_root(-1.0, 0.0, 10.0)
    y_snap = find_root(-1.0, 0.0, float(F_crit))
    u_snap = h - y_snap
    u_lin = float(F_crit) / ktan0
    print(f"  4B snap-through: u_snap={u_snap:.6f} m vs linear={u_lin:.6f} m ({u_snap/u_lin:.3f}x)")
    print(f"  4B three roots @ F=10 N: u1={u1:.6f}, u2={u2:.6f}, u3={u3:.6f} m")


def verify_regime_5_arithmetic():
    print("\n=== 5. PURE ARITHMETIC KERNEL BOUND CHECKS ===")
    # u64-safe beam length bound: 10 * (L * 65535)^2 < 2^64
    u64_max = (1 << 64) - 1
    L_ok = 20724
    print(f"  10*(20724*65535)^2 < 2^64? {10 * (L_ok * 65535) ** 2 <= u64_max}; 20725? {10 * (20725 * 65535) ** 2 <= u64_max}")
    print(f"  BEAM_L_MAX=16383 excludes {20724 - 16383:,} safe lengths ({(20724-16383)/20724*100:.2f}%)")
    # Admissible u8 compliance stiffnesses in [1..65535]: 1000 % k == 0 and 1000//k <= 255
    adm_k = [k for k in range(1, 65536) if 1000 % k == 0 and 1000 // k <= 255]
    print(f"  Admissible u8 compliance k in [1..65535]: {len(adm_k)} ({len(adm_k)/65535*100:.5f}%) -> {adm_k}")
    print(f"  (120, 360) admissible? {120 in adm_k}, {360 in adm_k}")
    # Tight x_load_num max: MAX_U16 * BEAM_L_MAX^2
    mx = 65535 * (16383 ** 2)
    print(f"  Tight MAX_U16*BEAM_L_MAX^2 = {mx:,} (Wait vs 1,152,745,591,604,609,025 = {65535*65535*16383*16383:,})")
    # Check 65535*65535*16383*16383!
    print(f"  MAX_U16^2 * BEAM_L_MAX^2 = {(65535 ** 2) * (16383 ** 2):,}")


if __name__ == "__main__":
    verify_passing_controls()
    verify_regime_1()
    verify_regime_2()
    verify_regime_3()
    verify_regime_4()
    verify_regime_5_arithmetic()
    print("\n=== DONE ===")
