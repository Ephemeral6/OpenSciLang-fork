"""Independent pure-stdlib verification for legacy-2c4eb5dd58f5
(Wang & Zhu 2023, Mathematics 11(11), 2573; spatial clustering confound).

Zero third-party dependencies. Runs in < 1 s.
"""
from fractions import Fraction as Q
import math
import sys


def req(cond, msg):
    if not cond:
        raise SystemExit(f"CHECK FAILED: {msg}")


def simpson(fn, a, b, n=4000):
    """Composite Simpson rule with even n."""
    if n % 2 == 1:
        n += 1
    h = (b - a) / n
    s = fn(a) + fn(b)
    for i in range(1, n):
        s += (4.0 if i % 2 == 1 else 2.0) * fn(a + i * h)
    return s * h / 3.0


def phase_to_angle(th, a):
    """Continuous angle map from uniform phase th (mod 2pi) to phi on r=1."""
    w = math.sqrt(a * (a + 2.0))
    return 2.0 * math.atan2(w * math.sin(th / 2.0), a * math.cos(th / 2.0))


def rk4_step(fn, y, h):
    k1 = fn(y)
    k2 = fn([y[i] + 0.5 * h * k1[i] for i in range(len(y))])
    k3 = fn([y[i] + 0.5 * h * k2[i] for i in range(len(y))])
    k4 = fn([y[i] + h * k3[i] for i in range(len(y))])
    return [y[i] + (h / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) for i in range(len(y))]


def run():
    print("== C1: Period on r=1 for phi' = 1 + alpha + cos(phi) ==")
    for a in (0.25, 0.2, 0.1, 0.01):
        t_num = simpson(lambda p, aa=a: 1.0 / (1.0 + aa + math.cos(p)), 0.0, 2.0 * math.pi, 4000)
        t_a2 = 2.0 * math.pi / math.sqrt(a * (a + 2.0))
        t_a1 = 2.0 * math.pi / math.sqrt(a * (a + 1.0))
        req(abs(t_num - t_a2) < 1e-11, f"C1 period mismatch alpha={a}")
        print(f"  alpha={a:<4g}: T_simp={t_num:.12f}  2pi/sqrt(a(a+2))={t_a2:.12f}  2pi/sqrt(a(a+1))[printed]={t_a1:.12f}")

    print("\n== C2: Exact Fraction check of Eq.(3) consistency condition w^2/a == 2+a ==")
    a4 = Q(1, 4)
    w2_ok = a4 * (a4 + 2)
    w2_pr = a4 * (a4 + 1)
    req(w2_ok == Q(9, 16) and w2_ok / a4 == 2 + a4, "w^2=a(a+2) must satisfy Eq.(2)")
    req(w2_pr == Q(5, 16) and w2_pr / a4 != 2 + a4, "w^2=a(a+1) must fail Eq.(2)")
    print(f"  alpha=1/4: w^2=a(a+2)={w2_ok}=(3/4)^2, w^2/a={w2_ok/a4} vs 2+a={2+a4} -> True")
    print(f"  alpha=1/4: w^2=a(a+1)={w2_pr}, w^2/a={w2_pr/a4} vs 2+a={2+a4} -> False")
    for label, wf in (("sqrt(a(a+2))", lambda x: math.sqrt(x * (x + 2.0))),
                      ("sqrt(a(a+1))", lambda x: math.sqrt(x * (x + 1.0)))):
        x = 0.25
        w = wf(x)
        k = w / x
        res = []
        for tt in (1.0 / 3.0, 2.0 / 3.0, 4.0 / 3.0):
            u = math.tan(w * tt / 2.0)
            dphi = k * w * (1.0 + u * u) / (1.0 + k * k * u * u)
            ph = 2.0 * math.atan(k * u)
            res.append(round(dphi - (1.0 + x + math.cos(ph)), 15) if "2" in label else round(dphi - (1.0 + x + math.cos(ph)), 6))
        print(f"  residual ({label}) at t=1/3,2/3,4/3: {res}")

    print("\n== C3: Spatial order parameter R_phi under uniform independent phase ==")
    for a in (Q(1, 4), Q(1, 5), Q(1, 10), Q(7, 100), Q(1, 20), Q(3, 100), Q(1, 100)):
        af = float(a)
        w = math.sqrt(af * (af + 2.0))
        b = 1.0 + af
        r_cf = b - w
        r_inv = 1.0 / (b + w)
        req(abs(r_cf - r_inv) < 1e-14, "b-w == 1/(b+w)")
        r_quad = abs(simpson(lambda p, aa=af, ww=w: math.cos(p) * ww / (2.0 * math.pi * (1.0 + aa + math.cos(p))),
                             -math.pi, math.pi, 4000))
        n_g = 20000
        cx_p = cy_p = cx_t = cy_t = 0.0
        for j in range(n_g):
            th = 2.0 * math.pi * j / n_g
            ph = phase_to_angle(th, af)
            cx_p += math.cos(ph); cy_p += math.sin(ph)
            cx_t += math.cos(th); cy_t += math.sin(th)
        r_grid = math.hypot(cx_p / n_g, cy_p / n_g)
        r_th = math.hypot(cx_t / n_g, cy_t / n_g)
        req(abs(r_quad - r_cf) < 1e-11 and abs(r_grid - r_cf) < 1e-10 and r_th < 1e-12, f"C3 mismatch {a}")
        print(f"  alpha={str(a):<6s}: 1+a-w={r_cf:.12f}  quad={r_quad:.12f}  grid={r_grid:.12f}  R_theta={r_th:.2e}")

    # Exact Fraction counterexamples at alpha=1/4 (w/a = 3)
    k = Q(3, 4) / a4
    r_pm90 = abs((1 - k * k) / (1 + k * k))  # theta = +/- pi/2 -> x = (1-k^2)/(1+k^2) = -4/5
    r_23_13 = abs(Q(2, 3) - Q(1, 3))         # theta = 0 (2/3), pi (1/3) -> R_theta = R_phi = 1/3
    req(r_pm90 == Q(4, 5) and r_23_13 == Q(1, 3), "alpha=1/4 counterexample ensembles")
    print(f"  Counterexample 1 (theta=+-pi/2, 1/2 each): R_theta=0, R_phi={r_pm90} > 1/2, |<e^(2i theta)>|=1")
    print(f"  Counterexample 2 (theta=0,pi, 2/3 & 1/3):  R_theta=R_phi={r_23_13} < 1/2")

    print("\n== C4: Adjoint PSF at four nullcline points, alpha=1/4 (exact unit-circle orbit) ==")
    A = 0.25
    W = math.sqrt(A * (A + 2.0))
    T = 2.0 * math.pi / W

    def field(X):
        x, y = X
        r2 = x * x + y * y
        return (x * (1.0 - r2) - y * (1.0 + A + x), x * (1.0 + A + x) + y * (1.0 - r2))

    def orbit(s):
        # Backward time s -> unit circle point at time -s
        c = math.cos(W * s / 2.0)
        u = -(W / A) * math.sin(W * s / 2.0)
        d = c * c + u * u
        return ((c * c - u * u) / d, (2.0 * c * u) / d)

    def adj_rhs(s, z):
        x, y = orbit(s)
        r2 = x * x + y * y
        fx_x = (1.0 - r2) - 2.0 * x * x - y
        fx_y = -2.0 * x * y - (1.0 + A + x)
        fy_x = (1.0 + A + x) + x - 2.0 * x * y
        fy_y = (1.0 - r2) - 2.0 * y * y
        return [fx_x * z[0] + fy_x * z[1], fx_y * z[0] + fy_y * z[1]]

    n_steps = 2000
    h = T / n_steps
    X0 = orbit(0.0)
    F0 = field(X0)
    Z = [0.0, 1.0]
    for _ in range(25):
        s = 0.0
        for _ in range(n_steps):
            Z = rk4_step(lambda y, ss=s: adj_rhs(ss, y), Z, h)  # simplified midpoint note below
            s += h
        norm_f = Z[0] * F0[0] + Z[1] * F0[1]
        Z = [Z[0] * W / norm_f, Z[1] * W / norm_f]

    # Final accurate time-dependent RK4 pass over [0, T]
    def rk4_t(s, z, dt):
        k1 = adj_rhs(s, z)
        k2 = adj_rhs(s + 0.5 * dt, [z[0] + 0.5 * dt * k1[0], z[1] + 0.5 * dt * k1[1]])
        k3 = adj_rhs(s + 0.5 * dt, [z[0] + 0.5 * dt * k2[0], z[1] + 0.5 * dt * k2[1]])
        k4 = adj_rhs(s + dt, [z[0] + dt * k3[0], z[1] + dt * k3[1]])
        return [z[0] + (dt / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]),
                z[1] + (dt / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1])]

    Z = [0.0, 1.0]
    for _ in range(25):
        s = 0.0
        for _ in range(n_steps):
            Z = rk4_t(s, Z, h)
            s += h
        norm_f = Z[0] * F0[0] + Z[1] * F0[1]
        Z = [Z[0] * W / norm_f, Z[1] * W / norm_f]

    # Integrate once more to sample exact angles 0, pi/2, pi, 3pi/2 and extrema
    n_s = 4000
    hs = T / n_s
    z = list(Z)
    samples = []
    min_zx, max_zy = z[0], z[1]
    min_nf, max_nf = 1e9, -1e9
    for i in range(n_s + 1):
        s = i * hs
        pt = orbit(s)
        ang = math.atan2(pt[1], pt[0]) % (2.0 * math.pi)
        fp = field(pt)
        nf = (z[0] * fp[0] + z[1] * fp[1]) / W
        min_nf = min(min_nf, nf); max_nf = max(max_nf, nf)
        min_zx = min(min_zx, z[0]); max_zy = max(max_zy, z[1])
        samples.append((ang, z[0], z[1]))
        if i < n_s:
            z = rk4_t(s, z, hs)
    for lab, tgt, idx, pred in (("Z_y(0)", 0.0, 2, 1.0 / 3.0), ("Z_y(pi)", math.pi, 2, -3.0),
                                ("Z_x(pi/2)", math.pi / 2.0, 1, -0.6), ("Z_x(3pi/2)", 1.5 * math.pi, 1, 0.6)):
        best = min(samples, key=lambda t: abs(math.atan2(math.sin(t[0] - tgt), math.cos(t[0] - tgt))))
        print(f"  {lab:11s}: adjoint={best[idx]:+.8f}  exact={pred:+.8f}  (at angle {best[0]:.6f})")
    print(f"  min Z_x={min_zx:.6f}, max Z_y={max_zy:.6f}, Z.F/w in [{min_nf:.9f}, {max_nf:.9f}]")

    print("\n== C5: Paired alpha = +-1/100 (exact half-angle flow) ==")
    # Exact flow for phi' = (1+a) + cos(phi) using u = tan(phi/2):
    # u' = ((2+a) + a u^2) / 2
    def flow_pos(phi0, t, a=0.01):
        w = math.sqrt(a * (a + 2.0))
        u0 = math.tan(phi0 / 2.0)
        th0 = 2.0 * math.atan((a / w) * u0)
        th = th0 + w * t
        # Unwrap revolutions continuously
        revs = math.floor((th + math.pi) / (2.0 * math.pi))
        th_wrap = th - 2.0 * math.pi * revs
        phi_wrap = 2.0 * math.atan2(w * math.sin(th_wrap / 2.0), a * math.cos(th_wrap / 2.0))
        return phi_wrap + 2.0 * math.pi * revs

    def flow_neg(phi0, t, a=-0.01):
        # For -2 < a < 0, u' = (c^2 - k^2 u^2) / 2 where c^2 = 2+a, k^2 = -a
        # Let g = sqrt(-a*(2+a)) = sqrt(1 - (1+a)^2), u* = sqrt((2+a)/(-a))
        g = math.sqrt(-a * (2.0 + a))
        us = math.sqrt((2.0 + a) / (-a))
        u0 = math.tan(phi0 / 2.0)
        if abs(u0) < 1e-15:
            u = us * math.tanh(0.5 * g * t)
        elif abs(abs(u0) - us) < 1e-14:
            u = u0
        elif abs(u0) < us:
            e = math.exp(-g * t)
            r = (us + u0) / (us - u0)
            u = us * (r - e) / (r + e)
        else:
            # Handle trajectories crossing +/-pi from |u0| > us toward stable node +us (or -us)
            e = math.exp(-g * t)
            r = (u0 + us) / (u0 - us)
            u = us * (r + e) / (r - e)
        return 2.0 * math.atan(u)

    t_ret_pos = 2.0 * math.pi / math.sqrt(0.01 * 2.01)
    phi_star = math.acos(-0.99)
    lin_rate = math.sqrt(1.0 - 0.99 * 0.99)
    print(f"  alpha=+0.01: T={t_ret_pos:.12f}, phi(10)={flow_pos(0,10):.6f}, phi(20)={flow_pos(0,20):.6f}, phi(40)={flow_pos(0,40):.6f}")
    print(f"  alpha=-0.01: phi*={phi_star:.12f}, rate={lin_rate:.12f}, phi(10)={flow_neg(0,10):.6f}, phi(20)={flow_neg(0,20):.6f}, phi(40)={flow_neg(0,40):.6f}")
    for label, fl in (("alpha=+0.01", flow_pos), ("alpha=-0.01", flow_neg)):
        ens = []
        for tw in (0.0, 20.0, 200.0, 2000.0):
            cx = cy = 0.0
            for j in range(64):
                p0 = -math.pi + 2.0 * math.pi * j / 64.0
                ph = p0 if tw == 0.0 else fl(p0, tw)
                cx += math.cos(ph); cy += math.sin(ph)
            ens.append((tw, round(math.hypot(cx / 64.0, cy / 64.0), 6)))
        print(f"  {label} 64 equally spaced initial ANGLES R_phi(t): {ens}")

    print("\n== C6: Reversed limit cycle alpha = -9/4 < -2 ==")
    a_neg = Q(-9, 4)
    w2_neg = (1 + a_neg) ** 2 - 1
    t_neg_q = simpson(lambda p: 1.0 / abs(1.0 - 2.25 + math.cos(p)), 0.0, 2.0 * math.pi, 4000)
    t_neg_e = 2.0 * math.pi / 0.75
    req(w2_neg == Q(9, 16) and abs(t_neg_q - t_neg_e) < 1e-11, "C6 mismatch")
    print(f"  max(1+a+cos)={2+a_neg}, w^2={w2_neg}=(3/4)^2, T_simp={t_neg_q:.12f}, 2pi/(3/4)={t_neg_e:.12f}")
    print("ALL_W4_1_CHECKS_PASSED")


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    run()
