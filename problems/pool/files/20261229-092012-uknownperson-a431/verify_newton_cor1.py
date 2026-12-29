"""Independent verification script for legacy-7371c281723c (newton-source).

Verifies all analytical and numerical mechanics cases in the record using
closed-form expressions (exact Fractions and math module) cross-checked against
an independent RK4 integrator. Single-threaded standard library only.
"""

from fractions import Fraction
import math
import time


def integrate_rk4(v0, acc_fn, T=1.0, steps=1000):
    """Integrate r' = v, v' = acc_fn(v) from r=(0,0), v=v0 over [0, T]."""
    h = T / steps
    x, y, vx, vy = 0.0, 0.0, float(v0[0]), float(v0[1])
    path = [(0.0, x, y)]

    def deriv(state):
        _, _, ux, uy = state
        ax, ay = acc_fn(ux, uy)
        return (ux, uy, ax, ay)

    s = (x, y, vx, vy)
    for k in range(1, steps + 1):
        k1 = deriv(s)
        k2 = deriv(tuple(s[i] + 0.5 * h * k1[i] for i in range(4)))
        k3 = deriv(tuple(s[i] + 0.5 * h * k2[i] for i in range(4)))
        k4 = deriv(tuple(s[i] + h * k3[i] for i in range(4)))
        s = tuple(s[i] + (h / 6.0) * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) for i in range(4))
        path.append((k * h, s[0], s[1]))
    return path


def max_perp_dist(path, end_vec):
    """Maximum perpendicular distance from trajectory points to line through origin and end_vec."""
    norm = math.hypot(end_vec[0], end_vec[1])
    return max(abs(x * end_vec[1] - y * end_vec[0]) / norm for _, x, y in path)


def main():
    t0 = time.perf_counter()

    # 1. No drag positive control: v0 = (3,0), (0,4), (3,4), T = 1
    no_drag = lambda vx, vy: (0.0, 0.0)
    B0 = integrate_rk4((3, 0), no_drag, 1.0, 100)[-1][1:]
    C0 = integrate_rk4((0, 4), no_drag, 1.0, 100)[-1][1:]
    tr0 = integrate_rk4((3, 4), no_drag, 1.0, 100)
    D0 = tr0[-1][1:]
    print("=== 1. NO DRAG (T=1) ===")
    print(f"  B={B0}, C={C0}, D={D0}, par_err={math.hypot(D0[0]-(B0[0]+C0[0]), D0[1]-(B0[1]+C0[1])):.3e}, maxdist={max_perp_dist(tr0, D0):.3e}")

    # 2. Isotropic linear drag a = -v
    lin_acc = lambda vx, vy: (-vx, -vy)
    e1 = math.exp(-1.0)
    B_lin_ex = (3.0 * (1.0 - e1), 0.0)
    C_lin_ex = (0.0, 4.0 * (1.0 - e1))
    D_lin_ex = (B_lin_ex[0] + C_lin_ex[0], B_lin_ex[1] + C_lin_ex[1])
    print("=== 2. ISOTROPIC LINEAR DRAG a=-v (T=1) ===")
    print(f"  exact: B=({B_lin_ex[0]:.6f},{B_lin_ex[1]:.6f}) C=({C_lin_ex[0]:.6f},{C_lin_ex[1]:.6f}) D=({D_lin_ex[0]:.6f},{D_lin_ex[1]:.6f})")
    for n in (10, 100, 1000):
        B = integrate_rk4((3, 0), lin_acc, 1.0, n)[-1][1:]
        C = integrate_rk4((0, 4), lin_acc, 1.0, n)[-1][1:]
        tr = integrate_rk4((3, 4), lin_acc, 1.0, n)
        D = tr[-1][1:]
        par_err = math.hypot(D[0] - (B[0] + C[0]), D[1] - (B[1] + C[1]))
        num_err_B = abs(B[0] - B_lin_ex[0])
        num_err_C = abs(C[1] - C_lin_ex[1])
        print(f"  n={n:4d}: B=({B[0]:.6f},{B[1]:.6f}) C=({C[0]:.6f},{C[1]:.6f}) D=({D[0]:.6f},{D[1]:.6f}) par_err={par_err:.3e} num_err_B={num_err_B:.3e} num_err_C={num_err_C:.3e} maxdist={max_perp_dist(tr, D):.3e}")

    # 3. Quadratic drag a = -|v|v
    quad_acc = lambda vx, vy: (-math.hypot(vx, vy) * vx, -math.hypot(vx, vy) * vy)
    B_q_ex = (math.log(4.0), 0.0)
    C_q_ex = (0.0, math.log(5.0))
    D_q_ex = (0.6 * math.log(6.0), 0.8 * math.log(6.0))
    q_err_ex = math.hypot(D_q_ex[0] - B_q_ex[0], D_q_ex[1] - C_q_ex[1])
    print("=== 3. QUADRATIC DRAG a=-|v|v, v0=(3,0),(0,4) (T=1) ===")
    print(f"  exact: B=({B_q_ex[0]:.6f},0) C=(0,{C_q_ex[1]:.6f}) D_true=({D_q_ex[0]:.6f},{D_q_ex[1]:.6f}) dist_tot={math.log(6.0):.6f} err={q_err_ex:.6f}")
    for n in (10, 100, 1000):
        B = integrate_rk4((3, 0), quad_acc, 1.0, n)[-1][1:]
        C = integrate_rk4((0, 4), quad_acc, 1.0, n)[-1][1:]
        tr = integrate_rk4((3, 4), quad_acc, 1.0, n)
        D = tr[-1][1:]
        err = math.hypot(D[0] - (B[0] + C[0]), D[1] - (B[1] + C[1]))
        print(f"  n={n:4d}: B=({B[0]:.6f},{B[1]:.6f}) C=({C[0]:.6f},{C[1]:.6f}) D=({D[0]:.6f},{D[1]:.6f}) err={err:.4f} maxdist={max_perp_dist(tr, D):.3e}")

    # 4. Quadratic drag equal-speed supplement: v0 = (3,0), (0,3)
    s_eq = math.log(1.0 + 3.0 * math.sqrt(2.0)) / math.sqrt(2.0)
    b_eq = math.log(4.0)
    tr_eq = integrate_rk4((3, 3), quad_acc, 1.0, 1000)
    D_eq_rk4 = tr_eq[-1][1:]
    print("=== 4. QUADRATIC DRAG EQUAL SPEED (3,0),(0,3) (T=1) ===")
    print(f"  exact: B=C={b_eq:.6f} D_true=({s_eq:.6f},{s_eq:.6f}) ratio={s_eq/b_eq:.6f} err={math.hypot(b_eq-s_eq, b_eq-s_eq):.6f}")
    print(f"  rk4(1000): D=({D_eq_rk4[0]:.6f},{D_eq_rk4[1]:.6f}) maxdist_diag={max_perp_dist(tr_eq, (1,1)):.3e}")

    # 5. Mixed continuous force (1,0) + impulse (0,1), T = 2
    print("=== 5. MIXED CONTINUOUS FORCE + IMPULSE (T=2) ===")
    for t in (Fraction(1, 2), Fraction(1, 1), Fraction(3, 2), Fraction(2, 1)):
        x = t * t / 2
        y = t
        cross = x * 2 - y * 2
        dist = abs(float(cross)) / math.hypot(2.0, 2.0)
        f_t = t * t / 4
        g_t = t / 2
        print(f"  t={str(t):>3s}: pos=({str(x):>3s},{str(y):>3s}) f={str(f_t):>4s} g={str(g_t):>4s} cross_AD={str(cross):>4s} dist={dist:.6f}")

    # 6. Anisotropic linear drag a = (-vx, -3vy), T = 1
    aniso_acc = lambda vx, vy: (-vx, -3.0 * vy)
    Dx_ex = 3.0 * (1.0 - e1)
    Dy_ex = (4.0 / 3.0) * (1.0 - math.exp(-3.0))
    # Continuous analytic max distance: maximize |x(t)*Dy - y(t)*Dx|/hypot(Dx,Dy)
    # Derivative zero: x'(t)*Dy - y'(t)*Dx = 0 => 3*e^{-t}*Dy - 4*e^{-3t}*Dx = 0
    # => e^{2t} = (4*Dx)/(3*Dy)
    t_star = 0.5 * math.log((4.0 * Dx_ex) / (3.0 * Dy_ex))
    x_star = 3.0 * (1.0 - math.exp(-t_star))
    y_star = (4.0 / 3.0) * (1.0 - math.exp(-3.0 * t_star))
    maxdist_ex = abs(x_star * Dy_ex - y_star * Dx_ex) / math.hypot(Dx_ex, Dy_ex)
    print("=== 6. ANISOTROPIC LINEAR DRAG a=(-vx,-3vy) (T=1) ===")
    print(f"  exact D=({Dx_ex:.6f},{Dy_ex:.6f}) analytic t*={t_star:.6f} maxdist_AD={maxdist_ex:.6f}")
    for n in (10, 100, 1000):
        B = integrate_rk4((3, 0), aniso_acc, 1.0, n)[-1][1:]
        C = integrate_rk4((0, 4), aniso_acc, 1.0, n)[-1][1:]
        tr = integrate_rk4((3, 4), aniso_acc, 1.0, n)
        D = tr[-1][1:]
        par_err = math.hypot(D[0] - (B[0] + C[0]), D[1] - (B[1] + C[1]))
        print(f"  n={n:4d}: B=({B[0]:.6f},{B[1]:.6f}) C=({C[0]:.6f},{C[1]:.6f}) D=({D[0]:.6f},{D[1]:.6f}) par_err={par_err:.3e} maxdist={max_perp_dist(tr, D):.6f}")
    for t in (0.25, 0.5, 0.75, 1.0):
        x = 3.0 * (1.0 - math.exp(-t))
        y = (4.0 / 3.0) * (1.0 - math.exp(-3.0 * t))
        fx = (1.0 - math.exp(-t)) / (1.0 - e1)
        gy = (1.0 - math.exp(-3.0 * t)) / (1.0 - math.exp(-3.0))
        cr = x * Dy_ex - y * Dx_ex
        print(f"  t={t:.2f}: pos=({x:.6f},{y:.6f}) f={fx:.6f} g={gy:.6f} cross_D={cr:.4f}")

    # 7. Rotated 45 deg anisotropic linear drag (eigenvalues 1, 3), v0=(3,0), T=1
    c = math.sqrt(0.5)
    def rot_acc(vx, vy):
        u = c * (vx + vy)
        w = c * (-vx + vy)
        au, aw = -u, -3.0 * w
        return (c * (au - aw), c * (au + aw))

    def rot_exact(t):
        # Initial in eigenbasis: u0 = 3c, w0 = -3c
        ut = 3.0 * c * (1.0 - math.exp(-t))
        wt = -3.0 * c * (1.0 - math.exp(-3.0 * t)) / 3.0
        return (c * (ut - wt), c * (ut + wt))

    B_rot_ex = rot_exact(1.0)
    tr_rot = integrate_rk4((3, 0), rot_acc, 1.0, 1000)
    B_rot_rk4 = tr_rot[-1][1:]
    # Check continuous exact max distance over dense analytic grid
    norm_rot = math.hypot(B_rot_ex[0], B_rot_ex[1])
    maxdist_rot_ex = max(
        abs(rot_exact(k / 10000.0)[0] * B_rot_ex[1] - rot_exact(k / 10000.0)[1] * B_rot_ex[0]) / norm_rot
        for k in range(10001)
    )
    print("=== 7. ROTATED 45 DEG ANISOTROPIC DRAG (1,3), v0=(3,0), T=1 ===")
    print(f"  exact B=({B_rot_ex[0]:.12f},{B_rot_ex[1]:.12f}) maxdist_AB_exact={maxdist_rot_ex:.12f}")
    print(f"  rk4(1000) B=({B_rot_rk4[0]:.12f},{B_rot_rk4[1]:.12f}) maxdist_AB_rk4={max_perp_dist(tr_rot, B_rot_rk4):.12f}")

    # 8. Analytic overshoot-and-return and zero-endpoint counterexamples
    psi1 = lambda t: 6 * t * t - 5 * t * t * t
    psi2 = lambda t: t * t * (1 - t)
    print("=== 8. ANALYTIC SCALAR RESPONSE COUNTEREXAMPLES ===")
    print(f"  psi1(t)=6t^2-5t^3: psi1(0)={psi1(Fraction(0))}, psi1(4/5)={psi1(Fraction(4,5))} ({float(psi1(Fraction(4,5)))}), psi1(1)={psi1(Fraction(1))}")
    print(f"  psi2(t)=t^2(1-t):  psi2(0)={psi2(Fraction(0))}, psi2(1/2)={psi2(Fraction(1,2))} ({float(psi2(Fraction(1,2)))}), psi2(1)={psi2(Fraction(1))}")

    elapsed = time.perf_counter() - t0
    print(f"=== ELAPSED: {elapsed:.3f} s ===")


if __name__ == "__main__":
    main()
