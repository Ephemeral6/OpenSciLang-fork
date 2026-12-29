"""Independent verification of legacy-5fd87d498326 (Entropy 2022, 24(12), 1807).

Single-threaded standalone script checking:
  A. Symbolic and exact-Fraction conjugacy (Theorem A) and genuine_norm residual
     + positive/negative controls (d=0, C1=C2) + Table 1 frequency-scaled LLE checks
  B. Literal PMC9778076 Eq. (13) and Eq. (16) Routh-Hurwitz stability, eigenvalues,
     and isolated RK4 collapse to fixed points
  C. Independent 3D Lyapunov spectra & Kaplan-Yorke dimension D_KY vs Table 1
  D. Exact 1/C_i Cost scaling artifact (Theorem B), STD cost invariance, max|x_H|
     exceedance check, and independent coupled-pair tests (3 ICs each for RHR & LHR)

Dependencies: Python stdlib + sympy + numpy.
"""
from fractions import Fraction as F
import math
import time
import sympy as sp

CL_F, CR_F, CH_F = F(1796, 100), F(1749, 100), F(18, 10)
WR_F, WH_F, WHR_F = F(542, 100), F(3125, 100), F(576, 100)
CL, CR, CH = 17.96, 17.49, 1.8
WR, WH, WHR = 5.42, 31.25, 5.76


def section_a_symbolic_and_exact():
    print("== A. Symbolic & exact-Fraction conjugacy (Theorem A) + controls ==")
    # 1. Symbolic check for general coupled pair (unscaled vs paper_conj vs genuine_norm)
    X1, y1, z1, X2, y2, z2 = sp.symbols("X1 y1 z1 X2 y2 z2", real=True)
    C1, C2, w2, d = sp.symbols("C1 C2 w2 d", positive=True)
    sig, rho, b1, al, b2, gam, I_hr, r_hr, s_hr = sp.symbols(
        "sig rho b1 al b2 gam I_hr r_hr s_hr", real=True
    )
    x1, x2 = sp.symbols("x1 x2", real=True)

    systems = {
        "Lorenz": lambda x, y, z: (sig * (y - x), x * (rho - z) - y, x * y - b1 * z),
        "Rossler": lambda x, y, z: (-y - z, x + al * y, b2 + (x - gam) * z),
        "HR": lambda x, y, z: (
            y + 3 * x**2 - x**3 - z + I_hr,
            1 - 5 * x**2 - y,
            -r_hr * z + r_hr * s_hr * (x + sp.Rational(16, 10)),
        ),
    }

    DPhi = sp.diag(1 / C1, 1, 1, 1 / C2, 1, 1)
    DPhi_inv = DPhi.inv()
    S_orig = sp.Matrix([X1, y1, z1, X2, y2, z2])
    S_scaled = sp.Matrix([x1, y1, z1, x2, y2, z2])
    sub_phi = {x1: X1 / C1, x2: X2 / C2}

    for label, s1_name, s2_name in [
        ("LR", "Lorenz", "Rossler"),
        ("LHR", "Lorenz", "HR"),
        ("RHR", "Rossler", "HR"),
    ]:
        f1 = systems[s1_name](X1, y1, z1)
        f2 = systems[s2_name](X2, y2, z2)
        F_un = sp.Matrix([
            f1[0] + d * (X2 - X1), f1[1], f1[2],
            w2 * (f2[0] + d * (X1 - X2)), w2 * f2[1], w2 * f2[2],
        ])
        g1 = systems[s1_name](C1 * x1, y1, z1)
        g2 = systems[s2_name](C2 * x2, y2, z2)
        F_cj = sp.Matrix([
            (g1[0] + d * (C2 * x2 - C1 * x1)) / C1, g1[1], g1[2],
            w2 * (g2[0] + d * (C1 * x1 - C2 * x2)) / C2, w2 * g2[1], w2 * g2[2],
        ])
        F_gn = sp.Matrix([
            g1[0] / C1 + d * (x2 - x1), g1[1], g1[2],
            w2 * (g2[0] / C2 + d * (x1 - x2)), w2 * g2[1], w2 * g2[2],
        ])
        conj_diff = sp.simplify(F_cj.subs(sub_phi) - DPhi * F_un)
        assert conj_diff == sp.zeros(6, 1), f"{label} conjugacy failed"

        J_un = F_un.jacobian(S_orig)
        J_cj = F_cj.jacobian(S_scaled).subs(sub_phi)
        jac_diff = sp.simplify(J_cj - DPhi * J_un * DPhi_inv)
        assert jac_diff == sp.zeros(6, 6), f"{label} Jacobian similarity failed"

        res = sp.simplify(F_gn - F_cj)
        exp_res = sp.Matrix([
            d * (1 - C2 / C1) * x2, 0, 0,
            w2 * d * (1 - C1 / C2) * x1, 0, 0,
        ])
        assert sp.simplify(res - exp_res) == sp.zeros(6, 1), f"{label} residual mismatch"
        assert sp.simplify(res.subs(C2, C1)) == sp.zeros(6, 1)
        assert sp.simplify(res.subs(d, 0)) == sp.zeros(6, 1)
        print(f"  [SymPy] {label:3s}: F_cj(Phi)-DPhi*F_un == 0, J_cj == DPhi*J_un*DPhi^-1, res verified")

    # 2. Exact Fraction RK4 single-step commutativity + controls
    def rk4_f(func, st, h):
        hh = h / 2
        k1 = func(st)
        k2 = func(tuple(a + hh * b for a, b in zip(st, k1)))
        k3 = func(tuple(a + hh * b for a, b in zip(st, k2)))
        k4 = func(tuple(a + h * b for a, b in zip(st, k3)))
        return tuple(a + h * (p + 2 * q + 2 * r + t) / 6 for a, p, q, r, t in zip(st, k1, k2, k3, k4))

    def make_frac_rhs(kind, mode, c1, c2, w2, dc):
        def f1(x, y, z):
            if kind in ("LR", "LHR"):
                return (F(10) * (y - x), x * (F(28) - z) - y, x * y - F(2) * z)
            return (-y - z, x + F(1, 5) * y, F(1, 5) + (x - F(9)) * z)

        def f2(x, y, z):
            if kind == "LR":
                return (-y - z, x + F(1, 5) * y, F(1, 5) + (x - F(9)) * z)
            return (
                y + 3 * x * x - x * x * x - z + F(32, 10),
                1 - 5 * x * x - y,
                -F(6, 1000) * z + F(24, 1000) * (x + F(16, 10)),
            )

        def rhs(st):
            u1, v1, w1, u2, v2, ww2 = st
            if mode == "unscaled":
                a1, a2, a3 = f1(u1, v1, w1)
                b1_, b2_, b3_ = f2(u2, v2, ww2)
                return (a1 + dc * (u2 - u1), a2, a3, w2 * (b1_ + dc * (u1 - u2)), w2 * b2_, w2 * b3_)
            X1_, X2_ = c1 * u1, c2 * u2
            a1, a2, a3 = f1(X1_, v1, w1)
            b1_, b2_, b3_ = f2(X2_, v2, ww2)
            if mode == "paper_conj":
                return ((a1 + dc * (X2_ - X1_)) / c1, a2, a3, w2 * (b1_ + dc * (X1_ - X2_)) / c2, w2 * b2_, w2 * b3_)
            return (a1 / c1 + dc * (u2 - u1), a2, a3, w2 * (b1_ / c2 + dc * (u1 - u2)), w2 * b2_, w2 * b3_)

        return rhs

    s0 = (F(7, 4), F(-3, 2), F(19, 2), F(3, 10), F(-4, 5), F(16, 5))
    h_f = F(1, 250)
    for kind, c1, c2, w2 in [("LR", CL_F, CR_F, WR_F), ("LHR", CL_F, CH_F, WH_F), ("RHR", CR_F, CH_F, WHR_F)]:
        phi = lambda st, c1=c1, c2=c2: (st[0] / c1, st[1], st[2], st[3] / c2, st[4], st[5])
        dc = F(1, 100)
        un = phi(rk4_f(make_frac_rhs(kind, "unscaled", c1, c2, w2, dc), s0, h_f))
        cj = rk4_f(make_frac_rhs(kind, "paper_conj", c1, c2, w2, dc), phi(s0), h_f)
        gn = rk4_f(make_frac_rhs(kind, "genuine", c1, c2, w2, dc), phi(s0), h_f)
        assert un == cj and un != gn
        # Controls: d=0 and c1=c2 -> paper_conj == genuine
        un0 = phi(rk4_f(make_frac_rhs(kind, "unscaled", c1, c2, w2, F(0)), s0, h_f))
        gn0 = rk4_f(make_frac_rhs(kind, "genuine", c1, c2, w2, F(0)), phi(s0), h_f)
        cj_eq = rk4_f(make_frac_rhs(kind, "paper_conj", c1, c1, w2, dc), phi(s0, c1, c1), h_f)
        gn_eq = rk4_f(make_frac_rhs(kind, "genuine", c1, c1, w2, dc), phi(s0, c1, c1), h_f)
        assert un0 == gn0 and cj_eq == gn_eq
        print(f"  [Frac]  {kind:3s}: C1/C2={str(c1/c2):9s} ({float(c1/c2):.6f}) | conj==un: True | gen==un: False | ctrl(d=0,C1=C2): True")

    # 3. Table 1 frequency-scaling LLE arithmetic vs Eq. (9) omega_R=5.53
    print("  [Table1 freq scaling]:")
    print(f"    0.08 * 5.42 = {0.08*5.42:.5f} (Table 1: 0.433) vs 0.08 * 5.53 = {0.08*5.53:.5f}")
    print(f"    0.013 * 31.25 = {0.013*31.25:.5f} (Table 1: 0.406)")
    print(f"    0.013 * 5.76 = {0.013*5.76:.5f} (Table 1: 0.075)")


def section_b_literal_pdf_eq13_eq16():
    print("== B. Literal Eq. (13) & Eq. (16) Routh-Hurwitz, eigenvalues & RK4 collapse ==")
    sig, rho, b1, c, lam = sp.symbols("sig rho b1 c lam", positive=True)
    X, y, z = sp.symbols("X y z", real=True)
    f_damped = sp.Matrix([sig * (y - X), X * (rho - z) - c * y, X * y - b1 * z])
    J = f_damped.jacobian([X, y, z])
    r_eq = sp.Symbol("r_eq", real=True)
    eq_pt = {X: r_eq, y: r_eq, z: rho - c}
    det_expr = sp.expand((lam * sp.eye(3) - J.subs(eq_pt)).det())
    # Substitute r_eq^2 = b1*(rho - c) directly for instant symbolic evaluation
    det_expr = sp.expand(det_expr.subs(r_eq**2, b1 * (rho - c)))
    poly = sp.Poly(det_expr, lam)
    _, a2, a1, a0 = poly.all_coeffs()
    rh_expr = sp.factor(a2 * a1 - a0)
    rh_expected = b1 * (b1 * (rho + sig) + c * (rho + 3 * sig) + sig * (sig - rho))
    assert sp.simplify(rh_expr - rh_expected) == 0
    print(f"  [SymPy] Damped Lorenz charpoly: lam^3 + ({sp.simplify(a2)})*lam^2 + ({sp.simplify(a1)})*lam + ({sp.simplify(a0)})")
    print(f"  [SymPy] Routh-Hurwitz a2*a1-a0 = {sp.simplify(rh_expected)}")

    # Use pure Python timing checkpoints and faster numpy-free cubic/eigenvalue check
    import numpy as np
    for label, c_val in [("Lorenz orig (c=1)", F(1)), ("Eq. (13) (c=CL=17.96)", CL_F)]:
        a2v = F(10) + F(2) + c_val
        a1v = F(2) * (F(28) + F(10))
        a0v = 2 * F(2) * F(10) * (F(28) - c_val)
        rhv = a2v * a1v - a0v
        J_num = np.array([
            [-10.0, 10.0, 0.0],
            [float(c_val), -float(c_val), -math.sqrt(2.0 * (28.0 - float(c_val)))],
            [math.sqrt(2.0 * (28.0 - float(c_val))), math.sqrt(2.0 * (28.0 - float(c_val))), -2.0],
        ], dtype=float)
        evs = sorted(np.linalg.eigvals(J_num), key=lambda e: (e.real, e.imag))
        ev_str = ", ".join(f"{e.real:+.3f}" if abs(e.imag) < 1e-9 else f"{e.real:+.3f}{e.imag:+.3f}i" for e in evs)
        print(f"  {label:22s}: a2={float(a2v):.2f} a1={float(a1v):.1f} a0={float(a0v):.1f} RH={str(rhv)} ({float(rhv):+.2f}) | eig=[{ev_str}]")

    # Literal HR Eq. (13) & Eq. (16) equilibria & eigenvalues via SymPy
    # Use X = CH*x_H to compute equilibrium cleanly, then transform Jacobian to (x_H, y, z)
    xh, yh, zh = sp.symbols("xh yh zh", real=True)
    ch_s, cl_s = sp.Rational(18, 10), sp.Rational(1796, 100)
    r_s, s_s = sp.Rational(6, 1000), sp.Rational(4)

    hr_eq13 = sp.Matrix([
        (yh + 3 * (ch_s * xh)**2 - (ch_s * xh)**3 - zh) / cl_s,
        1 - 5 * (ch_s * xh)**2 - yh,
        -r_s * zh + r_s * s_s * (ch_s * xh + sp.Rational(16, 10)),
    ])
    hr_eq16 = sp.Matrix([
        (yh + 3 * (ch_s * xh)**2 - (ch_s * xh)**3 - zh + sp.Rational(32, 10)) / ch_s,
        1 - 5 * (ch_s * xh)**2 - yh,
        -r_s * zh + r_s * s_s * (xh + sp.Rational(16, 10)),
    ])

    for name, vec in [("Eq. (13) HR literal", hr_eq13), ("Eq. (16) HR literal", hr_eq16)]:
        sol = sp.nsolve(vec, (xh, yh, zh), (-1.5 / 1.8, -10.0, 1.0))
        xsv, ysv, zsv = [float(v) for v in sol]
        J_h = np.array(vec.jacobian([xh, yh, zh]).subs({xh: sol[0], yh: sol[1], zh: sol[2]}).tolist(), dtype=float)
        evs = sorted(np.linalg.eigvals(J_h), key=lambda e: (e.real, e.imag))
        ev_str = ", ".join(f"{e.real:+.3f}" if abs(e.imag) < 1e-9 else f"{e.real:+.3f}{e.imag:+.3f}i" for e in evs)
        max_re = max(e.real for e in evs)
        assert max_re < 0, f"{name} not locally stable!"
        print(f"  {name:20s}: (CH*x,y,z)=({1.8*xsv:.6f}, {ysv:.6f}, {zsv:.6f}) | eig=[{ev_str}]")

    # Isolated RK4 collapse checks
    def sim_end(f, y0, h, n):
        s = list(y0)
        hh, h6 = 0.5 * h, h / 6.0
        tail = []
        for i in range(n):
            k1 = f(s)
            k2 = f([s[j] + hh * k1[j] for j in range(3)])
            k3 = f([s[j] + hh * k2[j] for j in range(3)])
            k4 = f([s[j] + h * k3[j] for j in range(3)])
            s = [s[j] + h6 * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j]) for j in range(3)]
            if i >= n - 500:
                tail.append(s[0])
        m = sum(tail) / len(tail)
        sd = math.sqrt(sum((v - m) ** 2 for v in tail) / len(tail))
        return s, sd

    f_l13 = lambda s: ((10.0 * (s[1] - CL * s[0])) / CL, CL * s[0] * (28.0 - s[2]) - CL * s[1], CL * s[0] * s[1] - 2.0 * s[2])
    f_h13 = lambda s: ((s[1] + 3.0 * (CH * s[0]) ** 2 - (CH * s[0]) ** 3 - s[2]) / CL, 1.0 - 5.0 * (CH * s[0]) ** 2 - s[1], -0.006 * s[2] + 0.024 * (CH * s[0] + 1.6))
    f_h16 = lambda s: ((s[1] + 3.0 * (CH * s[0]) ** 2 - (CH * s[0]) ** 3 - s[2] + 3.2) / CH, 1.0 - 5.0 * (CH * s[0]) ** 2 - s[1], -0.006 * s[2] + 0.024 * (s[0] + 1.6))

    sl, sdl = sim_end(f_l13, (2.0 / CL, 1.5, 12.0), 0.005, 8000)
    sh13, sdh13 = sim_end(f_h13, (0.2, -0.5, 2.5), 0.05, 30000)
    sh16, sdh16 = sim_end(f_h16, (0.2, -0.5, 2.5), 0.05, 30000)
    print(f"  [RK4] Eq. (13) Lorenz  -> ({CL*sl[0]:.6f}, {sl[1]:.6f}, {sl[2]:.6f}), tail_sd={sdl:.2e}")
    print(f"  [RK4] Eq. (13) HR      -> ({CH*sh13[0]:.6f}, {sh13[1]:.6f}, {sh13[2]:.6f}), tail_sd={sdh13:.2e}")
    print(f"  [RK4] Eq. (16) HR      -> ({CH*sh16[0]:.6f}, {sh16[1]:.6f}, {sh16[2]:.6f}), tail_sd={sdh16:.2e}")
    assert sdl < 1e-12 and sdh13 < 1e-12 and sdh16 < 1e-12


def gs_qr_3x3(q):
    u0, u1, u2 = q[0], q[1], q[2]
    r00 = math.sqrt(u0[0]*u0[0] + u0[1]*u0[1] + u0[2]*u0[2])
    e0 = [u0[0]/r00, u0[1]/r00, u0[2]/r00]
    d01 = e0[0]*u1[0] + e0[1]*u1[1] + e0[2]*u1[2]
    v1 = [u1[0]-d01*e0[0], u1[1]-d01*e0[1], u1[2]-d01*e0[2]]
    r11 = math.sqrt(v1[0]*v1[0] + v1[1]*v1[1] + v1[2]*v1[2])
    e1 = [v1[0]/r11, v1[1]/r11, v1[2]/r11]
    d02 = e0[0]*u2[0] + e0[1]*u2[1] + e0[2]*u2[2]
    d12 = e1[0]*u2[0] + e1[1]*u2[1] + e1[2]*u2[2]
    v2 = [u2[0]-d02*e0[0]-d12*e1[0], u2[1]-d02*e0[1]-d12*e1[1], u2[2]-d02*e0[2]-d12*e1[2]]
    r22 = math.sqrt(v2[0]*v2[0] + v2[1]*v2[1] + v2[2]*v2[2])
    e2 = [v2[0]/r22, v2[1]/r22, v2[2]/r22]
    return [e0, e1, e2], (r00, r11, r22)


def lyap_3d(name, x0, h, n_trans, n_meas, qr_every):
    x, y, z = x0
    if name == "lorenz":
        f = lambda x, y, z: (10.0*(y-x), x*(28.0-z)-y, x*y-2.0*z)
        jv = lambda x, y, z, vx, vy, vz: (-10.0*vx+10.0*vy, (28.0-z)*vx-vy-x*vz, y*vx+x*vy-2.0*vz)
    elif name == "rossler":
        f = lambda x, y, z: (-y-z, x+0.2*y, 0.2+(x-9.0)*z)
        jv = lambda x, y, z, vx, vy, vz: (-vy-vz, vx+0.2*vy, z*vx+(x-9.0)*vz)
    else:
        f = lambda x, y, z: (y+3.0*x*x-x*x*x-z+3.2, 1.0-5.0*x*x-y, -0.006*z+0.024*(x+1.6))
        jv = lambda x, y, z, vx, vy, vz: ((6.0*x-3.0*x*x)*vx+vy-vz, -10.0*x*vx-vy, 0.024*vx-0.006*vz)
    hh, h6 = 0.5*h, h/6.0
    max_abs_x = 0.0
    for _ in range(n_trans):
        k1x, k1y, k1z = f(x, y, z)
        k2x, k2y, k2z = f(x+hh*k1x, y+hh*k1y, z+hh*k1z)
        k3x, k3y, k3z = f(x+hh*k2x, y+hh*k2y, z+hh*k2z)
        k4x, k4y, k4z = f(x+h*k3x, y+h*k3y, z+h*k3z)
        x += h6*(k1x+2.0*k2x+2.0*k3x+k4x)
        y += h6*(k1y+2.0*k2y+2.0*k3y+k4y)
        z += h6*(k1z+2.0*k2z+2.0*k3z+k4z)
    Q = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    s0 = s1 = s2 = 0.0
    for step in range(1, n_meas + 1):
        if abs(x) > max_abs_x:
            max_abs_x = abs(x)
        k1x, k1y, k1z = f(x, y, z)
        x2, y2, z2 = x+hh*k1x, y+hh*k1y, z+hh*k1z
        k2x, k2y, k2z = f(x2, y2, z2)
        x3, y3, z3 = x+hh*k2x, y+hh*k2y, z+hh*k2z
        k3x, k3y, k3z = f(x3, y3, z3)
        x4, y4, z4 = x+h*k3x, y+h*k3y, z+h*k3z
        k4x, k4y, k4z = f(x4, y4, z4)
        for c in range(3):
            vx, vy, vz = Q[c]
            a1, b1, c1 = jv(x, y, z, vx, vy, vz)
            a2, b2, c2 = jv(x2, y2, z2, vx+hh*a1, vy+hh*b1, vz+hh*c1)
            a3, b3, c3 = jv(x3, y3, z3, vx+hh*a2, vy+hh*b2, vz+hh*c2)
            a4, b4, c4 = jv(x4, y4, z4, vx+h*a3, vy+h*b3, vz+h*c3)
            Q[c] = [vx+h6*(a1+2.0*a2+2.0*a3+a4), vy+h6*(b1+2.0*b2+2.0*b3+b4), vz+h6*(c1+2.0*c2+2.0*c3+c4)]
        x += h6*(k1x+2.0*k2x+2.0*k3x+k4x)
        y += h6*(k1y+2.0*k2y+2.0*k3y+k4y)
        z += h6*(k1z+2.0*k2z+2.0*k3z+k4z)
        if step % qr_every == 0 or step == n_meas:
            Q, (r0, r1, r2) = gs_qr_3x3(Q)
            s0 += math.log(r0); s1 += math.log(r1); s2 += math.log(r2)
    T = n_meas * h
    exps = sorted([s0/T, s1/T, s2/T], reverse=True)
    return exps, 2.0 + (exps[0] + exps[1]) / abs(exps[2]), max_abs_x


def section_c_lyapunov():
    print("== C. Independent 3D Lyapunov spectra & D_KY vs Table 1 ==")
    # Independent ICs and modest step counts (< 10 s total)
    configs = [
        ("lorenz", (2.0, -1.0, 15.0), 0.01, 5000, 60000, 10, CL, "0.819 / 2.059"),
        ("rossler", (-1.0, 2.0, 0.5), 0.025, 6000, 100000, 10, CR, "0.08 / 2.009"),
        ("hr", (-0.5, 0.2, 2.8), 0.06, 6000, 100000, 10, CH, "0.013 / 2.001"),
    ]
    for name, x0, h, ntr, nms, qre, c_ref, tab in configs:
        exps, dky, maxx = lyap_3d(name, x0, h, ntr, nms, qre)
        print(f"  {name:7s}: exps=[{exps[0]:+.5f}, {exps[1]:+.5f}, {exps[2]:+.5f}] sum={sum(exps):+.5f} D_KY={dky:.5f} max|X|/C={maxx/c_ref:.4f} (Table 1: {tab})")


def rm_cost_1d(o, c, max_pts=200):
    import numpy as np
    po = [o[i] for i in range(1, len(o)-1) if o[i] > o[i-1] and o[i] > o[i+1]]
    pc = [c[i] for i in range(1, len(c)-1) if c[i] > c[i-1] and c[i] > c[i+1]]
    A = np.array([(po[i], po[i+1]) for i in range(min(len(po)-1, max_pts))], dtype=float)
    B = np.array([(pc[i], pc[i+1]) for i in range(min(len(pc)-1, max_pts))], dtype=float)
    d2 = ((A[:, None, 0] - B[None, :, 0])**2 + (A[:, None, 1] - B[None, :, 1])**2)
    sn = float(np.sqrt(d2.min(axis=1)).sum())
    sm = float(np.sqrt(d2.min(axis=0)).sum())
    return (sn + sm) / (len(A) + len(B))


def series_sd(xs):
    m = sum(xs) / len(xs)
    return math.sqrt(sum((v - m) ** 2 for v in xs) / len(xs))


def sim_coupled(pair, y0, d, mode, h, n_tot, n_drop):
    x1, y1, z1, x2, y2, z2 = y0
    hh, h6 = 0.5*h, h/6.0
    c1, c2, w2 = (CR, CH, WHR) if pair == "RHR" else (CL, CH, WH)
    out = ([], [], [], [], [], [])

    def rhs(a, b, c, u, v, w):
        if mode == "unscaled":
            if pair == "RHR":
                f1, f2, f3 = -b-c, a+0.2*b, 0.2+(a-9.0)*c
            else:
                f1, f2, f3 = 10.0*(b-a), a*(28.0-c)-b, a*b-2.0*c
            g1, g2, g3 = v+3.0*u*u-u*u*u-w+3.2, 1.0-5.0*u*u-v, -0.006*w+0.024*(u+1.6)
            return (f1+d*(u-a), f2, f3, w2*(g1+d*(a-u)), w2*g2, w2*g3)
        X1, X2 = c1*a, c2*u
        if pair == "RHR":
            f1, f2, f3 = -b-c, X1+0.2*b, 0.2+(X1-9.0)*c
        else:
            f1, f2, f3 = 10.0*(b-X1), X1*(28.0-c)-b, X1*b-2.0*c
        g1, g2, g3 = v+3.0*X2*X2-X2*X2*X2-w+3.2, 1.0-5.0*X2*X2-v, -0.006*w+0.024*(X2+1.6)
        if mode == "paper_conj":
            return ((f1+d*(X2-X1))/c1, f2, f3, (w2/c2)*(g1+d*(X1-X2)), w2*g2, w2*g3)
        return (f1/c1+d*(u-a), f2, f3, w2*(g1/c2+d*(a-u)), w2*g2, w2*g3)

    for step in range(n_tot):
        if step >= n_drop:
            out[0].append(x1); out[1].append(y1); out[2].append(z1)
            out[3].append(x2); out[4].append(y2); out[5].append(z2)
        k1 = rhs(x1, y1, z1, x2, y2, z2)
        k2 = rhs(x1+hh*k1[0], y1+hh*k1[1], z1+hh*k1[2], x2+hh*k1[3], y2+hh*k1[4], z2+hh*k1[5])
        k3 = rhs(x1+hh*k2[0], y1+hh*k2[1], z1+hh*k2[2], x2+hh*k2[3], y2+hh*k2[4], z2+hh*k2[5])
        k4 = rhs(x1+h*k3[0], y1+h*k3[1], z1+h*k3[2], x2+h*k3[3], y2+h*k3[4], z2+h*k3[5])
        x1 += h6*(k1[0]+2.0*k2[0]+2.0*k3[0]+k4[0])
        y1 += h6*(k1[1]+2.0*k2[1]+2.0*k3[1]+k4[1])
        z1 += h6*(k1[2]+2.0*k2[2]+2.0*k3[2]+k4[2])
        x2 += h6*(k1[3]+2.0*k2[3]+2.0*k3[3]+k4[3])
        y2 += h6*(k1[4]+2.0*k2[4]+2.0*k3[4]+k4[4])
        z2 += h6*(k1[5]+2.0*k2[5]+2.0*k3[5]+k4[5])
    return out


def pair_costs(orig, coup):
    raw = [1.0, 1.0]
    std = [1.0, 1.0]
    for si, off in ((0, 0), (1, 3)):
        for k in range(3):
            c = rm_cost_1d(orig[off+k], coup[off+k])
            s = series_sd(orig[off+k])
            raw[si] *= c
            std[si] *= (c / s)
    return raw[0], raw[1], std[0], std[1]


def section_d_cost_and_coupled():
    print("== D. Exact Phi 1/C Cost artifact (Theorem B) & independent 3-IC coupled comparison ==")
    # Independent ICs (distinct from the original record's ICs)
    specs = [
        ("RHR", CR, CH, 0.01, 0.02, 75000, 30000, [
            (0.5, 1.5, 0.2, -0.2, 0.1, 2.8),
            (-0.8, 1.1, 0.3, 0.3, -0.2, 3.0),
            (1.5, 0.6, 0.0, -0.4, 0.2, 3.2),
        ]),
        ("LHR", CL, CH, 0.05, 0.008, 37500, 15000, [
            (1.5, 1.0, 12.0, -0.2, 0.1, 2.8),
            (-1.2, 2.3, 11.0, 0.3, -0.2, 3.0),
            (0.9, 1.7, 9.8, -0.4, 0.2, 3.2),
        ]),
    ]
    for pair, c1, c2, d, h, n_tot, n_drop, ics in specs:
        orig0 = sim_coupled(pair, ics[0], 0.0, "unscaled", h, n_tot, n_drop)
        coup0 = sim_coupled(pair, ics[0], d, "unscaled", h, n_tot, n_drop)
        # Positive control d=0 -> cost == 0
        c0 = pair_costs(orig0, orig0)
        assert c0 == (0.0, 0.0, 0.0, 0.0)
        orig0_m = ([v/c1 for v in orig0[0]], orig0[1], orig0[2], [v/c2 for v in orig0[3]], orig0[4], orig0[5])
        coup0_m = ([v/c1 for v in coup0[0]], coup0[1], coup0[2], [v/c2 for v in coup0[3]], coup0[4], coup0[5])
        r1u, r2u, s1u, s2u = pair_costs(orig0, coup0)
        r1m, r2m, s1m, s2m = pair_costs(orig0_m, coup0_m)
        assert abs(r1u/r1m - c1) < 1e-12 and abs(r2u/r2m - c2) < 1e-12
        assert abs((r2m/r1m)/(r2u/r1u) - c1/c2) < 1e-12
        assert abs(s1m/s1u - 1.0) < 1e-12 and abs(s2m/s2u - 1.0) < 1e-12
        max_xh_u = max(abs(v) for v in coup0[3]) / c2
        print(f"  [{pair} d={d}] d=0 ctrl==0 | Phi shift={(r2m/r1m)/(r2u/r1u):.12f} (C1/C2={c1/c2:.12f}) | STD inv={s1m/s1u:.12f},{s2m/s2u:.12f} | max|x_H|={max_xh_u:.4f}")
        orig_cache = {}
        for mode in ("unscaled", "paper_conj", "genuine_norm"):
            rr1, rr2, ss1, ss2, ss_rat = [], [], [], [], []
            for idx, ic in enumerate(ics):
                y0 = ic if mode == "unscaled" else (ic[0]/c1, ic[1], ic[2], ic[3]/c2, ic[4], ic[5])
                om = "unscaled" if mode == "unscaled" else "paper_conj"
                key = (om, idx)
                if key not in orig_cache:
                    orig_cache[key] = orig0 if (om == "unscaled" and idx == 0) else sim_coupled(pair, y0, 0.0, om, h, n_tot, n_drop)
                orig = orig_cache[key]
                coup = coup0 if (mode == "unscaled" and idx == 0) else sim_coupled(pair, y0, d, mode, h, n_tot, n_drop)
                a, b, sa, sb = pair_costs(orig, coup)
                rr1.append(a); rr2.append(b); ss1.append(sa); ss2.append(sb); ss_rat.append(sb/sa)
            rl = "[" + ", ".join(f"{v:.3g}" for v in ss_rat) + "]"
            print(f"    {mode:12s} | mean RAW S1={sum(rr1)/3:.3e} S2={sum(rr2)/3:.3e} | mean STD S1={sum(ss1)/3:.3e} S2={sum(ss2)/3:.3e} | per-IC STD(S2/S1)={rl}")


if __name__ == "__main__":
    t0 = time.perf_counter()
    section_a_symbolic_and_exact()
    section_b_literal_pdf_eq13_eq16()
    section_c_lyapunov()
    section_d_cost_and_coupled()
    print(f"DONE in {time.perf_counter() - t0:.2f} s")
