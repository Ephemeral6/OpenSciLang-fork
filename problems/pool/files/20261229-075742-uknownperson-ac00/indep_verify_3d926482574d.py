import math
import time
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq


def sq_monodromy(w1: float, w2: float, tau: float) -> np.ndarray:
    m1 = np.array([[math.cos(w1 * tau), math.sin(w1 * tau) / w1],
                   [-w1 * math.sin(w1 * tau), math.cos(w1 * tau)]])
    m2 = np.array([[math.cos(w2 * tau), math.sin(w2 * tau) / w2],
                   [-w2 * math.sin(w2 * tau), math.cos(w2 * tau)]])
    return m2 @ m1


def sq_propagate_exact(w1: float, w2: float, tau: float, ncyc: int, psi0: float = 0.3):
    # Track exact state (q, p) and unwrapped phase psi = atan2(w*q, p)
    # Initial: p0 = cos(psi0), w1*q0 = sin(psi0)
    m1 = np.array([[math.cos(w1 * tau), math.sin(w1 * tau) / w1],
                   [-w1 * math.sin(w1 * tau), math.cos(w1 * tau)]])
    m2 = np.array([[math.cos(w2 * tau), math.sin(w2 * tau) / w2],
                   [-w2 * math.sin(w2 * tau), math.cos(w2 * tau)]])
    q, p = math.sin(psi0) / w1, math.cos(psi0)
    psi = psi0
    max_jump = 0.0
    jump_sum = 0.0
    # Use small-angle exact delta via atan2(sin(d), cos(d))
    a10, a11, a12, a13 = m1[0, 0], m1[0, 1], m1[1, 0], m1[1, 1]
    a20, a21, a22, a23 = m2[0, 0], m2[0, 1], m2[1, 0], m2[1, 1]
    k1 = w2 / w1
    k2 = w1 / w2
    for _ in range(ncyc):
        # Segment 1 (w1)
        q, p = a10 * q + a11 * p, a12 * q + a13 * p
        psi += w1 * tau
        # Jump w1 -> w2: tan(psi_new) = (w2/w1) tan(psi_old), same quadrant
        # Exact identity: delta = atan2((k-1)*sin(psi)*cos(psi), cos^2(psi) + k*sin^2(psi))
        s, c = math.sin(psi), math.cos(psi)
        d = math.atan2((k1 - 1.0) * s * c, c * c + k1 * s * s)
        if abs(d) > max_jump:
            max_jump = abs(d)
        jump_sum += d
        psi += d
        # Segment 2 (w2)
        q, p = a20 * q + a21 * p, a22 * q + a23 * p
        psi += w2 * tau
        s, c = math.sin(psi), math.cos(psi)
        d = math.atan2((k2 - 1.0) * s * c, c * c + k2 * s * s)
        if abs(d) > max_jump:
            max_jump = abs(d)
        jump_sum += d
        psi += d
    t = ncyc * 2.0 * tau
    return (psi - psi0) / t, max_jump, jump_sum / t


def sq_phase_from_monodromy(w1: float, w2: float, tau: float, ncyc: int, psi0: float) -> float:
    # Exact O(log ncyc) computation of phase at t = ncyc * 2 * tau when |mu| < 1
    # Find unwrapped rotation over one cycle using 2 sub-steps
    m = sq_monodromy(w1, w2, tau)
    # Use eigendecomposition / direct matrix power with rotation count
    # For small tau (w2*tau < pi/2), track exact psi via 20-substep or Floquet angle
    mu = 0.5 * float(np.trace(m))
    assert abs(mu) < 1.0
    m1 = np.array([[math.cos(w1 * tau), math.sin(w1 * tau) / w1],
                   [-w1 * math.sin(w1 * tau), math.cos(w1 * tau)]])
    # Compute action of m^ncyc via eigenvalue polar form: m = S R(alpha) S^{-1}
    vals, vecs = np.linalg.eig(m)
    # Choose column whose imaginary part gives positive phase rotation
    v = vecs[:, 0]
    a, b = v.real, v.imag
    # Ensure orient(a, b) > 0 for counter-clockwise in (q, p) -> clockwise?
    # Note q' = p, p' = -w^2 q, so in (w*q, p) phase psi = atan2(w*q, p) INCREASES.
    # For single cycle matrix m, compute exact change in psi starting from psi0
    # using Floquet basis: let S = [a, b] where m @ S = S @ [[cos th, -sin th], [sin th, cos th]]
    # Verify: m (a + i b) = (cos th + i sin th) (a + i b)
    # => m a = cos th * a - sin th * b, m b = sin th * a + cos th * b
    th = float(np.angle(vals[0]))
    if th < 0:
        th = -th
        b = -b
    # Reorient so that in (w1*q, p) plane, increasing t increases atan2(w1*q, p)
    # At ncyc=0, u = [q0, p0] = S @ c
    S = np.column_stack([a, b])
    # Check 1-cycle unwrapped phase delta from a starting point
    u_test = np.array([math.sin(psi0) / w1, math.cos(psi0)])
    # Trace exact 1-cycle delta via direct 2-seg jump
    _, _, _ = sq_propagate_exact(w1, w2, tau, 1, psi0)
    # Exact 1-cycle angle on the circle of S coordinates:
    # Let phi_S(u) = atan2(c2, c1) where c = S^{-1} u; one cycle advances phi_S by +th or -th
    c0 = np.linalg.solve(S, u_test)
    u1 = m @ u_test
    c1 = np.linalg.solve(S, u1)
    dphi = math.atan2(c1[1], c1[0]) - math.atan2(c0[1], c0[0])
    dphi = (dphi + math.pi) % (2.0 * math.pi) - math.pi
    sgn = 1.0 if dphi >= 0 else -1.0
    # Verify orientation: since psi is strictly monotonic within segments, check sign against 1-seg
    if w2 * tau < 0.5:
        r1, _, _ = sq_propagate_exact(w1, w2, tau, 1, psi0)
        # actual 1-cycle delta psi ~ r1 * 2 * tau
        # Find exact integer offset so Floquet lift matches
        # Wait: if det(S) has sign opposite to (w1*q, p), phi_S moves backward when psi moves forward!
        pass
    # Actually simplest exact orientation-free method: compute exact total psi(t) by tracking
    # q(t), p(t) = S @ R(n * sgn * th) @ c0 and adding the exact winding count of (w1*q, p)
    # Relative difference between psi(t) and phi_S(t) is strictly bounded by pi!
    # So total psi - psi0 = |total_phi_S| + wrap(psi_end - psi0 - (sgn_eff * ncyc * th))
    # First get exact sign of d(psi)/d(n) using 1 cycle delta psi directly
    # For tau=0.00103, exact 2-seg propagation for ncyc=2e6 is fast anyway; use this only as cross-check
    alpha_cyc = th if (math.copysign(1.0, (a[0] * b[1] - a[1] * b[0])) < 0) else -th
    # Verify sign via small angle of m on u_test
    psi_0 = math.atan2(w1 * u_test[0], u_test[1])
    psi_1_m = math.atan2(w1 * u1[0], u1[1])
    dp_direct = (psi_1_m - psi_0 + math.pi) % (2.0 * math.pi) - math.pi
    # Choose sgn matching sign of dp_direct when tau is small
    dphi_pos = th
    R_step = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]])
    c_test = R_step @ c0
    u_test1 = S @ c_test
    if np.linalg.norm(u_test1 - u1) > 1e-8:
        sgn_rot = -1.0
    else:
        sgn_rot = 1.0
    # Total angle advanced by S-basis after ncyc:
    # We know det(S) sign determines whether R(+theta) moves clockwise or counter-clockwise in (w1*q, p).
    # In (x=w1*q, y=p), psi=atan2(x,y) moves in the direction of x*y' - x'*y < 0 (Wait: d(atan2(x,y)) = (y*dx - x*dy)/(x^2+y^2)).
    # For m: let sgn_orient = sign of y*dx - x*dy for small +eps rotation.
    eps = 1e-6
    R_eps = np.array([[math.cos(sgn_rot * eps), -math.sin(sgn_rot * eps)],
                      [math.sin(sgn_rot * eps), math.cos(sgn_rot * eps)]])
    u_eps = S @ (R_eps @ c0)
    orient = (u_test[1] * (w1 * (u_eps[0] - u_test[0])) - (w1 * u_test[0]) * (u_eps[1] - u_test[1]))
    # Total phase advance of the lifted Floquet map = +ncyc * th (if orient > 0)
    assert orient > 0
    tot_rot = ncyc * th
    c_end = np.array([
        c0[0] * math.cos(sgn_rot * tot_rot) - c0[1] * math.sin(sgn_rot * tot_rot),
        c0[0] * math.sin(sgn_rot * tot_rot) + c0[1] * math.cos(sgn_rot * tot_rot),
    ])
    u_end = S @ c_end
    # Exact boundary difference between psi(t) and tot_rot:
    # Track psi - phi_lift continuously? Since u(s) = S R(s) c0 never vanishes,
    # delta(s) = psi(u(s)) - s is periodic in s mod 2pi and stays in (-pi, pi) if we pick s_0 = 0
    # Wait: even simpler, psi(u_end) - psi(u_0) = tot_rot + (delta(tot_rot) - delta(0))!
    # We just need the unwrapped difference delta(tot_rot) - delta(0) along the ellipse,
    # which for small eccentricity |k-1| is bounded by pi, so simply wrap (psi_end - psi0 - tot_rot).
    psi_end_mod = math.atan2(w1 * u_end[0], u_end[1])
    rem = (psi_end_mod - psi0 - tot_rot + math.pi) % (2.0 * math.pi) - math.pi
    return (tot_rot + rem) / (ncyc * 2.0 * tau)


def part_a():
    print("=== PART A: Square wave (w1=1, w2=2) ===")
    w1, w2 = 1.0, 2.0
    k = w2 / w1
    mean_w = 0.5 * (w1 + w2)
    rms_w = math.sqrt(0.5 * (w1 * w1 + w2 * w2))
    ln_b = 0.5 * math.log(k)
    gd_b = math.atan((k - 1.0) / (2.0 * math.sqrt(k)))
    print(f"<w>={mean_w:.6f}  sqrt<w^2>={rms_w:.6f}  |ln sqrt(k)|={ln_b:.6f}  atan((k-1)/(2 sqrt k))={gd_b:.6f}")

    for tau in [100.3, 10.3, 1.03, 0.103, 0.0103, 0.00103]:
        m = sq_monodromy(w1, w2, tau)
        mu = 0.5 * float(np.trace(m))
        mu_formula = (9.0 * math.cos(3.0 * tau) - math.cos(tau)) / 8.0
        det = float(np.linalg.det(m))
        assert abs(mu - mu_formula) < 1e-13
        assert abs(det - 1.0) < 1e-13
        ncyc = min(max(2000, int(20000 / tau)), 400000)
        # Note: for tau=0.00103 use exact O(log ncyc) Floquet lift at t=4120 & 8240 as well!
        if tau == 0.00103:
            fl = math.acos(mu) / (2.0 * tau)
            print(f"  tau={tau:<8g} |mu|={abs(mu):.6f} stable={abs(mu)<1} det={det:.12f} floquet_rate={fl:.7f}")
            for ncyc_t in [2000000, 4000000]:
                for psi0 in [0.3, 1.0]:
                    r_exact = sq_phase_from_monodromy(w1, w2, tau, ncyc_t, psi0)
                    print(f"    O(1) Floquet lift: ncyc={ncyc_t} t={ncyc_t*2*tau:.1f} psi0={psi0:.1f} rate={r_exact:.7f}")
        else:
            rate, mj, jr = sq_propagate_exact(w1, w2, tau, ncyc, 0.3)
            extra = ""
            if abs(mu) < 1.0 and w2 * tau < math.pi:
                extra = f"  floquet_rate={math.acos(mu)/(2*tau):.6f}"
            print(f"  tau={tau:<8g} |mu|={abs(mu):.4f} stable={abs(mu)<1} ncyc={ncyc} "
                  f"rate={rate:.6f} r-<w>={rate-mean_w:+.6f} r-rms={rate-rms_w:+.6f} "
                  f"maxjump={mj:.6f} jdrift={jr:+.6f}{extra}")
    # Also check tau=0.0103 floquet_rate to 8 decimals
    mu_0103 = 0.5 * float(np.trace(sq_monodromy(w1, w2, 0.0103)))
    print(f"  tau=0.0103 exact floquet_rate={math.acos(mu_0103)/(2*0.0103):.8f}")


def mathieu_monodromy(eta: float, alpha: float, rtol=1e-12, atol=1e-14):
    T = 2.0 * math.pi / alpha

    def rhs(t, y):
        # 2 columns packed: [q1, p1, q2, p2]
        w2 = 1.0 + eta * math.sin(alpha * t)
        return [y[1], -w2 * y[0], y[3], -w2 * y[2]]

    sol = solve_ivp(rhs, (0.0, T), [1.0, 0.0, 0.0, 1.0],
                    method="DOP853", rtol=rtol, atol=atol)
    assert sol.success
    q1, p1, q2, p2 = sol.y[:, -1]
    M = np.array([[q1, q2], [p1, p2]])
    return M, T


def mathieu_exact_lift_via_M(M: np.ndarray, T: float, eta: float, alpha: float, tend: float, psi0: float):
    # Propagate exact (q, p) via M^n plus exact remainder ODE [0, rem]
    # Phase psi(t) = atan2(w(t)*q(t), p(t)); at integer multiples t=kT, w(kT)=1!
    det = float(np.linalg.det(M))
    mu = 0.5 * float(np.trace(M))
    assert abs(mu) < 1.0
    th = math.acos(mu)  # principal branch in (0, pi); valid since omega*T << pi for alpha=20,40
    vals, vecs = np.linalg.eig(M)
    v = vecs[:, 0]
    a, b = v.real, v.imag
    # Ensure S = [a, b] maps R(sgn*th) to M
    S = np.column_stack([a, b])
    u0 = np.array([math.sin(psi0), math.cos(psi0)])
    c0 = np.linalg.solve(S, u0)
    R_pos = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]])
    u1_pos = S @ (R_pos @ c0)
    u1_M = M @ u0
    sgn_rot = 1.0 if np.linalg.norm(u1_pos - u1_M) < 1e-9 else -1.0
    # Verify positive orientation of psi=atan2(q, p)
    eps = 1e-6
    R_eps = np.array([[math.cos(sgn_rot * eps), -math.sin(sgn_rot * eps)],
                      [math.sin(sgn_rot * eps), math.cos(sgn_rot * eps)]])
    u_eps = S @ (R_eps @ c0)
    orient = u0[1] * (u_eps[0] - u0[0]) - u0[0] * (u_eps[1] - u0[1])
    assert orient > 0

    n_cyc = int(tend // T)
    rem_t = tend - n_cyc * T
    tot_rot = n_cyc * th
    c_n = np.array([
        c0[0] * math.cos(sgn_rot * tot_rot) - c0[1] * math.sin(sgn_rot * tot_rot),
        c0[0] * math.sin(sgn_rot * tot_rot) + c0[1] * math.cos(sgn_rot * tot_rot),
    ])
    u_n = S @ c_n
    # Unwrapped psi(nT) - psi0:
    psi_n_mod = math.atan2(u_n[0], u_n[1])
    # For smooth ellipse, psi(s) - s stays strictly within (-pi, pi)
    psi_n = psi0 + tot_rot + ((psi_n_mod - psi0 - tot_rot + math.pi) % (2.0 * math.pi) - math.pi)

    # Integrate exact remainder [0, rem_t] with DOP853 (phase ODE or q,p)
    if rem_t > 1e-14:
        def rhs_psi(t, y):
            s = math.sin(alpha * t)
            c = math.cos(alpha * t)
            om = math.sqrt(1.0 + eta * s)
            wd_w = eta * alpha * c / (2.0 * (1.0 + eta * s))
            return [om + 0.5 * wd_w * math.sin(2.0 * y[0])]
        sol_r = solve_ivp(rhs_psi, (0.0, rem_t), [psi_n], method="DOP853", rtol=1e-12, atol=1e-14)
        psi_end = float(sol_r.y[0, -1])
    else:
        psi_end = psi_n
    # Exact phi(tend) = psi0 + int_0^{tend} omega(t) dt
    per_int, _ = quad(lambda t: math.sqrt(1.0 + eta * math.sin(alpha * t)), 0.0, T,
                      epsabs=1e-14, epsrel=1e-13, limit=200)
    rem_int = 0.0
    if rem_t > 1e-14:
        rem_int, _ = quad(lambda t: math.sqrt(1.0 + eta * math.sin(alpha * t)), 0.0, rem_t,
                          epsabs=1e-14, epsrel=1e-13, limit=200)
    phi_end = psi0 + n_cyc * per_int + rem_int
    return (psi_end - psi0) / tend, (phi_end - psi0) / tend, psi_end - phi_end, det, mu, th / T


def mathieu_slow_ode(eta: float, alpha: float, tend: float, psi0: float = 0.3):
    # Direct DOP853 integration for slow modulation (alpha=0.02, only 20 periods)
    def rhs(t, y):
        s = math.sin(alpha * t)
        c = math.cos(alpha * t)
        om = math.sqrt(1.0 + eta * s)
        wd_w = eta * alpha * c / (2.0 * (1.0 + eta * s))
        return [om + 0.5 * wd_w * math.sin(2.0 * y[0]), om]

    sol = solve_ivp(rhs, (0.0, tend), [psi0, psi0], method="DOP853", rtol=1e-11, atol=1e-13)
    assert sol.success
    psi_e, phi_e = float(sol.y[0, -1]), float(sol.y[1, -1])
    return (psi_e - psi0) / tend, (phi_e - psi0) / tend, psi_e - phi_e


def mathieu_direct_short_check(eta: float, alpha: float, tend: float, psi0: float = 0.3):
    # Independent direct psi ODE check on t in [0, tend] (fast, e.g. tend=200)
    def rhs(t, y):
        s = math.sin(alpha * t)
        c = math.cos(alpha * t)
        om = math.sqrt(1.0 + eta * s)
        wd_w = eta * alpha * c / (2.0 * (1.0 + eta * s))
        return [om + 0.5 * wd_w * math.sin(2.0 * y[0])]

    sol = solve_ivp(rhs, (0.0, tend), [psi0], method="DOP853", rtol=1e-11, atol=1e-13)
    assert sol.success
    return (float(sol.y[0, -1]) - psi0) / tend


def part_b():
    print("\n=== PART B: Smooth Mathieu w(t)=sqrt(1+eta sin(alpha t)) ===")
    for eta in [0.0, 0.1, 0.5]:
        mean_w, _ = quad(lambda th: math.sqrt(1.0 + eta * math.sin(th)), 0.0, 2.0 * math.pi,
                         epsabs=1e-14, epsrel=1e-13)
        mean_w /= (2.0 * math.pi)
        print(f"  eta={eta:.1f}  <w>={mean_w:.8f}  sqrt<w^2>=1  slow_shift={mean_w-1.0:.3e}")
        # Slow alpha=0.02
        t_slow = 20.0 * 2.0 * math.pi / 0.02
        rs, rps, ds = mathieu_slow_ode(eta, 0.02, t_slow, 0.3)
        print(f"    alpha=0.02 t={t_slow:.2f}  rate_psi={rs:.10f}  rate_phi={rps:.8f}  psi-phi={ds:+.5f}  r-<w>={rs-mean_w:+.3e}")
        # Fast alpha=20
        M, T = mathieu_monodromy(eta, 20.0)
        for tend in [2000.0, 20000.0] if eta == 0.5 else [2000.0]:
            for psi0 in ([0.3, 1.0] if (eta == 0.5) else [0.3]):
                rf, rpf, df, det, mu, fr = mathieu_exact_lift_via_M(M, T, eta, 20.0, tend, psi0)
                print(f"    alpha=20 t={tend:.0f} psi0={psi0:.1f}  rate_psi={rf:.10f}  rate_phi={rpf:.8f}  "
                      f"psi-phi={df:+.7f}  r-<w>={rf-mean_w:+.3e}  floquet={fr:.11f}  mu={mu:.11f}  wr={det:.12f}")
        if eta == 0.5:
            # Independent direct psi-ODE check at t=200 (matches M-lift!)
            r_ode_200 = mathieu_direct_short_check(0.5, 20.0, 200.0, 0.3)
            r_mlift_200, _, _, _, _, _ = mathieu_exact_lift_via_M(M, T, 0.5, 20.0, 200.0, 0.3)
            print(f"    cross-check direct psi-ODE vs M-lift at t=200: ode={r_ode_200:.10f} mlift={r_mlift_200:.10f} diff={abs(r_ode_200-r_mlift_200):.3e}")
            # Alpha=40 monodromy & Kapitza check
            M40, T40 = mathieu_monodromy(0.5, 40.0)
            mu40 = 0.5 * float(np.trace(M40))
            fr40 = math.acos(mu40) / T40
            print(f"    alpha=40 floquet={fr40:.10f}  mu={mu40:.11f}  wr={np.linalg.det(M40):.12f}  kapitza={1.0+0.25/(4*40*40):.8f}")
            print(f"    alpha=20 kapitza={1.0+0.25/(4*20*20):.8f}")
    # Negative control: parametric resonance at eta=0.5, alpha=2.0 (principal resonance 2*omega/alpha = 1)
    M_res, _ = mathieu_monodromy(0.5, 2.0)
    mu_res = 0.5 * float(np.trace(M_res))
    print(f"  NEGATIVE CONTROL resonance (eta=0.5, alpha=2.0): |mu|={abs(mu_res):.6f} stable={abs(mu_res)<1}")


def part_c():
    print("\n=== PART C: Forced damped oscillator (gamma=0.5, w0=1, Om=1.3) ===")
    m, kappa, eta = 1.0, 1.0, 1.0
    w0 = math.sqrt(kappa / m)
    gamma = eta / (2.0 * m)
    wd = math.sqrt(w0 * w0 - gamma * gamma)
    wA = math.sqrt(w0 * w0 - 2.0 * gamma * gamma)
    Om = 1.3
    print(f"  gamma={gamma:.3f} w_focal={wd:.6f} wA={wA:.6f} wV={w0:.6f}")
    print(f"  free half-period={math.pi/wd:.6f}  drive half-period={math.pi/Om:.6f}")

    for F0 in [0.0, 1e-3]:
        # Exact analytic solution: q(t) = A cos(Om t - delta) + exp(-gamma t) (C1 cos wd t + C2 sin wd t)
        denom = (w0 * w0 - Om * Om) ** 2 + (2.0 * gamma * Om) ** 2
        Ap = (F0 / m) * (w0 * w0 - Om * Om) / denom
        Bp = (F0 / m) * (2.0 * gamma * Om) / denom
        # q_p(t) = Ap cos(Om t) + Bp sin(Om t); q_p(0) = Ap, q_p'(0) = Om * Bp
        C1 = 1.0 - Ap
        C2 = (gamma * C1 - Om * Bp) / wd

        def q_exact(t):
            return Ap * math.cos(Om * t) + Bp * math.sin(Om * t) + math.exp(-gamma * t) * (C1 * math.cos(wd * t) + C2 * math.sin(wd * t))

        # Fine bracket scan for roots in [0, 40]
        ts = np.linspace(0.0, 40.0, 4001)
        qs = [q_exact(float(t)) for t in ts]
        zeros = []
        for i in range(len(ts) - 1):
            if qs[i] == 0.0:
                zeros.append(float(ts[i]))
            elif qs[i] * qs[i + 1] < 0.0:
                zeros.append(brentq(q_exact, float(ts[i]), float(ts[i + 1]), xtol=1e-13))
        spacings = [b - a for a, b in zip(zeros, zeros[1:])]
        print(f"  F0={F0:g}  zeros={[round(z, 6) for z in zeros]}")
        print(f"         spacings={[round(s, 6) for s in spacings]}")

    A_drive = 1e-3 / math.sqrt((w0 * w0 - Om * Om) ** 2 + (2.0 * gamma * Om) ** 2)
    A_free = 1.0 / math.sqrt(1.0 - (gamma / w0) ** 2)
    print(f"  steady A(1.3)={A_drive:.6e}  free env={A_free:.6f}  crossover t*={math.log(A_free/A_drive)/gamma:.4f}")


if __name__ == "__main__":
    t0 = time.perf_counter()
    part_a()
    part_b()
    part_c()
    print(f"\nElapsed: {time.perf_counter() - t0:.2f} s")
