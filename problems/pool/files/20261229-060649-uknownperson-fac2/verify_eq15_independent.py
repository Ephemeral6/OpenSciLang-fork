"""Independent pure-stdlib verification of Sun et al. (2026) J. Phys.: Conf. Ser.
3370 012009 Eq. (8), Eq. (10)-(11), Eq. (15) time-reversal, even-subharmonic
vanishing singularity, and switching-aligned RK4 Richardson checks.

Zero author code copied or executed; derived from printed Eqs. (1)-(17).
Safe under python -I -B and -I -B -O.
"""

from fractions import Fraction
import math


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def make_potential(a1, a2, a3, a4, x3s, x2s, x1s):
    """Build C^1 continuous piecewise-linear F(x) and C^2-on-pieces V(x) with V(0)=0."""
    xa = a2 * x3s / (a2 - a1)
    xb = (a2 * x3s - a3 * x2s) / (a2 - a3)
    xc = (a3 * x2s - a4 * x1s) / (a3 - a4)
    check(-x3s < -xa < xa < x3s < xb < x2s < xc < x1s, "ordering")
    segs = [
        (-x3s, -xa, a2, -x3s),
        (-xa, xa, a1, Fraction(0)),
        (xa, xb, a2, x3s),
        (xb, xc, a3, x2s),
        (xc, x1s, a4, x1s),
    ]
    v_at = lambda seg, c, x: c + seg[2] * (x - seg[3]) ** 2 / 2
    c1 = Fraction(0)
    v_xa = v_at(segs[1], c1, xa)
    c0 = v_xa - segs[0][2] * (-xa - segs[0][3]) ** 2 / 2
    c2 = v_xa - segs[2][2] * (xa - segs[2][3]) ** 2 / 2
    v_xb = v_at(segs[2], c2, xb)
    c3 = v_xb - segs[3][2] * (xb - segs[3][3]) ** 2 / 2
    v_xc = v_at(segs[3], c3, xc)
    c4 = v_xc - segs[4][2] * (xc - segs[4][3]) ** 2 / 2
    cs = [c0, c1, c2, c3, c4]
    # Check F and V continuity at all 4 switching boundaries
    for i in range(4):
        x = segs[i][1]
        check(segs[i][2] * (x - segs[i][3]) == segs[i + 1][2] * (x - segs[i + 1][3]), f"F cont {i}")
        check(v_at(segs[i], cs[i], x) == v_at(segs[i + 1], cs[i + 1], x), f"V cont {i}")
    return (xa, xb, xc), segs, cs


def eval_v(segs, cs, x):
    for (lo, hi, a, z), c in zip(segs, cs):
        if lo <= x <= hi:
            return c + a * (x - z) ** 2 / 2
    raise ValueError(x)


def flight_time_exact(lo, hi, a, z, c, h):
    sa = math.sqrt(abs(a))
    sc = math.sqrt(2.0 * (h - c))
    fn = math.asin if a > 0 else math.asinh
    return (fn(sa * (hi - z) / sc) - fn(sa * (lo - z) / sc)) / sa


def integrate_half(segs_f, cs_f, h, tb, T, omega, N=1200, t0=0.3):
    I1h = I3t = I3w = I2d = 0.0
    dts = []
    for k, ((lo, hi, a, z), c) in enumerate(zip(segs_f, cs_f)):
        dx = (hi - lo) / N
        sa = math.sqrt(abs(a))
        sc = math.sqrt(2.0 * (h - c))
        fn = math.asin if a > 0 else math.asinh
        tlo = fn(sa * (lo - z) / sc) / sa
        st = s1 = s3 = sw = s2 = 0.0
        for j in range(N + 1):
            w = 1.0 if j in (0, N) else (4.0 if j % 2 else 2.0)
            x = lo + j * dx
            y = math.sqrt(2.0 * (h - c) - a * (x - z) ** 2)
            tau = fn(sa * (x - z) / sc) / sa - tlo
            tt = tb[k] + tau
            tw = tb[k + 1] - tau  # literal published Eq. (15)
            st += w / y
            s1 += w * y
            s3 += w * math.sin(omega * tt)
            sw += w * math.sin(omega * tw)
            s2 += w * (math.cos(omega * (tt + t0)) - math.cos(omega * (T - tt + t0)))
        sc3 = dx / 3.0
        dts.append(st * sc3)
        I1h += s1 * sc3
        I3t += s3 * sc3
        I3w += sw * sc3
        I2d += s2 * sc3
    return dts, 2.0 * I1h, I3t, I3w, I2d


def rk4_dH_over_eps(segs_f, cs_f, h, rho, delta, eps, f=0.0, omega=0.0, t0=0.0, nsteps=80):
    def march(x0, y0, t_init, x1, a, z):
        sgn = 1.0 if y0 > 0 else -1.0
        u = y0 * y0
        t = t_init
        dx = (x1 - x0) / nsteps
        for j in range(nsteps):
            x = x0 + j * dx

            def rhs(xx, tt, uu):
                yy = sgn * math.sqrt(uu)
                return 1.0 / yy, -2.0 * a * (xx - z) + 2.0 * eps * (f * math.cos(omega * (tt + t0)) - delta * yy)

            k1 = rhs(x, t, u)
            k2 = rhs(x + 0.5 * dx, t + 0.5 * dx * k1[0], u + 0.5 * dx * k1[1])
            k3 = rhs(x + 0.5 * dx, t + 0.5 * dx * k2[0], u + 0.5 * dx * k2[1])
            k4 = rhs(x + dx, t + dx * k3[0], u + dx * k3[1])
            t += (dx / 6.0) * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
            u += (dx / 6.0) * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        return sgn * math.sqrt(u), t

    xR = segs_f[-1][1]
    vR = cs_f[-1] + 0.5 * segs_f[-1][2] * (xR - segs_f[-1][3]) ** 2
    y = -math.sqrt(2.0 * (h - vR))
    t = 0.0
    for lo, hi, a, z in reversed(segs_f):
        y, t = march(hi, y, t, lo, a, z)
    y = -(1.0 - eps * rho) * y
    for lo, hi, a, z in segs_f:
        y, t = march(lo, y, t, hi, a, z)
    y = -(1.0 - eps * rho) * y
    return (0.5 * y * y + vR - h) / eps


def run_case(name, a1, a2, a3, a4, x3s, x2s, x1s, hq, harmonics):
    sw, segs, cs = make_potential(a1, a2, a3, a4, x3s, x2s, x1s)
    vL, vR = eval_v(segs, cs, -x3s), eval_v(segs, cs, x1s)
    yL2, yR2 = 2 * hq - 2 * vL, 2 * hq - 2 * vR
    rho_q = Fraction(9, 5)
    gap = -rho_q * (yL2 + yR2) - (-2 * rho_q * yR2)
    segs_f = [(float(lo), float(hi), float(a), float(z)) for lo, hi, a, z in segs]
    cs_f = [float(c) for c in cs]
    h = float(hq)
    dts_ex = [flight_time_exact(lo, hi, a, z, c, h) for (lo, hi, a, z), c in zip(segs_f, cs_f)]
    Th = sum(dts_ex)
    T = 2.0 * Th
    tb = [Th]
    for dt in dts_ex:
        tb.append(tb[-1] + dt)
    jumps = [tb[i + 1] - tb[i - 1] for i in range(1, 5)]
    check(all(j > 0 for j in jumps), "positive jumps")
    print(f"[{name}] V(-x3*)={vL} V(x1*)={vR} yL2={yL2} yR2={yR2} gap={gap} T={T:.8f} jumps={[round(j,4) for j in jumps]}")
    res = {}
    for n in harmonics:
        w = 2.0 * math.pi * n / T
        dts_q, I1, I3t, I3w, I2d = integrate_half(segs_f, cs_f, h, tb, T, w, N=1200)
        check(max(abs(a - b) for a, b in zip(dts_ex, dts_q)) < 1e-11, "dt match")
        check(abs(I2d - (-2.0 * math.sin(w * 0.3) * I3t)) < 1e-11, "I2 identity")
        c_two = 1.8 * (float(yL2) + float(yR2)) + 0.25 * I1
        c_one = 3.6 * float(yR2) + 0.25 * I1
        if abs(I3t) < 1e-12:
            print(f"  n={n}: I3_true={I3t:+.2e} I3_eq15={I3w:+.2e} (SINGULAR)")
        else:
            ft = c_two / (2 * abs(I3t))
            fw = c_two / (2 * abs(I3w))
            fb = c_one / (2 * abs(I3w))
            err = (I3w - I3t) / I3t * 100
            print(f"  n={n}: I3_true={I3t:+.8f} I3_eq15={I3w:+.8f} ({err:+.3f}%) f_true={ft:.4f} f_eq15={fw:.4f} f_eq8+15={fb:.4f}")
        res[n] = (T, w, I1, I3t, I3w, float(yL2), float(yR2))
    return segs_f, cs_f, h, segs, cs, res


def main():
    sym_s, sym_c, sym_h, sym_sq, sym_cq, r_sym = run_case(
        "Midpoint-sym", Fraction(-2), Fraction(2), Fraction(-2), Fraction(2),
        Fraction(3, 10), Fraction(3, 5), Fraction(9, 10), Fraction(1, 5), (1, 2, 3, 4, 5),
    )
    check(all(eval_v(sym_sq, sym_cq, Fraction(3, 10) + u) == eval_v(sym_sq, sym_cq, Fraction(3, 10) - u)
              for u in (Fraction(0), Fraction(3, 20), Fraction(3, 10), Fraction(3, 5))), "midpoint sym")
    r_s, r_c, r_h, _, _, r_right = run_case(
        "Right-deeper", Fraction(-1), Fraction(1), Fraction(-1), Fraction(1),
        Fraction(1, 2), Fraction(1), Fraction(2), Fraction(1, 2), (1, 2, 3, 4, 5),
    )
    l_s, l_c, l_h, _, _, r_left = run_case(
        "Left-deeper", Fraction(-1), Fraction(1), Fraction(-1), Fraction(1, 9),
        Fraction(1, 2), Fraction(1), Fraction(2), Fraction(1, 2), (1, 2, 3),
    )

    # RK4 f=0 Richardson checks
    for lbl, sf, cf, hv, info in [
        ("Midpoint-sym", sym_s, sym_c, sym_h, r_sym[1]),
        ("Right-deeper", r_s, r_c, r_h, r_right[1]),
        ("Left-deeper", l_s, l_c, l_h, r_left[1]),
    ]:
        rich = 2 * rk4_dH_over_eps(sf, cf, hv, 1.8, 0.25, 5e-5) - rk4_dH_over_eps(sf, cf, hv, 1.8, 0.25, 1e-4)
        mc = -1.8 * (info[5] + info[6]) - 0.25 * info[2]
        mp = -3.6 * info[6] - 0.25 * info[2]
        check(abs(rich - mc) < 1e-6, f"{lbl} f=0")
        print(f"  RK4 f=0 {lbl}: Rich={rich:+.8f} M_corr={mc:+.8f} (diff={rich-mc:+.2e}) M_paper={mp:+.8f}")

    # Forced n=2 Left-deeper f=100 (sign flip) & Right-deeper f=88.6 (false negative) & Midpoint-sym f=10
    T_s, w_s, I1_s, _, _, yL_s, yR_s = r_sym[2]
    m0 = -1.8 * (yL_s + yR_s) - 0.25 * I1_s
    for fr, tag in [(0.125, "sin=+1"), (0.375, "sin=-1")]:
        rich = 2 * rk4_dH_over_eps(sym_s, sym_c, sym_h, 1.8, 0.25, 5e-6, 10.0, w_s, fr * T_s) - rk4_dH_over_eps(sym_s, sym_c, sym_h, 1.8, 0.25, 1e-5, 10.0, w_s, fr * T_s)
        print(f"  RK4 sym n=2 f=10 {tag}: Rich={rich:+.8f} diff_M0={rich-m0:+.2e}")

    T_l, w_l, I1_l, I3lt, I3lw, yL_l, yR_l = r_left[2]
    cl = 1.8 * (yL_l + yR_l) + 0.25 * I1_l
    rl_vals = []
    for fr, tag in [(0.125, "sin=+1"), (0.375, "sin=-1")]:
        t0 = fr * T_l
        rich = 2 * rk4_dH_over_eps(l_s, l_c, l_h, 1.8, 0.25, 5e-6, 100.0, w_l, t0) - rk4_dH_over_eps(l_s, l_c, l_h, 1.8, 0.25, 1e-5, 100.0, w_l, t0)
        mt = -cl - 200.0 * I3lt * math.sin(w_l * t0)
        mw = -cl - 200.0 * I3lw * math.sin(w_l * t0)
        rl_vals.append(rich)
        print(f"  RK4 left n=2 f=100 {tag}: Rich={rich:+.6f} M_true={mt:+.6f} M_eq15={mw:+.6f}")
    check(rl_vals[0] - rl_vals[1] < -0.45, "left slope flip")

    T_r, w_r, I1_r, I3rt, I3rw, yL_r, yR_r = r_right[2]
    cr = 1.8 * (yL_r + yR_r) + 0.25 * I1_r
    cr1 = 3.6 * yR_r + 0.25 * I1_r
    for fr, tag in [(0.125, "sin=+1"), (0.375, "sin=-1")]:
        t0 = fr * T_r
        rich = 2 * rk4_dH_over_eps(r_s, r_c, r_h, 1.8, 0.25, 5e-6, 88.6, w_r, t0) - rk4_dH_over_eps(r_s, r_c, r_h, 1.8, 0.25, 1e-5, 88.6, w_r, t0)
        mt = -cr - 177.2 * I3rt * math.sin(w_r * t0)
        mw = -cr - 177.2 * I3rw * math.sin(w_r * t0)
        mb = -cr1 - 177.2 * I3rw * math.sin(w_r * t0)
        print(f"  RK4 right n=2 f=88.6 {tag}: Rich={rich:+.6f} M_true={mt:+.6f} M_eq15={mw:+.6f} M_eq8+15={mb:+.6f}")
    print("ALL INDEPENDENT CHECKS PASSED")


if __name__ == "__main__":
    main()
