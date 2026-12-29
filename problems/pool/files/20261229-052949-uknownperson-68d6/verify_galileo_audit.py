"""Independent verification of Galileo odd-number law counterexamples and radial gravity.

Pure Python stdlib (fractions.Fraction, math). Does not execute any author scripts
and does not require network access or local repository paths.
"""

from fractions import Fraction as F
import math

G_STD = 9.80665
RHO_AIR = 1.225
NU_AIR = 1.5e-5
CD_SPH = 0.47
GM_E = 3.986004418e14
R_E = 6_371_000.0
H_SCALE = 8_500.0
BRACCIO = 0.5836


def lncosh(x):
    ax = abs(x)
    if ax < 10.0:
        s = math.sinh(0.5 * ax)
        return math.log1p(2.0 * s * s)
    return ax + math.log1p(math.exp(-2.0 * ax)) - math.log(2.0)


def quad_z(t, vt, g=G_STD):
    return (vt * vt / g) * lncosh(g * t / vt)


def quad_R(k, tau):
    return (lncosh(k * tau) - lncosh((k - 1) * tau)) / lncosh(tau)


def lin_R(k, tau):
    e1 = -math.expm1(-tau)
    return (tau - math.exp(-(k - 1) * tau) * e1) / (tau - e1)


def bisect(fn, lo, hi, tol=1e-13, max_iter=150):
    flo, fhi = fn(lo), fn(hi)
    if flo * fhi > 0:
        raise RuntimeError(f"Not bracketed: f({lo})={flo}, f({hi})={fhi}")
    for _ in range(max_iter):
        mid = 0.5 * (lo + hi)
        fm = fn(mid)
        if fm == 0.0 or hi - lo < tol:
            return mid
        if flo * fm <= 0.0:
            hi, fhi = mid, fm
        else:
            lo, flo = mid, fm
    return 0.5 * (lo + hi)


def radial_z(t, r0):
    rhs = t * math.sqrt(2.0 * GM_E / (r0 ** 3))
    psi = bisect(lambda p: p + math.sin(p) * math.cos(p) - rhs, 0.0, math.pi / 2.0)
    return r0 * (math.sin(psi) ** 2)


def radial_ratios(H, n_int):
    r0 = R_E + H
    psi_e = math.acos(math.sqrt(R_E / r0))
    T = math.sqrt(r0 ** 3 / (2.0 * GM_E)) * (psi_e + math.sin(psi_e) * math.cos(psi_e))
    dt = T / n_int
    zs = [0.0] + [radial_z(k * dt, r0) for k in range(1, n_int + 1)]
    ss = [zs[k] - zs[k - 1] for k in range(1, n_int + 1)]
    return T, dt, [s / ss[0] for s in ss]


def rk4_radial(H, dt_int, n_int, m, area, drag=True, nsub=1000):
    r0 = R_E + H
    r, v = r0, 0.0
    h = dt_int / nsub
    kd = (0.5 * CD_SPH * area / m) if drag else 0.0

    def rhs(rr, vv):
        a = GM_E / (rr * rr)
        if drag:
            a -= kd * RHO_AIR * math.exp(-(rr - R_E) / H_SCALE) * vv * abs(vv)
        return -vv, a

    zs = [0.0]
    for _ in range(n_int):
        for _ in range(nsub):
            dr1, dv1 = rhs(r, v)
            dr2, dv2 = rhs(r + 0.5 * h * dr1, v + 0.5 * h * dv1)
            dr3, dv3 = rhs(r + 0.5 * h * dr2, v + 0.5 * h * dv2)
            dr4, dv4 = rhs(r + h * dr3, v + h * dv3)
            r += (h / 6.0) * (dr1 + 2 * dr2 + 2 * dr3 + dr4)
            v += (h / 6.0) * (dv1 + 2 * dv2 + 2 * dv3 + dv4)
        zs.append(r0 - r)
    ss = [zs[k] - zs[k - 1] for k in range(1, n_int + 1)]
    return [s / ss[0] for s in ss], r - R_E


def main():
    print("== 1. Aerodynamic drag: quadratic vs linear ==")
    tq1 = bisect(lambda t: quad_R(2, t) - 2.97, 1e-6, 5.0)
    tq5 = bisect(lambda t: quad_R(2, t) - 2.85, 1e-6, 5.0)
    tl1 = bisect(lambda t: lin_R(2, t) - 2.97, 1e-6, 5.0)
    tl5 = bisect(lambda t: lin_R(2, t) - 2.85, 1e-6, 5.0)
    print(f"  quad tau_1%={tq1:.6f}, tau_5%={tq5:.6f}")
    print(f"  lin  tau_1%={tl1:.6f}, tau_5%={tl5:.6f}, ratio1%={tq1 / tl1:.4f}x")

    D = 0.040
    R = D / 2
    A = math.pi * R * R
    vol = (4.0 / 3.0) * math.pi * R ** 3
    spheres = [
        ("Lead", 11340.0 * vol, F(2, 5)),
        ("Bronze", 8800.0 * vol, F(2, 5)),
        ("Glass", 2500.0 * vol, F(2, 5)),
        ("Oak", 750.0 * vol, F(2, 5)),
        ("PingPong", 0.0027, F(2, 3)),
    ]
    vts = {}
    for name, m, _ in spheres:
        vt = math.sqrt(2 * m * G_STD / (RHO_AIR * CD_SPH * A))
        vts[name] = vt
        tau1 = G_STD / vt
        r2_1, r4_1 = quad_R(2, tau1), quad_R(4, tau1)
        re1 = (vt * math.tanh(tau1)) * D / NU_AIR
        t55 = (vt / G_STD) * math.acosh(math.exp(G_STD * 55.0 / (vt * vt)))
        tau55 = G_STD * (t55 / 4.0) / vt
        print(
            f"  {name:8s} m={m * 1e3:6.1f}g vt={vt:6.2f} Re(1s)={re1:.2e} | "
            f"1s: tau={tau1:.4f} r2={r2_1:.4f} ({(r2_1 - 3) / 3 * 100:+.2f}%) r4={r4_1:.3f} | "
            f"55m: T={t55:.2f}s r2={quad_R(2, tau55):.4f} ({(quad_R(2, tau55) - 3) / 3 * 100:+.2f}%) r4={quad_R(4, tau55):.3f}"
        )

    def oak_lag(H, d):
        rb = d / 2
        vpb = math.sqrt(8 * 11340 * rb * G_STD / (3 * RHO_AIR * CD_SPH))
        vok = math.sqrt(8 * 750 * rb * G_STD / (3 * RHO_AIR * CD_SPH))
        tpb = (vpb / G_STD) * math.acosh(math.exp(G_STD * H / (vpb * vpb)))
        lag = H - quad_z(tpb, vok)
        return lag, lag / H * 100.0

    for lbl, H, d in [
        ("150c 40mm", 150 * BRACCIO, 0.04),
        ("200c 40mm", 200 * BRACCIO, 0.04),
        ("200c 100mm", 200 * BRACCIO, 0.10),
    ]:
        lm, lp = oak_lag(H, d)
        print(f"  Galileo {lbl} (H={H:.2f}m): lag={lm:.2f}m ({lp:.2f}%)")
    d1 = bisect(lambda d: oak_lag(200 * BRACCIO, d)[1] - 1.0, 0.1, 5.0)
    mpb = 11340 * (4 / 3) * math.pi * (d1 / 2) ** 3
    print(f"  200c <1% requires D={d1:.4f}m, m_lead={mpb:.1f}kg")

    sin_g = 1.0 / 6.0
    for l_lbl, l_pl in [("4.00m", 4.0), ("12cub(7.0032m)", 12 * BRACCIO), ("7.00m", 7.0)]:
        for name, _, kap in (spheres[1], spheres[4]):
            ar = G_STD * sin_g / (1 + float(kap))
            vti = vts[name] * math.sqrt(sin_g)
            ti = (vti / ar) * math.acosh(math.exp(ar * l_pl / (vti * vti)))
            taui = ar * (ti / 4.0) / vti
            print(
                f"  incline {name:8s} L={l_lbl:14s}: r2={quad_R(2, taui):.5f} "
                f"({(quad_R(2, taui) - 3) / 3 * 100:+.3f}%) r4={quad_R(4, taui):.4f}"
            )

    print("\n== 2. Rolling vs slipping invariance & exact rational breakdowns ==")
    for lbl, kap in [("slide", F(0)), ("solid_sph", F(2, 5)), ("solid_cyl", F(1, 2)), ("hollow_sph", F(2, 3)), ("hoop", F(1))]:
        fac = F(1) / (1 + kap)
        print(f"  {lbl:10s}: a/(g sin)={fac} (deficit {(float(fac) - 1) * 100:.2f}%)")
    fac_g = F(1) / (1 + F(2, 5) * F(1) / (1 - F(1, 4)))
    print(f"  groove(w=R): a/(g sin)={fac_g} (deficit {(float(fac_g) - 1) * 100:.2f}%)")
    sin345, cos345 = F(3, 5), F(4, 5)
    mu_c = F(2, 7) * sin345 / cos345
    a_roll = sin345 * F(5, 7)
    a_cslip = sin345 - F(1, 10) * cos345
    a_back = sin345 - F(1, 2) * cos345
    a_top = sin345 + F(1, 2) * cos345
    print(
        f"  3-4-5: mu_crit={mu_c}, a_roll={a_roll}, a_cslip={a_cslip}, "
        f"backspin r2={2 + a_roll / a_back} ({float(2 + a_roll / a_back):.4f}), "
        f"topspin r2={2 + a_roll / a_top} ({float(2 + a_roll / a_top):.4f})"
    )
    s1 = F(1, 2) * sin345
    v1 = sin345
    alpha_r = (F(1, 2) * cos345) / F(2, 5)
    u_star = v1 / (alpha_r - a_back)
    v_star = v1 + a_back * u_star
    u_rem = 1 - u_star
    s2 = (v1 * u_star + F(1, 2) * a_back * u_star ** 2) + (v_star * u_rem + F(1, 2) * a_roll * u_rem ** 2)
    s3 = (v_star + a_roll * u_rem) + F(1, 2) * a_roll
    print(f"  slip patch (0,0): u*={u_star}, s2/s1={s2 / s1} ({float(s2 / s1):.4f}), s3/s1={s3 / s1} ({float(s3 / s1):.4f})")
    cos_g = math.sqrt(35) / 6
    print(
        f"  sin=1/6, mu_k=0.12: mu_crit={(2 / 7) * (sin_g / cos_g):.5f}, "
        f"backspin r2={2 + (5 / 7) * sin_g / (sin_g - 0.12 * cos_g):.4f}, "
        f"topspin r2={2 + (5 / 7) * sin_g / (sin_g + 0.12 * cos_g):.4f}"
    )

    print("\n== 3. Clock offset, integer rounding & u8 kernel bounds ==")
    eps_1 = (3 - F(297, 100)) / (2 * (F(297, 100) - 1))
    eps_5 = (3 - F(285, 100)) / (2 * (F(285, 100) - 1))
    print(
        f"  eps_1%={eps_1} ({float(eps_1):.6f}), eps_5%={eps_5} ({float(eps_5):.6f}), "
        f"0.1pulse={F(3 + 2 * F(1, 12), 1 + 2 * F(1, 12))}, 200ms={F(3 + 2 * F(1, 5), 1 + 2 * F(1, 5))}"
    )
    print(f"  g=9.80665 round(s_k)={tuple(round(0.5 * G_STD * (2 * k - 1)) for k in range(1, 5))}")
    z_g = [0.5 * G_STD * k * k for k in range(5)]
    print(f"  g=9.80665 diff(round(z_k))={tuple(round(z_g[k]) - round(z_g[k - 1]) for k in range(1, 5))}")
    print(f"  s1=4/3 round(s_k)={tuple(round(F(4, 3) * (2 * k - 1)) for k in range(1, 5))}")
    print(f"  clock fp (9/10,53/100)={tuple(round(F(53, 100) * (2 * k - 1 + 2 * F(9, 10))) for k in (1, 2))}")
    print(f"  clock fp (7/20,17/20)={tuple(round(F(17, 20) * (2 * k - 1 + 2 * F(7, 20))) for k in (1, 2, 3, 4))}")
    ts2 = bisect(lambda t: 1.5 - 2.5 / quad_R(2, t), 0.1, 3.0)
    ts4 = bisect(
        lambda t: min((2 * k - 0.5) / quad_R(k, t) for k in range(1, 5))
        - max((2 * k - 1.5) / quad_R(k, t) for k in range(1, 5)),
        0.05,
        1.0,
    )
    print(f"  quad fp sup: K=2 tau<{ts2:.4f}, K=4 tau<{ts4:.6f}")
    print(f"  quad fp witness (tau=0.29,c=1.2218): {tuple(round(1.2218 * quad_R(k, 0.29)) for k in range(1, 5))}")
    u8, u32, u64 = 255, (1 << 32) - 1, (1 << 64) - 1
    b = (2 * u8 * u8 + u8 ** 3, 2 * u8 * 510 + u8 * 510 ** 2, 511 * u8 ** 3, 3 * u8 ** 3, ((u8 + u8 ** 3) + (u8 + u8 ** 3 + u8 ** 2)) * u8)
    print(f"  u8 ceilings: {b}; b_int<=u32<{b[2]}<=u64: {b[1] <= u32 < b[2] <= u64}")
    print(f"  cancel dt (3,2,2,3): s1={2 * 3 * 2 + 2 * 4}, s2={2 * 3 * 3 + 2 * (2 * 2 * 3 + 9)}")
    print(f"  cancel dt (5,2,1,2): s1={2 * 5 * 1 + 2 * 1}, s2={2 * 5 * 2 + 2 * (2 * 1 * 2 + 4)}")
    print(f"  cancel acc (1,1,5,1): 2s1={2 * 1 * 1 + 1}, 2s2={2 * (1 + 1) * 1 + 5}")

    print("\n== 4. Radial inverse-square gravity & drag-gravity cancellation ==")
    h2_1 = bisect(lambda H: radial_ratios(H, 2)[2][1] - 3.03, 1e3, 1e7)
    h2_5 = bisect(lambda H: radial_ratios(H, 2)[2][1] - 3.15, 1e3, 1e7)
    h4_s4 = bisect(lambda H: radial_ratios(H, 4)[2][3] - 7.07, 1e3, 2e6)
    h4_s2 = bisect(lambda H: radial_ratios(H, 4)[2][1] - 3.03, 1e3, 5e6)
    t2_1, dt2_1, r2_1 = radial_ratios(h2_1, 2)
    t2_5, _, _ = radial_ratios(h2_5, 2)
    _, _, r4_s2 = radial_ratios(h4_s2, 4)
    rk_vac, _ = rk4_radial(h2_1, dt2_1, 2, 1.0, A, drag=False, nsub=1000)
    print(f"  2-step +1%: H={h2_1 / 1e3:.3f}km (T={t2_1:.2f}s, kep-rk4={abs(r2_1[1] - rk_vac[1]):.2e})")
    print(f"  2-step +5%: H={h2_5 / 1e3:.3f}km (T={t2_5:.2f}s)")
    print(f"  4-step s4+1%: H={h4_s4 / 1e3:.3f}km; s2+1%: H={h4_s2 / 1e3:.3f}km (s4={r4_s2[3]:.4f})")
    _, _, rg55 = radial_ratios(55.0, 4)
    t55pb = (vts["Lead"] / G_STD) * math.acosh(math.exp(G_STD * 55.0 / vts["Lead"] ** 2))
    r2_55pb = quad_R(2, G_STD * (t55pb / 4.0) / vts["Lead"])
    print(f"  55m: grav dr2={rg55[1] - 3:+.3e}, lead drag dr2={r2_55pb - 3:+.3e}, ratio={abs(r2_55pb - 3) / abs(rg55[1] - 3):.0f}x")
    mpb40 = spheres[0][1]
    h0 = bisect(lambda h: (RHO_AIR * math.exp(-h / H_SCALE) * CD_SPH * A) / (2 * mpb40) - 1 / (R_E + h), 1e4, 1.5e5)
    print(f"  h0 (dt->0 cancellation): {h0 / 1e3:.3f} km")
    for dtc in (20.0, 40.0, 50.0):
        hs = bisect(lambda H: rk4_radial(H, dtc, 2, mpb40, A, True, 400)[0][1] - 3.0, 4e4, 1.5e5, tol=1e-4)
        rs, h_end = rk4_radial(hs, dtc, 3, mpb40, A, True, 1000)
        rs2, _ = rk4_radial(hs, dtc, 3, mpb40, A, True, 2000)
        rg_c, _ = rk4_radial(hs, dtc, 2, mpb40, A, False, 1000)
        print(
            f"  dt={dtc:.0f}s: H*={hs / 1e3:.3f}km, r2={rs[1]:.6f}, r3={rs[2]:.4f} "
            f"({(rs[2] - 5) / 5 * 100:+.2f}%), vac_dr2={(rg_c[1] - 3) / 3 * 100:+.3f}%, "
            f"h_end={h_end / 1e3:.1f}km, rk_ref={max(abs(a - b) for a, b in zip(rs, rs2)):.1e}"
        )


if __name__ == "__main__":
    main()
