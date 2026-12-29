"""Independent verification of CAELIS (Gonzalez et al., 2020) and Ahn et al. (2024).

Pure Python stdlib (fractions.Fraction, math). Does not execute any author scripts
and requires no network access or local repository paths.
"""

from fractions import Fraction as F
import math


def wmo_u95(m):
    return 0.005 + 0.010 / m


def main():
    print("== CE1: Eq. (4) vs Eq. (3) (p. 423) & Lunar Eq. (7)-(8) (p. 425) ==")
    v0 = 10000.0
    m = 2.0
    for lbl, ta, tr, tg in [
        ("340 nm pure Rayleigh", 0.0, 0.70, 0.0),
        ("1640 nm fixed CO2+CH4", 0.05, 0.0012, 0.0087 + 0.0047),
    ]:
        v = v0 * math.exp(-(ta * m + tr * m + tg * m))
        lnr = math.log(v / v0)
        prnt = -(1.0 / m) * (lnr - tr * m - tg * m)
        exact = (1.0 / m) * (-lnr - tr * m - tg * m)
        bias = prnt - exact
        u95 = wmo_u95(m)
        print(f"  {lbl}: exact={exact:.6f}, printed={prnt:.6f}, bias={bias:+.6f} ({bias / u95:.2f}x WMO U95={u95:.3f})")

    ta_q, tr_q, tg_q, m_q = F(1, 10), F(7, 10), F(134, 10000), F(2)
    lr_q = -(ta_q + tr_q + tg_q) * m_q
    diff_q = -(lr_q - tr_q * m_q - tg_q * m_q) / m_q - (-lr_q - tr_q * m_q - tg_q * m_q) / m_q
    print(f"  Exact rational bias check: {diff_q} == {2 * (tr_q + tg_q)} ({float(diff_q):+.6f})")

    e0, gain, i0, ta_m, tr_m, tg_m, mm = 1.93, 4096.0, 3.5e-6, 0.08, 0.145, 0.010, 1.8
    kappa = (v0 / e0) * gain
    vm = kappa * i0 * math.exp(-(ta_m + tr_m + tg_m) * mm)
    ta_eq7 = (math.log(kappa) - math.log(vm / i0) - tg_m * mm - tr_m * mm) / mm
    print(f"  Lunar Eq. (7)+(8) (G=2^12={int(gain)}): true={ta_m:.6f}, eq7={ta_eq7:.6f}, err={abs(ta_eq7 - ta_m):.2e}")

    print("\n== CE2: PWV Eq. (6) (p. 424) vs Eq. (5) (p. 423) & R^-2 omission ==")
    a, b, tr940, ta940 = 0.6, 0.6, 0.011, 0.050
    mw, u0 = 2.0, 1.0
    tw = math.exp(-a * (mw * u0) ** b)
    ln_tw = math.log(tw)
    v940 = v0 * math.exp(-(tr940 + ta940) * mw) * tw
    n2 = -math.log(v940) + math.log(v0) - tr940 * mw - ta940 * mw
    u1_cx = (1.0 / mw) * ((ln_tw / a) ** (1.0 / b))
    print(f"  2a (R=1, mw=2, u=1): Tw={tw:.6f}, num1={ln_tw:+.6f}, num2={n2:+.6f}, u1={u1_cx.real:+.6f}{u1_cx.imag:+.6f}j")

    for lbl, r_au, u_in in [
        ("Perihelion u=1.00", 0.9833, 1.00),
        ("Aphelion   u=1.00", 1.0167, 1.00),
        ("Perihelion u=0.10", 0.9833, 0.10),
        ("Aphelion   u=0.10", 1.0167, 0.10),
    ]:
        tw_i = math.exp(-a * (1.0 * u_in) ** b)
        v_i = v0 * (r_au ** -2) * math.exp(-(tr940 + ta940)) * tw_i
        n_pr = -math.log(v_i) + math.log(v0) - tr940 - ta940
        u_pr = (n_pr / a) ** (1.0 / b)
        print(f"  2b {lbl}: 2ln(R)={2 * math.log(r_au):+.5f}, u_prnt={u_pr:.4f} cm ({(u_pr - u_in) / u_in * 100:+.2f}%)")

    tw_ud = math.exp(-a * (0.008 ** b))
    v_ud = v0 * (0.9833 ** -2) * math.exp(-(tr940 + ta940)) * tw_ud
    n_ud = -math.log(v_ud) + math.log(v0) - tr940 - ta940
    print(f"  2b Ultra-dry u=0.008, R=0.9833: -ln(Tw)={-math.log(tw_ud):.5f}, printed_num={n_ud:+.5f}")

    print("\n== CE4: Fig. 7 extrema & 340 nm SD ==")
    extrema = [
        (340, 3.75e-3, -2.09e-3),
        (440, 2.47e-3, -1.53e-3),
        (500, 1.42e-3, -1.86e-3),
        (870, 7.37e-4, -1.69e-3),
        (1020, 1.01e-3, -2.15e-3),
        (1640, 2.89e-3, -8.86e-4),
    ]
    u95_10 = wmo_u95(10.0)
    print(f"  WMO U95(m=10) = +/-{u95_10:.4f}; all inside: {all(max(abs(mx), abs(mn)) < u95_10 for _, mx, mn in extrema)}")

    print("\n== CE5: Fig. 9 confusion matrix (p. 430) ==")
    c00, c01, c10, c11 = 138521, 261, 75, 121824
    tot = c00 + c01 + c10 + c11
    r0, r1 = c00 + c01, c10 + c11
    col1 = c01 + c11
    print(f"  N={tot}, Row0(Clouds)={r0}: {c00 / r0 * 100:.4f}% / {c01 / r0 * 100:.4f}%")
    print(f"  Row1(CloudFree)={r1}: {c10 / r1 * 100:.4f}% / {c11 / r1 * 100:.4f}%")
    print(f"  Main-diag agreement: {c00 + c11}/{tot} = {(c00 + c11) / tot * 100:.4f}%")
    print(f"  Anti-diag (literal prose): {c01 + c10}/{tot} = {(c01 + c10) / tot * 100:.4f}%")
    print(f"  Precision CF: {c11}/{col1} = {c11 / col1 * 100:.4f}%; Recall CF: {c11}/{r1} = {c11 / r1 * 100:.4f}%")

    print("\n== CE6: Pressure N, smoothness stopping rule & passing controls ==")
    print(f"  Fig. 3a N=171689 vs '>180000': shortfall={180000 - 171689} ({(171689 - 180000) / 180000 * 100:.2f}%)")
    print(f"  Implied mean P from y=1.003x-2.700 & mu=+0.07: {(0.07 + 2.700) / 0.003:.1f} hPa")
    dis = [
        (npot, nrem)
        for npot in range(1, 40)
        for nrem in range(0, npot + 1)
        if ((nrem < 3) or (10 * nrem < npot)) != ((100 * nrem < 3 * npot) or (10 * nrem < npot))
    ]
    print(f"  Bullet1 vs Bullet2 disagree on {len(dis)} pairs, integer n_pot range=[{min(p for p, _ in dis)}, {max(p for p, _ in dis)}]")
    print(f"  ln(1500) = {math.log(1500):.4f}")
    print(f"  Rayleigh 340 nm dP=1-2 hPa: {0.70 / 1013.25:.6f} to {0.70 * 2 / 1013.25:.6f}")

    print("\n== Paired: Ahn et al. (2024) Eqs. (25)-(26) ==")
    def f1(x):
        return F(83, 1000) - F(171, 1000) * x + F(1174, 1000) * x ** 2 - F(348, 1000) * x ** 3

    def f2(x):
        return -F(977, 1000) + F(2505, 1000) * x - F(615, 1000) * x ** 2 + F(75, 1000) * x ** 3

    xl = F(16, 10)
    print(f"  Splice x=1.6: left={float(f1(xl)):.6f}, right={float(f2(xl)):.6f}, jump={float(f2(xl) - f1(xl)):+.6f} ({f2(xl) - f1(xl)})")
    print(f"  f1(0)={float(f1(F(0))):.6f}, f1(0.075)={float(f1(F(75, 1000))):.6f}")
    print(f"  Max scaled-int product: 100000*7000={100000 * 7000} < 2^32={2 ** 32}")


if __name__ == "__main__":
    main()
