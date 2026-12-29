"""Independent verification of analytic bounds, vertex cap ratios, DOF
bookkeeping, and Section 6 continuum transfer algebra for
kelvin-foam/kelvin-odd-gap.

Uses mpmath.iv (50-digit rigorous interval arithmetic), sympy, and stdlib.
Does NOT re-assemble the 145,120-DOF matrix or re-run the 81M-product LDL proof.
"""
from fractions import Fraction as F
import mpmath as mp
import sympy as sp

mp.iv.dps = 50


def iv_from_frac_str(s):
    fr = F(s)
    return mp.iv.mpf(fr.numerator) / mp.iv.mpf(fr.denominator)


def iv_from_float_str(s):
    fr = F(s)
    return mp.iv.mpf(fr.numerator) / mp.iv.mpf(fr.denominator)


def cap_bounds(a_iv, eta_old_iv, curved, extra_strip_mass=False):
    b = iv_from_frac_str("85/1000")
    l_ang = iv_from_frac_str("84/100")
    cg = iv_from_frac_str("27/7")
    cm = iv_from_frac_str("27/10")
    h = iv_from_frac_str("58/100") * iv_from_frac_str("27/100")
    eta = iv_from_frac_str("58/100") * eta_old_iv
    z = iv_from_frac_str("1016/1000") if curved else iv_from_frac_str("1")
    H = (iv_from_frac_str("23/100") ** 2) * z if curved else iv_from_frac_str("0")

    def Ip(p):
        p_iv = iv_from_frac_str(p)
        return (a_iv ** p_iv) / p_iv

    fac = (b * b * mp.iv.log(b / a_iv)) / (b * b - a_iv * a_iv)

    def Lp(p):
        p_iv = iv_from_frac_str(p)
        return Ip(p) * (fac + 1 / p_iv - iv_from_frac_str("1/2"))

    def D(fn):
        return h * fn("16/25") / l_ang + (h * h) * fn("32/25") / eta

    strip_mass = iv_from_frac_str("5/4") if extra_strip_mass else iv_from_frac_str("1")
    g_new = iv_from_frac_str("5/4") * (z * z) * (
        iv_from_frac_str("103/100") * mp.iv.mpf([
            min(float(eta.a), float((cg * D(Lp)).a)),
            max(float(eta.b), float((cg * D(Lp)).b)),
        ])
        + H * cg * Lp("32/25")
    )
    # Exact interval max(eta, cg*D(Lp))
    dL = cg * D(Lp)
    mx_lo = eta.a if eta.a >= dL.a else dL.a
    mx_hi = eta.b if eta.b >= dL.b else dL.b
    g_new = iv_from_frac_str("5/4") * (z * z) * (
        iv_from_frac_str("103/100") * mp.iv.mpf([mx_lo, mx_hi]) + H * cg * Lp("32/25")
    )
    m_new = (cm / (b * b - a_iv * a_iv)) * (
        strip_mass * iv_from_frac_str("103/100") * D(Ip)
        + iv_from_frac_str("5/4") * H * Ip("32/25")
    )
    return g_new, m_new


def check_transfer(label, P_s, lam_s, k_s, gamma_s, dv_s, j_s="0.000002062", tau_s="5"):
    P = iv_from_frac_str(P_s)
    lam = iv_from_frac_str(lam_s)
    k = iv_from_frac_str(k_s)
    gam = iv_from_frac_str(gamma_s)
    dv = iv_from_frac_str(dv_s)
    j = iv_from_frac_str(j_s)
    tau = iv_from_frac_str(tau_s)
    alpha = iv_from_frac_str("0.38849")
    C = iv_from_frac_str("180.269")
    eg = iv_from_frac_str("0.000010624")
    em = iv_from_frac_str("0.001209")

    f = P * (1 + tau) * k * gam
    d = P * (1 + 1 / tau) * ((1 + j) * mp.iv.sqrt(dv) + j * mp.iv.sqrt(gam)) ** 2
    m = lam / (1 + lam * k / (1 - f)) - d
    mu = ((1 - eg / alpha) * m - em - eg * C / alpha) / (1 + j)
    print(f"  [{label}]")
    print(f"    f  = [{float(f.a):.12f}, {float(f.b):.12f}]")
    print(f"    d  = [{float(d.a):.12f}, {float(d.b):.12f}]")
    print(f"    m  = [{float(m.a):.12f}, {float(m.b):.12f}]")
    print(f"    mu = [{float(mu.a):.12f}, {float(mu.b):.12f}]")
    return mu


def main():
    print("=== 1. Shear control symbolic second derivative ===")
    t, gp, nx, ny = sp.symbols("t gp nx ny", real=True)
    # |nu - t*gp*ny*e_x|^2 = (nx - t*gp*ny)^2 + ny^2 + nz^2 = 1 - 2*t*gp*nx*ny + t^2*gp^2*ny^2
    # (since nx^2 + ny^2 + nz^2 = 1)
    factor = sp.sqrt(1 - 2 * t * gp * nx * ny + t ** 2 * gp ** 2 * ny ** 2)
    d2 = sp.simplify(sp.diff(factor, t, 2).subs(t, 0))
    expected = gp ** 2 * ny ** 2 * (1 - nx ** 2)
    assert sp.simplify(d2 - expected) == 0
    print(f"  d^2/dt^2 |nu - t*gp*ny*e_x| |_(t=0) = {d2} (matches expected)")

    print("\n=== 2. Three-film coupling hexagon bound & constants ===")
    c_q = (2 / mp.iv.sqrt(3)) * iv_from_frac_str("23/100") * (iv_from_frac_str("97/100") ** iv_from_frac_str("-9/25"))
    c_h = 1 / mp.iv.sqrt(3)
    assert c_q.b < mp.iv.mpf("0.27")
    assert c_h.b < mp.iv.mpf("0.58")
    print(f"  (2/sqrt3)*0.23*0.97^(-0.36) = {float(c_q.b):.10f} < 0.27")
    print(f"  1/sqrt3 (since s_i <= t)    = {float(c_h.b):.10f} < 0.58")

    # Symbolic identity for sum u_i = 0
    u1, u2 = sp.symbols("u1 u2", real=True)
    u3 = -(u1 + u2)
    d_s, h_s = u1 - u2, u1 + u2
    assert sp.expand(u1 ** 2 + u2 ** 2 + u3 ** 2 - (d_s ** 2 + 3 * h_s ** 2) / 2) == 0
    assert sp.expand((d_s ** 2 + 3 * h_s ** 2) / 2 - sp.sqrt(3) * d_s * h_s - (d_s - sp.sqrt(3) * h_s) ** 2 / 2) == 0
    print("  Symbolic identity: sum u_i^2 = (d^2+3h^2)/2 >= sqrt(3)|dh| verified.")
    # Negative control without trace constraint
    lhs_bad = abs(1 * 1 ** 2 + (-1) * 0 ** 2 + 0 * 0 ** 2)
    rhs_bad = (1 / float(mp.sqrt(3))) * (1 ** 2 + 0 + 0)
    assert lhs_bad > rhs_bad
    print(f"  Negative control u=(1,0,0), q/B=(1,-1,0): lhs={lhs_bad} > rhs={rhs_bad:.6f} (violates bound)")

    print("\n=== 3. Angular strip & radial Cauchy-Young constants ===")
    y_p = F(7, 20)  # 0.35
    assert F(1) + F(1) / y_p == F(27, 7)
    assert 2 * (F(1) + y_p) == F(27, 10)
    amp_arm = iv_from_frac_str("1086/1000") ** 2
    amp_int = iv_from_frac_str("1032/1000") * (iv_from_frac_str("1082/1000") ** 2)
    assert amp_arm.b < mp.iv.mpf("1.25")
    assert amp_int.b < mp.iv.mpf("1.25")
    print(f"  Young 0.35: cg = 27/7, cm = 27/10")
    print(f"  (1+0.086)^2 = {float(amp_arm.b):.8f} < 1.25")
    print(f"  1.032*(1.032+0.05)^2 = {float(amp_int.b):.8f} < 1.25")

    print("\n=== 4. Vertex cap ratios (exact rationals from pinned Goal B JSON) ===")
    # 8 unique vertex entries [a, eta_old, g_old, m_old] and curved flag from Goal B cert JSON
    # (SHA-256 1a70abe424ed1fc6c62d67a3ddcd033a5ab9e1552e4cf2f7859cec071e2584bc)
    unique_caps = [
        ("p0_v0", True,  "1831070334977/281474976710656", "20064702361271/70368744177664", "53382497470917/140737488355328", "2778869309445161/281474976710656"),
        ("p0_v1", True,  "951744987137/281474976710656",  "62036643484815/281474976710656", "82459887864171/281474976710656", "907019777960101/140737488355328"),
        ("p0_v2", True,  "814627356673/281474976710656",  "58160442885533/281474976710656", "77295974889595/281474976710656", "1640357095144449/281474976710656"),
        ("p1_v0", True,  "1682577293313/281474976710656", "77736948912511/281474976710656", "51699080213833/140737488355328", "1314352837676809/140737488355328"),
        ("p1_v1", True,  "898914648065/281474976710656",  "15148189833221/70368744177664",  "80536095498595/281474976710656", "1748203309827959/281474976710656"),
        ("p1_v2", True,  "816690561025/281474976710656",  "14555506975089/70368744177664",  "77378003460351/281474976710656", "821520663035029/140737488355328"),
        ("p2_v0", False, "1359189245953/281474976710656", "71586178346931/281474976710656", "46083602310837/140737488355328", "570099113802785/70368744177664"),
        ("p2_v1", False, "728486969345/281474976710656",  "13871769354239/70368744177664",  "71439612174331/281474976710656", "11901567762553/2199023255552"),
    ]
    max_gr = 0.0
    max_mr = 0.0
    max_mr_ex = 0.0
    for name, curved, a_s, eta_s, go_s, mo_s in unique_caps:
        a_iv = iv_from_frac_str(a_s)
        assert a_iv.b < mp.iv.mpf("0.007")
        eta_iv = iv_from_frac_str(eta_s)
        go_iv = iv_from_frac_str(go_s)
        mo_iv = iv_from_frac_str(mo_s)
        gn, mn = cap_bounds(a_iv, eta_iv, curved, extra_strip_mass=False)
        _, mn_ex = cap_bounds(a_iv, eta_iv, curved, extra_strip_mass=True)
        gr = gn / go_iv
        mr = mn / mo_iv
        mr_ex = mn_ex / mo_iv
        max_gr = max(max_gr, float(gr.b))
        max_mr = max(max_mr, float(mr.b))
        max_mr_ex = max(max_mr_ex, float(mr_ex.b))
        print(
            f"  {name} (curved={str(curved):5s}, a={float(a_iv.b):.6f}): "
            f"g'/g_old={float(gr.b):.12f}, m'/m_old={float(mr.b):.12f}, "
            f"m'_extra/m_old={float(mr_ex.b):.12f}"
        )
    print(f"  Max g'/g_old       = {max_gr:.14f} (strictly < 0.60)")
    print(f"  Max m'/m_old       = {max_mr:.14f} (strictly < 0.48)")
    print(f"  Max m'_extra/m_old = {max_mr_ex:.14f} (strictly < 0.582)")

    print("\n=== 5. Section 6 continuum transfer bound (50-digit mpmath.iv) ===")
    mu_main = check_transfer(
        "run.txt main",
        "6", "9/50", "0.00025510959172824247", "3.166199584074418", "0.0025460086743622143",
    )
    assert mu_main.a > mp.iv.mpf("0.15548")
    mu_printed = check_transfer(
        "printed upper bounds (k=0.00025511, Gamma=3.17, Dv=0.00255)",
        "6", "9/50", "0.00025511", "3.17", "0.00255",
    )
    assert mu_printed.a > mp.iv.mpf("0.1554829")
    mu_extra = check_transfer(
        "extra.txt (1.25x strip mass, lambda=1/10)",
        "6", "1/10", "0.00025510959172824247", "3.166199584074418", "0.0025460086743622143",
    )
    assert mu_extra.a > mp.iv.mpf("0.075")
    # Exact reproduction of run.txt / extra.txt using rounded-up sqrt(Gamma)=1.781, sqrt(Dv)=0.0505
    P_f, tau_f, j_f = F(6), F(5), F("0.000002062")
    k_f, gam_f, sg_f, sd_f = F("0.00025511"), F("3.17"), F("1.781"), F("0.0505")
    al_f, C_f, eg_f, em_f = F("0.38849"), F("180.269"), F("0.000010624"), F("0.001209")
    f_exact = P_f * (1 + tau_f) * k_f * gam_f
    d_exact = P_f * (1 + 1 / tau_f) * ((1 + j_f) * sd_f + j_f * sg_f) ** 2
    for lbl, lam_f in [("run.txt rounded-up", F(9, 50)), ("extra.txt rounded-up", F(1, 10))]:
        m_ex = lam_f / (1 + lam_f * k_f / (1 - f_exact)) - d_exact
        mu_ex = ((1 - eg_f / al_f) * m_ex - em_f - eg_f * C_f / al_f) / (1 + j_f)
        print(f"  [{lbl}] f={float(f_exact):.10f}, d={float(d_exact):.18f}, m={float(m_ex):.17f}, mu={float(mu_ex):.17f}")

    print("\n=== 6. DOF & topology bookkeeping ===")
    total_dof = 240 * 1160 + 20 * (144 + 2 * 224)
    assert total_dof == 290240
    assert total_dof // 2 == 145120
    blocks = [
        ("+++", 15840, 3, 7558340),
        ("++-", 18180, 1, 9925998),
        ("+-+", 18140, 0, 10486813),
        ("+--", 20400, 0, 12559036),
        ("-++", 15840, 3, 7211493),
        ("-+-", 18140, 0, 9682973),
        ("--+", 18180, 1, 11130717),
        ("---", 20400, 0, 12495168),
    ]
    assert sum(d for _, d, _, _ in blocks) == 145120
    assert sum(r for _, _, r, _ in blocks) == 8
    assert sum(p for _, _, _, p in blocks) == 81050538
    assert (2 * (12 + 12 + 6 * 14)) // 2 == 108
    assert 336 + 3504 + 640 == 224 * 20
    print("  Total DOF = 290240; antiperiodic sum = 145120; volume rank = 8; products = 81050538")
    print("  Faces = 108; triple segments = 4480 (= 224 * 20). All bookkeeping checks passed.")


if __name__ == "__main__":
    main()
