#!/usr/bin/env python3
"""Independent pure-stdlib verification of poro-LEFM scaling, tip stress Eq. (F1),
and poro-VEVP source-code / unit / postprocessing defects in Li, Davis, Pusok,
and Katz (2025), Geosci. Model Dev. 18, 6219-6238 (doi:10.5194/gmd-18-6219-2025)
and Zenodo v1.0.0 (doi:10.5281/zenodo.14238175, YuanLiAC/poroVEVP commit 2e2dc6e).

Written independently from primary equations and read-only source inspection.
Zero third-party dependencies; author code is never executed.
"""

from fractions import Fraction
import math


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


# Dimensional algebra using (M, L, T) exponents
def d_mul(a, b):
    return tuple(x + y for x, y in zip(a, b))


def d_div(a, b):
    return tuple(x - y for x, y in zip(a, b))


def d_pow(a, p):
    return tuple(x * p for x in a)


def d_str(d):
    parts = []
    for name, exp in zip(("M", "L", "T"), d):
        if exp != 0:
            parts.append(name if exp == 1 else f"{name}^{exp}")
    return " ".join(parts) if parts else "1"


L = (Fraction(0), Fraction(1), Fraction(0))
T = (Fraction(0), Fraction(0), Fraction(1))
PA = (Fraction(1), Fraction(-1), Fraction(-2))
RATE = (Fraction(0), Fraction(0), Fraction(-1))
VISC = d_div(PA, RATE)
DRHOG = d_div(PA, L)
VEL = d_div(L, T)
KC_DIM = d_mul(PA, d_pow(L, Fraction(1, 2)))

# Reference constants from Table 1 / worker.py / PoroDyke_GMD.ipynb
SEC_YR = 3600.0 * 24.0 * 365.0
DRHO_G = (3000.0 - 2500.0) * 9.8
G_REF = 5.0e9
Z_REF = 10.0e9
NU = 0.5
GNU = G_REF / (1.0 - NU)  # 10 GPa
H_CELL = 40.0
COH = 5.0e6
SIG_T = 1.25e6
THETA = math.pi / 6.0
ETA_K = 1.0e10
KA_REF = 10.0
EPS_ANIS = 0.05


def solve_linear(a, b):
    n = len(b)
    m = [a[i][:] + [b[i]] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(m[r][col]))
        m[col], m[piv] = m[piv], m[col]
        pv = m[col][col]
        require(abs(pv) > 1e-30, f"singular matrix at {col}")
        rc = m[col]
        for r in range(col + 1, n):
            fac = m[r][col] / pv
            if fac != 0.0:
                rr = m[r]
                for c in range(col, n + 1):
                    rr[c] -= fac * rc[c]
    x = [0.0] * n
    for r in range(n - 1, -1, -1):
        rr = m[r]
        x[r] = (rr[n] - sum(rr[c] * x[c] for c in range(r + 1, n))) / rr[r]
    return x


def solve_roper_lister(kc_code, n=120, drmax=0.1, itmax=25, xtol=1e-8):
    """Solve dp/dz = y^-2 - 1 with p(z) = -(1/pi) int_0^inf (dy/dxi)/(xi-z) dxi
    and tip asymptote p(-r) ~ -kc_code / sqrt(r), y(z) ~ 2*kc_code*sqrt(z).
    """
    rmax = 1.0 - drmax
    th = [i * (0.5 * math.pi * rmax) / n for i in range(n + 1)]
    zp = [math.tan(t) for t in th]
    z = [v * v for v in zp]

    bb = [1.0] * (n + 1)
    for i in range(1, n, 2):
        bb[i] = 4.0
    for i in range(2, n, 2):
        bb[i] = 2.0
    bn = (rmax / 3.0) / n

    kz = [[0.0] * (n + 1) for _ in range(n + 1)]
    for i in range(n + 1):
        zi, zpi = z[i], zp[i]
        row = kz[i]
        for j in range(1, n):
            if i == j:
                row[j] = -2.0 * zpi
            else:
                zpj = zp[j]
                row[j] = (zi / zpj - zpj) * math.log(abs((zpj + zpi) / (zpj - zpi))) - 2.0 * zpi
        row[0] = 0.0
        row[n] = -4.0 * zpi

    r1 = [0.0] + [1.0 / (z[i] * (z[i] + 1.0)) for i in range(1, n + 1)]
    xn = [-1.0] * (n + 1)
    mres = 1e30
    nit = 0

    for it in range(itmax):
        y = [0.0] * (n + 1)
        for i in range(1, n + 1):
            rk = kz[i]
            y[i] = bn * sum(rk[j] * bb[j] * xn[j] for j in range(n + 1))

        res = [0.0] * (n + 1)
        res[0] = xn[0] - (2.0 * kc_code) ** (-2)
        for i in range(1, n + 1):
            res[i] = xn[i] * r1[i] - (y[i] ** (-2) - 1.0)
        res[n] = 2.0 * bn * sum(bb[j] * xn[j] for j in range(n + 1)) + kc_code

        jac = [[0.0] * (n + 1) for _ in range(n + 1)]
        jac[0][0] = 1.0
        for i in range(1, n):
            fac = 2.0 * bn * (y[i] ** (-3))
            rk, rj = kz[i], jac[i]
            for j in range(n + 1):
                rj[j] = fac * rk[j] * bb[j]
            rj[i] += r1[i]
        for j in range(n + 1):
            jac[n][j] = 2.0 * bn * bb[j]

        dx = solve_linear(jac, res)
        xn = [xn[j] - dx[j] for j in range(n + 1)]
        mres = max(abs(r) for r in res)
        nit = it + 1
        if max(abs(d) for d in dx) < xtol:
            break

    y = [0.0] * (n + 1)
    for i in range(1, n + 1):
        rk = kz[i]
        y[i] = bn * sum(rk[j] * bb[j] * xn[j] for j in range(n + 1))
    return z, y, mres, nit


def interp_y(z_arr, y_arr, zs_km, phi0, z_km):
    zt = z_km / zs_km
    for k in range(len(z_arr) - 1):
        if z_arr[k] <= zt <= z_arr[k + 1]:
            w = (zt - z_arr[k]) / (z_arr[k + 1] - z_arr[k])
            return (y_arr[k] + w * (y_arr[k + 1] - y_arr[k])) * phi0
    return y_arr[-1] * phi0


def head_len_km(z_arr, y_arr, zs_km, thresh=0.05):
    for k in range(len(z_arr) - 1, 0, -1):
        if abs(y_arr[k] - 1.0) > thresh:
            return z_arr[k] * zs_km
    return 0.0


def test_1_poro_lefm():
    print("=== 1. Poro-LEFM Scaling (Eqs. 2-3, A7-A13, Fig. 4e) ===")
    dim_L = d_pow(d_div(d_mul(PA, L), DRHOG), Fraction(1, 2))
    dim_P = d_pow(d_mul(d_mul(PA, L), DRHOG), Fraction(1, 2))
    dim_K = d_mul(d_pow(d_mul(PA, L), Fraction(3, 4)), d_pow(DRHOG, Fraction(1, 4)))
    require(dim_L == L and dim_P == PA and dim_K == KC_DIM, "Eq. A9 dimensions")
    print(f"  Control [Eq. A9 dims]: L*={d_str(dim_L)}, P*={d_str(dim_P)}, K*={d_str(dim_K)}")

    phi0_t = 0.1225
    l_a9 = math.sqrt(GNU * H_CELL * phi0_t / DRHO_G)
    p_a9 = math.sqrt(GNU * H_CELL * phi0_t * DRHO_G)
    pref_sub = (GNU * H_CELL * phi0_t / (2.0 * math.pi)) / (p_a9 * l_a9)
    pref_a11 = 1.0 / math.pi
    require(abs(pref_a11 / pref_sub - 2.0) < 1e-14, "2x factor")
    sqrt_pi = math.sqrt(math.pi)
    print(f"  Eq.(A7)+(A9) prefactor = {pref_sub:.6f} vs Eq.(A11) = {pref_a11:.6f} (ratio {pref_a11/pref_sub:.6f}x)")
    print(f"  Eq.(3)/(A8) vs Irwin Eq.(F1): missing sqrt(pi) = {sqrt_pi:.6f} (+{(sqrt_pi-1)*100:.2f}%)")

    # Lister (1990) digitized CSV maxima (from repo csv/ListerK{1,1p5,2}.csv)
    for k_l, csv_m in [(1.0, 1.382428), (1.5, 1.616456), (2.0, 2.017483)]:
        _, y, res, nit = solve_roper_lister(k_l / math.sqrt(2.0), n=120)
        ym = max(y)
        err_pct = (ym / csv_m - 1.0) * 100.0
        require(res < 1e-8 and abs(err_pct) < 1.5, f"Lister K={k_l} control")
        print(f"  Control Lister K={k_l:3.1f}: num_max={ym:.4f} vs csv_max={csv_m:.4f} ({err_pct:+.2f}%), it={nit}, res={res:.2e}")

    # Fig. 4e PoroFrac_scale vs exact physical LEFM
    ls_len = GNU / DRHO_G
    cases = [
        ("ref (ka=10)",    505.5894259544793,  0.41025361),
        ("ka=100",         339.3708790340629,  0.50299250),
        ("etaK=1e17 Pa s", 1083.8670712598498, 0.68425686),
    ]
    for label, kc_mpa, kca_nb in cases:
        ks_nb = (kc_mpa * 1e6) / kca_nb
        phi0 = ((ks_nb * (ls_len ** 0.25) / (GNU * math.sqrt(2.0))) ** (4.0 / 3.0)) / H_CELL
        zs_bug = math.sqrt(phi0 * H_CELL * ls_len) / 1e3
        zs_ex = zs_bug / math.sqrt(2.0)
        k_ex = kca_nb * (2.0 ** 0.75) / sqrt_pi
        zb, yb, rb, _ = solve_roper_lister(kca_nb, n=120)
        ze, ye, re_, _ = solve_roper_lister(k_ex, n=120)
        require(max(rb, re_) < 1e-8, "Fig. 4e residual")
        ib, ie = yb.index(max(yb)), ye.index(max(ye))
        p1b, p1e = interp_y(zb, yb, zs_bug, phi0, 1.0), interp_y(ze, ye, zs_ex, phi0, 1.0)
        print(
            f"  {label:15s} (phi0={phi0:.4f}): zs bug={zs_bug:.3f} ex={zs_ex:.3f} km ({zs_bug/zs_ex:.4f}x) | "
            f"peak bug={zb[ib]*zs_bug:.3f} ex={ze[ie]*zs_ex:.3f} km | "
            f"head(>5%) bug={head_len_km(zb,yb,zs_bug):.2f} ex={head_len_km(ze,ye,zs_ex):.2f} km | "
            f"phi(1km) bug={p1b:.4f} ex={p1e:.4f} ({(p1b/p1e-1)*100:+.2f}%)"
        )
    print(f"  Effective near-tip Kc / Kc = sqrt(pi)/2 = {sqrt_pi/2:.6f} ({(sqrt_pi/2-1)*100:+.2f}%)")
    print(f"  Note: K_code^bug / K_code^exact = sqrt(pi) / 2^(3/4) = {sqrt_pi / (2**0.75):.6f}")


def test_2_eq_f1():
    print("\n=== 2. Mode-I Tip Stress Tensor Eq. (F1) vs Fig. 5 ===")
    g, nu = 1.0, 0.3
    kap = 3.0 - 4.0 * nu
    lam = 2.0 * g * nu / (1.0 - 2.0 * nu)

    def u_vert(x, z):
        r = math.hypot(x, z)
        th = math.atan2(-x, z)  # CCW from +z toward -x (Fig. 5a)
        p = math.sqrt(r / (2.0 * math.pi)) / (2.0 * g)
        u_par = p * math.cos(0.5 * th) * (kap - 1.0 + 2.0 * math.sin(0.5 * th) ** 2)
        u_perp = p * math.sin(0.5 * th) * (kap + 1.0 - 2.0 * math.cos(0.5 * th) ** 2)
        return -u_perp, u_par

    def field(x, z, swapped, flip_xz, cw=False):
        r = math.hypot(x, z)
        th = math.atan2(x, z) if cw else math.atan2(-x, z)
        c, s = math.cos(0.5 * th), math.sin(0.5 * th)
        s3, c3 = math.sin(1.5 * th), math.cos(1.5 * th)
        p = 1.0 / math.sqrt(2.0 * math.pi * r)
        sm, sp = p * c * (1.0 - s * s3), p * c * (1.0 + s * s3)
        sx = p * s * c * c3
        if flip_xz:
            sx = -sx
        return (sm, sp, sx) if swapped else (sp, sm, sx)

    h = 1e-6
    mhooke = 0.0
    for td in (0, 30, 60, 90, 120, -30, -60):
        th = math.radians(td)
        x, z = -math.sin(th), math.cos(th)
        uxp, uzp = u_vert(x + h, z)
        uxm, uzm = u_vert(x - h, z)
        uxzp, uzzp = u_vert(x, z + h)
        uxzm, uzzm = u_vert(x, z - h)
        exx = (uxp - uxm) / (2 * h)
        ezz = (uzzp - uzzm) / (2 * h)
        exz = 0.5 * ((uxzp - uxzm) / (2 * h) + (uzp - uzm) / (2 * h))
        sxx_h = (lam + 2 * g) * exx + lam * ezz
        szz_h = (lam + 2 * g) * ezz + lam * exx
        sxz_h = 2 * g * exz
        se = field(x, z, False, True, False)
        mhooke = max(mhooke, abs(sxx_h - se[0]), abs(szz_h - se[1]), abs(sxz_h - se[2]))
    require(mhooke < 1e-9, f"Hooke error {mhooke}")

    def mdiv(swapped, flip_xz, cw):
        md = 0.0
        for td in (20, 45, 75, 120, -45):
            th = math.radians(td)
            x, z = (math.sin(th), math.cos(th)) if cw else (-math.sin(th), math.cos(th))
            sxxp, _, sxzp = field(x + h, z, swapped, flip_xz, cw)
            sxxm, _, sxzm = field(x - h, z, swapped, flip_xz, cw)
            _, szzp, sxz_zp = field(x, z + h, swapped, flip_xz, cw)
            _, szzm, sxz_zm = field(x, z - h, swapped, flip_xz, cw)
            md = max(md, abs((sxxp - sxxm) / (2 * h) + (sxz_zp - sxz_zm) / (2 * h)),
                     abs((sxzp - sxzm) / (2 * h) + (szzp - szzm) / (2 * h)))
        return md

    d_exact = mdiv(False, True, False)
    d_pr_ccw = mdiv(True, False, False)
    d_pr_cw = mdiv(True, False, True)
    d_unswap_ccw = mdiv(False, False, False)
    require(d_exact < 1e-9 and d_pr_ccw > 0.39 and d_pr_cw > 0.44 and d_unswap_ccw > 0.57, "Navier checks")

    x60, z60 = -math.sin(math.pi / 3), math.cos(math.pi / 3)
    p60 = field(x60, z60, True, False, False)
    e60 = field(x60, z60, False, True, False)
    print(f"  Control Hooke max err = {mhooke:.2e}; exact div(sigma) = {d_exact:.2e}")
    print(f"  Printed Eq.(F1) at th=+60 deg: sxx err={(p60[0]/e60[0]-1)*100:+.2f}%, szz err={(p60[1]/e60[1]-1)*100:+.2f}%, ratio inv={(e60[0]/e60[1])/(p60[0]/p60[1]):.1f}x")
    print(f"  max|div(sigma)|: printed CCW={d_pr_ccw:.4f}, printed CW={d_pr_cw:.4f}, unswapped+sxz CCW={d_unswap_ccw:.4f}")
    x30, z30 = -math.sin(math.pi / 6), math.cos(math.pi / 6)
    print(f"  th=+30 deg CCW: printed sxz={field(x30,z30,True,False,False)[2]:+.4f} vs exact={field(x30,z30,False,True,False)[2]:+.4f}")


def test_3_evpv_anisotropy():
    print("\n=== 3. paper_porodyke.c evpv/evpxz Bug & Eq. (12) ===")
    print(f"  Exact [C^K] = {d_str(d_div(PA, VISC))} vs coded [(dP-pct)/divp] = {d_str(d_div(PA, RATE))}")
    es_load = 1e-3 / SEC_YR
    tau_ref = 1e23 * es_load
    zve = (Z_REF / tau_ref) * 5e-4
    divp = 5e-11 / es_load
    rat = zve / divp
    print(f"  worker.py scaling (dt=0.5 yr, C'=5e-11 s^-1): evpv_code/C^K = {rat:.3e} ({1/rat:.2e}x too small)")

    for beta in (0.0, 0.25, 0.50, 0.75, 0.90, 1.00):
        rt = 1.0 / (1.0 + beta) - 0.5
        zt = beta / (1.0 + beta) - 0.5
        kxt = KA_REF / (1.0 + (KA_REF - 1.0) * math.exp(rt / EPS_ANIS))
        kzt = KA_REF / (1.0 + (KA_REF - 1.0) * math.exp(zt / EPS_ANIS))
        ct = 1.0 + beta
        exb = (1.0 - ct / 3.0) + rat * ct / 3.0
        ezb = (beta - ct / 3.0) + rat * ct / 3.0
        rb = exb / (exb + ezb) - 0.5
        zb = ezb / (exb + ezb) - 0.5
        kxb = KA_REF / (1.0 + (KA_REF - 1.0) * math.exp(rb / EPS_ANIS))
        kzb = KA_REF / (1.0 + (KA_REF - 1.0) * math.exp(zb / EPS_ANIS))
        if beta < 1.0:
            require(abs(rb / rt - 3.0) < 1e-4, f"3x tripling at beta={beta}")
        else:
            require(abs(kxt - 1.0) < 1e-12 and abs(kxb - 1.0) < 1e-12, "isotropic control")
        print(f"  beta={beta:4.2f}: rxx {rt:+.4f}->{rb:+.4f} | kxx {kxt:.3e}->{kxb:.3e} | kzz {kzt:.4f}->{kzb:.4f} ({(kzb/kzt-1)*100:+.2f}%)")
    print("  lines 1524 & 1601: evpxz = etaR*exzp + evpv/3 != 0 when exzp = 0 (I_xz != 0)")


def test_4_plane_strain_yy():
    print("\n=== 4. 2D Plane-Strain / 3D Deviatoric (coeff_iso=1/3) Omitted yy ===")
    cases = [
        ("Control pure shear",     1.0, -1.0, 0.0),
        ("Control simple shear",   0.0,  0.0, 1.0),
        ("1D dyke opening (1,0)",  1.0,  0.0, 0.0),
        ("Mixed dilation (1,0.5)", 1.0,  0.5, 0.0),
        ("Isotropic (1,1)",        1.0,  1.0, 0.0),
    ]
    for lbl, exx, ezz, exz in cases:
        cd = exx + ezz
        px, pz, py = exx - cd / 3.0, ezz - cd / 3.0, -cd / 3.0
        e3 = math.sqrt(0.5 * (px * px + py * py + pz * pz) + exz * exz)
        ec = math.sqrt(0.5 * (px * px + pz * pz) + exz * exz)
        w3 = px * px + pz * pz + py * py + 2.0 * exz * exz
        wc = px * px + pz * pz + 2.0 * exz * exz
        require(abs((px * exx + pz * ezz + 2.0 * exz * exz) - w3) < 1e-14, "work identity")
        print(f"  {lbl:24s}: eII err={(ec/e3-1)*100:+6.2f}% | w_dev err={(wc/w3-1)*100:+6.2f}%")

    a1 = COH * math.cos(THETA) - SIG_T * math.sin(THETA)
    tau_1d = a1 / math.sqrt(2.0)
    dp_1d = (math.sqrt(tau_1d ** 2 + a1 ** 2) - COH * math.cos(THETA)) / math.sin(THETA)
    ws = (tau_1d ** 2) / math.sqrt(tau_1d ** 2 + a1 ** 2)
    wd = -dp_1d * math.sin(THETA)
    tot_err = -((1.0 / 6.0) * ws) / (ws + wd)
    print(f"  Exact 1D yield state (tau_II={tau_1d/1e6:.3f} MPa, dP={dp_1d/1e6:+.3f} MPa): total w^K err={tot_err*100:+.2f}%")


def vevp_newton(c, ct, ap, phi, eve, zve, evp, xp, tol=1e-8, nmax=25, fix_abs=False):
    sp, cp = math.sin(phi), math.cos(phi)
    a0 = c * cp - ct * sp
    a1 = c * cp + ap * sp
    a2 = (zve * sp * sp + evp) / eve
    a3 = a1 + xp[1] * sp
    a4 = a0 * (a2 + 1.0) - a3 - a2 * xp[0]

    def rf(x0, x1, x2):
        return math.sqrt(x0 * x0 + a0 * a0) - (a1 + x1 * sp) - evp * x2

    if rf(xp[0], xp[1], 0.0) <= 0.0:
        return (xp[0], xp[1], 0.0), 0, 0.0, 0.0

    a6 = a2 + 1.0
    xn = 0.5 * (-a4 + math.sqrt(a4 * a4 + 4.0 * a0 * a2 * a6 * xp[0])) / a6
    xns = xn / xp[0]
    a0s = a0 / xp[0]
    a3s = a3 / a2

    def ft(x):
        aa = math.sqrt(x * x + a0s * a0s)
        return aa / x - (1.0 / a2 + 1.0) * aa + a3s / xp[0]

    def dft(x):
        aa = math.sqrt(x * x + a0s * a0s)
        return (1.0 / aa - aa / (x * x)) - (1.0 / a2 + 1.0) * x / aa

    f = ft(xns)
    dx = 1e40
    ii = 0
    dx1 = 0.0
    while abs(f) > tol and ((abs(dx) / xns > tol) if fix_abs else (dx / xns > tol)) and ii < nmax:
        dx = -f / dft(xns)
        while abs(dx) > abs(xns):
            dx *= 0.5
        if ii == 0:
            dx1 = dx
        xns += dx
        f = ft(xns)
        ii += 1

    tau = xns * xp[0]
    aa = math.sqrt(tau * tau + a0 * a0)
    dp = xp[1] + (zve / eve) * (aa * xp[0] / tau - aa) * sp
    lam = (aa * xp[0] / tau - aa) / eve
    return (tau, dp, lam), ii, rf(tau, dp, lam), dx1


def test_5_newton_and_ancillary():
    print("\n=== 5. vevp-hyper.c Line 110 & Ancillary Unit/Code Checks ===")
    es_load = 1e-3 / SEC_YR
    tref = (1e23 * es_load) / 1e6
    c1, ct = 5.0 / tref, 1.25 / tref
    eve = (5000.0 / tref) * 5e-4
    zve = (10000.0 / tref) * 5e-4
    evp = ETA_K / 1e23

    states = [
        ("Control comp (15,+5)",  15.0,  5.0),
        ("Mod tensile (10,-20)",  10.0, -20.0),
        ("Flip tensile (15,-25)", 15.0, -25.0),
        ("Strong tens (20,-30)",  20.0, -30.0),
        ("High tensile (50,-50)", 50.0, -50.0),
    ]
    for lbl, tt, dt in states:
        xp = (tt / tref, dt / tref)
        sb, ib, rfb, dx1 = vevp_newton(c1, ct, 0.0, THETA, eve, zve, evp, xp, fix_abs=False)
        sf, ifx, rff, _ = vevp_newton(c1, ct, 0.0, THETA, eve, zve, evp, xp, fix_abs=True)
        fb, ff = rfb * tref, rff * tref
        require(abs(ff) < 1e-7, f"fixed Newton {lbl}")
        print(
            f"  {lbl:22s}: it={ib} vs {ifx} (dx1={dx1:+.3e}) | F_bug={fb:+.4f} MPa ({fb/1.25*100:+.1f}% sig_t) | "
            f"tau err={(sb[0]/sf[0]-1)*100:+.2f}% | dP bug={sb[1]*tref:+.4f} fix={sf[1]*tref:+.4f} MPa"
        )

    # Fig 4 caption unit check
    w_loc = d_mul(PA, RATE)
    w_glob = d_mul(w_loc, d_pow(L, Fraction(2)))
    g_cap = d_div(w_loc, VEL)
    g_ex = d_div(w_glob, VEL)
    wg0 = 3.0878774085789162
    vt0 = 7.619047619047617 / SEC_YR
    g0 = wg0 / vt0
    kc0 = math.sqrt(2.0 * G_REF * g0 / (1.0 - NU))
    print(f"  Fig. 4 caption [W0^K]=Pa s^-1 -> [G]={d_str(g_cap)} vs exact [G]={d_str(g_ex)}; G0={g0/1e6:.3f} MPa m, Kc0={kc0/1e6:.2f} MPa m^1/2")

    # Harmonic mean bug
    print(f"  Harmonic bug (uniform phi): face=0.5*phi (phi^3 ratio={0.5**3:.3f}), vertex=0.25*phi")

    # utility.ipynb effective_toughness
    e_comp = 9.0 * G_REF * Z_REF / (3.0 * Z_REF + G_REF)
    kc_rat = math.sqrt(e_comp / (2.0 * GNU))
    print(f"  effective_toughness: E={e_comp/1e9:.3f} GPa (nu=2/7) vs 4G=20 GPa -> Kc bias={(kc_rat-1)*100:+.2f}%")

    # Fig 4a/4b archived notebook outputs
    ws = (3.0878774085789162, 3.2541837209122986, 3.485232665957818, 3.741425343658066)
    vs = (7.619047619047617, 17.820895522388056, 41.666666666666664, 97.5609756097561)
    dec = [(ws[i + 1] / ws[i] - 1.0) * 100.0 for i in range(3)]
    print(
        f"  Fig. 4a/4b (ka=10..10^4): W^K +{(ws[-1]/ws[0]-1)*100:.2f}% "
        f"(decades: {', '.join(f'+{x:.2f}%' for x in dec)}); "
        f"vt {vs[-1]/vs[0]:.3f}x (exp={math.log10(vs[-1]/vs[0])/3:.4f})"
    )


def main():
    test_1_poro_lefm()
    test_2_eq_f1()
    test_3_evpv_anisotropy()
    test_4_plane_strain_yy()
    test_5_newton_and_ancillary()
    print("\nALL INDEPENDENT CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
