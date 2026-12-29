"""Independent verification of legacy-6d012860f77a:
Larsén, Imberger, and Floors (2026), Wind Energ. Sci. 11, 1853-1869
(DOI: 10.5194/wes-11-1853-2026) and DTU Data archive 10.11583/DTU.30575555.v1.

Pure Python stdlib only. Read-only verification of primary JATS XML files,
all five V11 LUT .m files (1,364,000 TI entries), LUTcoordinate10mV11.m,
and the Mathematica extraction notebook (.nb). Does NOT execute author code.
"""
import hashlib
import math
import os
import re
import sys


def parse_m_num(s):
    s = s.strip()
    if "*^" in s:
        b, e = s.split("*^")
        return float(b) * (10.0 ** int(e))
    return float(s)


def parse_m_list(path):
    txt = open(path, "r", encoding="utf-8", errors="replace").read()
    txt = re.sub(r"\(\*.*?\*\)", "", txt, flags=re.S)
    i = txt.find("{")
    n = len(txt)
    stack, cur, p = [], None, i
    while p < n:
        ch = txt[p]
        if ch in " \t\r\n,":
            p += 1
        elif ch == "{":
            nl = []
            if cur is not None:
                cur.append(nl)
                stack.append(cur)
            cur = nl
            p += 1
        elif ch == "}":
            if not stack:
                return cur
            cur = stack.pop()
            p += 1
        else:
            j = p
            while j < n and txt[j] not in ",{} \t\r\n":
                j += 1
            cur.append(parse_m_num(txt[p:j]))
            p = j
    return cur


def psi_m(zeta, beta_u=16.0):
    if zeta > 0.0:
        return -5.0 * zeta
    if zeta < 0.0:
        x = (1.0 - beta_u * zeta) ** 0.25
        return (
            2.0 * math.log((1.0 + x) / 2.0)
            + math.log((1.0 + x * x) / 2.0)
            - 2.0 * math.atan(x)
            + math.pi / 2.0
        )
    return 0.0


def alpha_ch_fan(u10, cp, ustar):
    a = 0.023 / (1.0568 ** u10)
    b = 0.012 * u10
    return a * ((cp / ustar) ** b)


def solve_ustar_fan_rough(u10, cp, kappa=0.40, g=9.81):
    u = max(0.035 * u10, 1e-4)
    for _ in range(250):
        z0 = alpha_ch_fan(u10, cp, u) * u * u / g
        u_new = kappa * u10 / math.log(10.0 / z0)
        if abs(u_new - u) < 1e-15 * max(1.0, abs(u)):
            u = u_new
            break
        u = u_new
    z0_fan = alpha_ch_fan(u10, cp, u) * u * u / g
    return u, z0_fan


def solve_ustar_coupled(u10, cp, kappa=0.40, nu=1.48e-5, g=9.81):
    u = max(0.035 * u10, 1e-4)
    for _ in range(300):
        z0 = 0.11 * nu / u + alpha_ch_fan(u10, cp, u) * u * u / g
        u_new = kappa * u10 / math.log(10.0 / z0)
        if abs(u_new - u) < 1e-15 * max(1.0, abs(u)):
            u = u_new
            break
        u = u_new
    z0 = 0.11 * nu / u + alpha_ch_fan(u10, cp, u) * u * u / g
    return u, z0


def var_2d(f1=0.000278, f2=10.0, a1=3e-4, a2=3e-11):
    v = 1.5 * a1 * (f1 ** (-2.0 / 3.0)) + 0.5 * a2 * (f1 ** (-2.0))
    if f2 is not None:
        v -= 1.5 * a1 * (f2 ** (-2.0 / 3.0)) + 0.5 * a2 * (f2 ** (-2.0))
    return v


def var_3d_kaimal(z, uN, ustar, alpha, f1=0.000278, f2=10.0):
    c = 102.0 * 1.5 / 33.0
    lo = (1.0 + 33.0 * f1 * z / uN) ** (-2.0 / 3.0)
    hi = 0.0 if f2 is None else (1.0 + 33.0 * f2 * z / uN) ** (-2.0 / 3.0)
    return alpha * c * (ustar ** 2) * (lo - hi)


def alpha_exec(z, uN):
    if z == 10:
        return 1.0
    if z == 50:
        if uN <= 10.0:
            return 0.018 * uN + 0.54
        if uN <= 32.0:
            return 0.02403 * uN + 0.4797
        return 1.24866
    a100 = 0.035 * uN + 0.0372 if uN <= 35.0 else 1.2622
    if z == 100:
        return a100
    if z == 150:
        return (8.0 / 9.0) * a100
    if z == 200:
        return (5.0 / 6.0) * a100
    raise ValueError(z)


def haversine_km(lat1, lon1, lat2, lon2):
    R = 6371.0
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp = math.radians(lat2 - lat1)
    dl = math.radians(lon2 - lon1)
    a = math.sin(dp / 2.0) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2.0) ** 2
    return 2.0 * R * math.asin(math.sqrt(a))


def strip_tags(s):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", s)).strip()


def run(data_dir):
    print("=== 0. FILE SHA-256 ===")
    for fn in sorted(os.listdir(data_dir)):
        p = os.path.join(data_dir, fn)
        if os.path.isfile(p):
            h = hashlib.sha256(open(p, "rb").read()).hexdigest()
            print(f"  {fn}: {os.path.getsize(p)} bytes sha256={h}")

    print("\n=== 1. LOAD COORDINATES & ALL FIVE V11 LUTS ===")
    coords = parse_m_list(os.path.join(data_dir, "coord_10m.m"))
    zeta_grid = [coords[0][0][k][2] for k in range(80)]
    k0 = zeta_grid.index(0.0)
    k1 = zeta_grid.index(1.0)
    k2 = zeta_grid.index(2.0)
    luts = {z: parse_m_list(os.path.join(data_dir, f"lut_{z}m.m")) for z in [10, 50, 100, 150, 200]}
    u10_axis = [luts[10][i][0][1] for i in range(55)]
    cp_axis = [luts[10][0][j][0] for j in range(62)]
    total = sum(len(luts[z][i][j][2]) for z in luts for i in range(55) for j in range(62))
    print(f"  n_u10={len(u10_axis)} [{u10_axis[0]}..{u10_axis[-1]}], n_cp={len(cp_axis)} [{cp_axis[0]}..{cp_axis[-1]}], "
          f"n_zeta={len(zeta_grid)} [{zeta_grid[0]}..{zeta_grid[-1]}], total_TI={total}")
    print(f"  Entry tuple order in LUT file: (cp, u10, TI[80], U_N); neutral zeta=0.0 at k={k0}")

    print("\n=== 2. MACHINE-PRECISION RECONSTRUCTION OF ALL 1,364,000 ENTRIES ===")
    v2d_exec = var_2d(0.000278, 10.0)
    global_max_rel_u = 0.0
    global_max_abs_u = 0.0
    for z in [10, 50, 100, 150, 200]:
        max_rel_u, max_abs_u, max_rel_m, max_rel_un = 0.0, 0.0, 0.0, 0.0
        for i in range(55):
            for j in range(62):
                cp, u10, tis, uN_obs = luts[z][i][j]
                u_fan, z0_fan = solve_ustar_fan_rough(u10, cp, kappa=0.40, g=9.81)
                z0 = 0.11 * 1.81e-5 / u_fan + z0_fan
                ustar = 0.40 * u10 / math.log(10.0 / z0)
                uN_pred = ustar / 0.40 * math.log(z / z0)
                ru = abs(uN_obs - uN_pred) / uN_pred
                if ru > max_rel_u:
                    max_rel_u = ru
                a_e = alpha_exec(z, uN_pred)
                v3d = var_3d_kaimal(z, uN_pred, ustar, a_e, 0.000278, 10.0)
                ti_n = math.sqrt(v2d_exec + v3d) / uN_pred
                ln_zz0 = math.log(z / z0)
                for k, zeta10 in enumerate(zeta_grid):
                    ti_u = ti_n * ln_zz0 / (ln_zz0 - psi_m(zeta10, 15.0))
                    ti_m = ti_n * ln_zz0 / (ln_zz0 - psi_m(zeta10 * (z / 10.0), 15.0))
                    ae = abs(tis[k] - ti_u)
                    re_ = ae / ti_u
                    if ae > max_abs_u:
                        max_abs_u = ae
                    if re_ > max_rel_u:
                        max_rel_u = re_
                    rm = abs(tis[k] - ti_m) / ti_m
                    if rm > max_rel_m:
                        max_rel_m = rm
        global_max_rel_u = max(global_max_rel_u, max_rel_u)
        global_max_abs_u = max(global_max_abs_u, max_abs_u)
        print(f"  z={z:3d}m: uN_rel={max_rel_u:.2e} | unscaled psi_m(10/L) max_rel={max_rel_u:.3e} max_abs={max_abs_u:.3e} | MOST psi_m(z/L) max_rel={max_rel_m:.3e}")
    print(f"  GLOBAL unscaled reconstruction: max_rel={global_max_rel_u:.3e}, max_abs={global_max_abs_u:.3e}")

    # Test beta=15 (printed Eq. 14) vs beta=16 (actually executed)
    cp, u10, tis, uN = luts[10][20][20]
    u_fan, z0_fan = solve_ustar_fan_rough(u10, cp, kappa=0.40, g=9.81)
    z0 = 0.11 * 1.81e-5 / u_fan + z0_fan
    ln_z = math.log(10.0 / z0)
    k_m1 = zeta_grid.index(-1.0)
    obs_m1 = tis[k_m1] / tis[k0]
    p16 = ln_z / (ln_z - psi_m(-1.0, 16.0))
    p15 = ln_z / (ln_z - psi_m(-1.0, 15.0))
    print(f"  Eq.(14) beta check @ z=10m, u10={u10}, cp={cp}, z/L=-1: obs={obs_m1:.12f}, beta=16 diff={abs(obs_m1-p16):.2e}, beta=15 diff={abs(obs_m1-p15):.2e}")

    print("\n=== 3. COUNTEREXAMPLE 1: ELEVATED STABILITY ERRORS & 2D FLOOR VIOLATION ===")
    i10 = u10_axis.index(10.0) if 10.0 in u10_axis else min(range(55), key=lambda i: abs(u10_axis[i] - 10.0))
    j10 = cp_axis.index(10.1) if 10.1 in cp_axis else min(range(62), key=lambda j: abs(cp_axis[j] - 10.0))
    print(f"  Ref cell: u10={u10_axis[i10]}, cp={cp_axis[j10]}")
    for z in [100, 200]:
        cp, u10, tis, uN = luts[z][i10][j10]
        u_fan, z0_fan = solve_ustar_fan_rough(u10, cp, kappa=0.40, g=9.81)
        z0 = 0.11 * 1.81e-5 / u_fan + z0_fan
        ln_zz0 = math.log(z / z0)
        for z10l in [0.05, 0.1, 0.5, 1.0, -0.1, -0.5, -1.0]:
            k = min(range(80), key=lambda kk: abs(zeta_grid[kk] - z10l))
            ti_most = tis[k0] * ln_zz0 / (ln_zz0 - psi_m(zeta_grid[k] * (z / 10.0), 15.0))
            print(f"  z={z:3d}m z10/L={zeta_grid[k]:+5.2f}: LUT={tis[k]:.5f} MOST={ti_most:.5f} err={(tis[k]/ti_most-1)*100:+7.2f}%")

    k3 = zeta_grid.index(3.0)
    ti_01_3 = luts[10][0][0][2][k3]
    sig_u = ti_01_3 * 0.1
    sig_2d = math.sqrt(v2d_exec)
    print(f"  2D floor @ z=10m, U10=0.1, cp=0.1, z/L=+3: TI={ti_01_3:.4f}, implied sigma_U={sig_u:.4f} vs sigma_2D={sig_2d:.4f} ({sig_2d/sig_u:.3f}x below floor)")
    # U_N=9.0, z/L=+3 at z=10m
    i9 = min(range(55), key=lambda i: abs(u10_axis[i] - 9.0))
    cp9, u109, _, _ = luts[10][i9][j10]
    uf9, z0f9 = solve_ustar_fan_rough(u109, cp9, kappa=0.40, g=9.81)
    z09 = 0.11 * 1.81e-5 / uf9 + z0f9
    u_stab9 = u109 * (math.log(10.0 / z09) - psi_m(3.0, 16.0)) / math.log(10.0 / z09)
    print(f"  Wind mis-indexing @ z=10m, U_N={u109}, cp={cp9}, z/L=+3: Eq.(11) actual U={u_stab9:.2f} m/s ({u_stab9/u109:.3f}x U_N)")

    print("\n=== 4. COUNTEREXAMPLE 2: VISCOSITY mu=1.81e-5, UNCOUPLED PASS, SIGN REVERSAL, kappa=0.40 ===")
    nu_imps = []
    neg_lut_u10 = []
    neg_cpl_u10 = []
    for i in range(55):
        u10 = u10_axis[i]
        z0_lut_row, z0_cpl_row = [], []
        ti_lut_row = []
        for j in range(62):
            cp, u10v, tis, uN = luts[10][i][j]
            r = tis[k1] / tis[k2]
            L0 = (10.0 - 5.0 * r) / (r - 1.0)
            z0_obs = 10.0 * math.exp(-L0)
            u_fan, z0_fan = solve_ustar_fan_rough(u10v, cp, kappa=0.40, g=9.81)
            nu_imps.append((z0_obs - z0_fan) * u_fan / 0.11)
            z0_lut_row.append(z0_obs)
            ti_lut_row.append(tis[k0])
            _, z0_c = solve_ustar_coupled(u10v, cp, kappa=0.40, nu=1.48e-5, g=9.81)
            z0_cpl_row.append(z0_c)
        if any(z0_lut_row[j + 1] < z0_lut_row[j] for j in range(61)):
            neg_lut_u10.append(u10)
        if any(z0_cpl_row[j + 1] < z0_cpl_row[j] for j in range(61)):
            neg_cpl_u10.append(u10)
    print(f"  All 3,410 pairs nu_imp: min={min(nu_imps):.10e}, max={max(nu_imps):.10e}, max|nu-1.81e-5|={max(abs(x-1.81e-5) for x in nu_imps):.3e}")
    print(f"  LUT U10 levels with dz0/dcp < 0: {neg_lut_u10} (count={len(neg_lut_u10)})")
    print(f"  Coupled Eq.(17) U10 levels with dz0/dcp < 0: {neg_cpl_u10} (count={len(neg_cpl_u10)})")

    for u_tgt, cp_tgt in [(0.1, 0.1), (1.1, 0.1), (9.0, 10.1), (24.0, 10.1), (45.0, 10.1)]:
        ii = min(range(55), key=lambda i: abs(u10_axis[i] - u_tgt))
        jj = min(range(62), key=lambda j: abs(cp_axis[j] - cp_tgt))
        cp, u10, tis, _ = luts[10][ii][jj]
        uf, z0f = solve_ustar_fan_rough(u10, cp, kappa=0.40, g=9.81)
        z0_l = 0.11 * 1.81e-5 / uf + z0f
        us_l = 0.40 * u10 / math.log(10.0 / z0_l)
        us_c40, z0_c40 = solve_ustar_coupled(u10, cp, kappa=0.40, nu=1.48e-5, g=9.81)
        us_c41, z0_c41 = solve_ustar_coupled(u10, cp, kappa=0.41, nu=1.48e-5, g=9.81)
        ti3_l = math.sqrt(var_3d_kaimal(10.0, u10, us_l, 1.0, 0.000278, 10.0)) / u10
        ti3_c = math.sqrt(var_3d_kaimal(10.0, u10, us_c40, 1.0, 0.000278, 10.0)) / u10
        tit_l = tis[k0]
        tit_41 = math.sqrt(var_2d(1.0 / 3600.0, 10.0) + var_3d_kaimal(10.0, u10, us_c41, 1.0, 1.0 / 3600.0, 10.0)) / u10
        print(f"  u10={u10:4.1f}, cp={cp:4.1f}: z0_LUT/c40={z0_l/z0_c40:.3f}x, TI3D={(ti3_l/ti3_c-1)*100:+6.2f}%, TI_tot(vs k=0.41)={(tit_l/tit_41-1)*100:+6.2f}%")

    print("\n=== 5. COUNTEREXAMPLE 3: APPENDIX B EQ.(B3), 3D VARIANCE INVERSION, FIG. 2(b) ===")
    b2_errs, b3_vals = [], []
    for i in range(55):
        cp, u10, tis, uN = luts[50][i][0]
        uf, z0f = solve_ustar_fan_rough(u10, cp, kappa=0.40, g=9.81)
        z0 = 0.11 * 1.81e-5 / uf + z0f
        us = 0.40 * u10 / math.log(10.0 / z0)
        v3d_obs = (tis[k0] * uN) ** 2 - v2d_exec
        a_obs = v3d_obs / var_3d_kaimal(50.0, uN, us, 1.0, 0.000278, 10.0)
        if 10.0 < uN <= 32.0:
            b2_errs.append(abs(a_obs - (0.02403 * uN + 0.4797)))
        elif uN > 32.0:
            b3_vals.append(a_obs)
    print(f"  50m B2 (0.02403*U_N+0.4797) max_err={max(b2_errs):.3e}")
    print(f"  50m B3 (>32 m/s): max_err from 1.24866={max(abs(a-1.24866) for a in b3_vals):.3e} | printed B3=1.29 vs B2(32)=1.248 (+{(1.29/1.248-1)*100:.2f}%)")
    for z in [100, 150, 200]:
        pts = []
        for i in range(55):
            cp, u10, tis, uN = luts[z][i][0]
            uf, z0f = solve_ustar_fan_rough(u10, cp, kappa=0.40, g=9.81)
            z0 = 0.11 * 1.81e-5 / uf + z0f
            us = 0.40 * u10 / math.log(10.0 / z0)
            a_obs = ((tis[k0] * uN) ** 2 - v2d_exec) / var_3d_kaimal(z, uN, us, 1.0, 0.000278, 10.0)
            pts.append((uN, a_obs))
        lo = [(u, a) for u, a in pts if u <= 35.0]
        hi = [a for u, a in pts if u > 35.0]
        slope = (lo[-1][1] - lo[0][1]) / (lo[-1][0] - lo[0][0])
        icpt = lo[0][1] - slope * lo[0][0]
        print(f"  {z}m alpha_exec: slope={slope:.8f}, intercept={icpt:.8f}, cap={min(hi):.8f}..{max(hi):.8f}")

    i45 = min(range(55), key=lambda i: abs(u10_axis[i] - 45.0))
    j101 = min(range(62), key=lambda j: abs(cp_axis[j] - 10.1))
    v3ds = {}
    for z in [10, 50, 100]:
        cp, u10, tis, uN = luts[z][i45][j101]
        v3ds[z] = (tis[k0] * uN) ** 2 - v2d_exec
    print(f"  High-wind var3D @ U10={u10_axis[i45]}, cp={cp_axis[j101]}: 10m={v3ds[10]:.2f}, 50m={v3ds[50]:.2f}, 100m={v3ds[100]:.2f} (100/10={v3ds[100]/v3ds[10]:.4f}x)")

    uN10 = luts[10][i10][j10][3]
    for z in [50, 100, 150, 200]:
        uNz = luts[z][i10][j10][3]
        plotted = (z / 10.0) ** (-0.44)
        u2_fac = (uNz / uN10) ** 2
        # Check Eq. (2) with U10 replaced by U(z) vs fixed U10
        eq2_fixed = (z / 10.0) ** (-0.44) * (uNz / uN10) ** 2
        ti10 = 0.06 * (1.0 + 0.43 * uN10)
        tiz_uz = 0.06 * (1.0 + 0.43 * uNz) * ((z / 10.0) ** -0.22)
        eq2_uz_ratio = ((tiz_uz * uNz) / (ti10 * uN10)) ** 2
        # Check Eq. (2) with U(z)/10 linear factor: TI_ISO = 0.06*(1+0.43*U_10)*(z/10)^-0.22 (if U_10=U(z))
        # vs 0.06*(1+0.43*(U(z)/10))
        ti10_d = 0.06 * (1.0 + 0.43 * (uN10 / 10.0))
        tiz_d = 0.06 * (1.0 + 0.43 * (uNz / 10.0)) * ((z / 10.0) ** -0.22)
        eq2_d_ratio = ((tiz_d * uNz) / (ti10_d * uN10)) ** 2
        print(f"  Fig.2(b) ISO z={z:3d}m: plotted={plotted:.4f}, U^2 ratio={u2_fac:.2f}x, full Eq.2(U10/10)/plotted={eq2_d_ratio/plotted:.2f}x, Eq.2(U_z)/plotted={eq2_uz_ratio/plotted:.2f}x")

    print("\n=== 6. COUNTEREXAMPLE 4: SWAN C_D, SEC 2.4, 1-H VS 10-MIN CUTOFF ===")
    def cd_p(u):
        x = u / 31.5
        return (0.55 + 2.97 * (x - 1.49 * x * x)) * 1e-3
    def cd_z(u):
        x = u / 31.5
        return (0.55 + 2.97 * x - 1.49 * x * x) * 1e-3
    A, B, C = -2.97 * 1.49, 2.97, 0.55
    u_zero = 31.5 * (-B - math.sqrt(B * B - 4 * A * C)) / (2 * A)
    print(f"  SWAN C_D printed: peak @ {31.5/(2*1.49):.2f} m/s, zero @ {u_zero:.2f} m/s, C_D(31.5)={cd_p(31.5):.3e}")
    print(f"  SWAN C_D Zijlema: peak @ {31.5*2.97/(2*1.49):.2f} m/s ({cd_z(31.5*2.97/(2*1.49)):.3e})")
    v1h = var_2d(1.0 / 3600.0, 10.0)
    v10m = var_2d(1.0 / 600.0, 10.0)
    print(f"  2D variance (f2=10 Hz): 1 h={v1h:.5f}, 10 min={v10m:.5f}, ratio={v1h/v10m:.3f}x")

    print("\n=== 7. COUNTEREXAMPLE 5: TABLE 1 VS JEANS (2024) TABLE 2 (XML VERIFIED) ===")
    w_txt = strip_tags(open(os.path.join(data_dir, "wes-11-1853-2026.xml"), encoding="utf-8").read())
    j_txt = strip_tags(open(os.path.join(data_dir, "wes-9-2001-2024.xml"), encoding="utf-8").read())
    sites = [
        ("Dogger Bank West", (55.0994, 2.7025), (54.8670, 1.8200)),
        ("Dogger Bank East", (54.8670, 1.8200), (55.0994, 2.7025)),
        ("Kentish Flats",    (52.6064, 4.3896), (51.4463, 1.0781)),
        ("Egmond aan Zee",   (51.4463, 1.0781), (52.6064, 4.3896)),
        ("FINO1",            (54.0148, 6.5876), (54.0148, 6.5876)),
        ("FINO2",            (55.0069, 13.1542), (55.0069, 13.1542)),
        ("FINO3",            (55.1950, 7.1583), (55.1950, 7.1583)),
        ("IJmuiden",         (52.8482, 3.4357), (52.8482, 3.4357)),
        ("London Array",     (51.5850, 1.3940), (51.5850, 1.3940)),
        ("Frøya Sletringen", (63.6660, 8.2590), (63.6660, 8.2590)),
        ("Frøya Skipheia",   (63.6680, 8.3270), (63.6680, 8.3270)),
    ]
    exact, swap = 0, 0
    for name, (wla, wlo), (jla, jlo) in sites:
        assert f"({wla:.4f}, {wlo:.4f})" in w_txt, f"Missing in WES XML: {name}"
        assert f"{jla:.4f} {jlo:.4f}" in j_txt, f"Missing in Jeans XML: {name}"
        d = haversine_km(wla, wlo, jla, jlo)
        if d == 0.0:
            exact += 1
        else:
            swap += 1
            print(f"  SWAP {name:18s}: dist={d:.2f} km")
    print(f"  Table 1 vs Jeans Table 2: {exact}/11 exact, {swap}/11 swapped")

    print("\n=== 8. COUNTEREXAMPLE 6: NOTEBOOK AUDIT ===")
    nb = open(os.path.join(data_dir, "notebook.nb"), encoding="utf-8", errors="replace").read()
    print(f"  V10 refs={nb.count('V10')}, V11 refs={nb.count('V11')}")
    print(f"  mean_sector_wind_wave_vars_era5.nc refs={nb.count('mean_sector_wind_wave_vars_era5.nc')}")
    print(f"  frein refs={nb.count('frein')}")
    j01 = min(range(62), key=lambda j: abs(cp_axis[j] - 0.1))
    j306 = min(range(62), key=lambda j: abs(cp_axis[j] - 30.6))
    for z in [50, 100, 150, 200]:
        ul = luts[z][i45][j01][3]
        uh = luts[z][i45][j306][3]
        print(f"  U_N({z:3d}m) @ u10={u10_axis[i45]}: cp={cp_axis[j01]} -> {ul:.3f}, cp={cp_axis[j306]} -> {uh:.3f} (+{(uh/ul-1)*100:.2f}%)")

    print("\n=== DONE: ALL INDEPENDENT CHECKS COMPLETED ===")


if __name__ == "__main__":
    run(sys.argv[1] if len(sys.argv) > 1 else ".")
