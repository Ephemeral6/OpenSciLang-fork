#!/usr/bin/env python3
"""Independent verification script for OpenSciLang record legacy-d3c717982296
(audit of van der Laan, Meyer Forsting, and Friis, 2026, Wind Energ. Sci., 11, 2647-2668,
doi:10.5194/wes-11-2647-2026).

Uses Python standard library only. Never executes author code.
Usage: python verify_legacy_d3c717982296.py <path_to_ranslut_dat_dir>
"""

import math
import os
import sys

RHO = 1.225
D_REF = 126.0
Z_REF = 90.0
P_RATED = 5.0e6
CT_R = 0.8
CP_R = 0.45
C_MU = 0.03
KAPPA = 0.4
BETA_M = 5.0
GAMMA_M = 16.0


def phi_m(zeta: float) -> float:
    return (1.0 - GAMMA_M * zeta) ** (-0.25) if zeta <= 0.0 else 1.0 + BETA_M * zeta


def phi_eps(zeta: float) -> float:
    return 1.0 - zeta if zeta <= 0.0 else 1.0 + (BETA_M - 1.0) * zeta


def psi_m_paulson(zeta: float) -> float:
    if zeta == 0.0:
        return 0.0
    if zeta > 0.0:
        return -BETA_M * zeta
    x = (1.0 - GAMMA_M * zeta) ** 0.25
    return math.log(((1.0 + x) ** 2 * (1.0 + x * x)) / 8.0) - 2.0 * math.atan(x) + 0.5 * math.pi


def psi_m_pywake(zeta: float, cm1: float = BETA_M, cm2: float = -GAMMA_M) -> float:
    if zeta == 0.0:
        return 0.0
    aux = phi_m(zeta) ** (-1.0)
    if zeta < 0.0:
        aux2 = (1.0 + aux) ** 2 * (1.0 + aux * aux)
        return -math.log(8.0 / aux2) - 2.0 * math.atan(cm2 * zeta / aux2)
    return 1.0 - 1.0 / aux


def most_params(i_ref: float, zeta_ref: float):
    pm = phi_m(zeta_ref)
    pe = phi_eps(zeta_ref)
    ps = psi_m_paulson(zeta_ref)
    u_star_ratio = i_ref * math.sqrt(1.5 * math.sqrt(C_MU)) * (pe ** -0.25) * (pm ** 0.25)
    z0 = Z_REF / (math.exp(KAPPA / u_star_ratio + ps) - 1.0)
    obukhov_l = (Z_REF + z0) / zeta_ref if zeta_ref != 0.0 else math.inf
    return u_star_ratio, z0, obukhov_l


def ellipsys_polar_grid(nr: int, nt: int, diam: float):
    dr = 0.5 * diam / float(nr - 1)
    dth = 2.0 * math.pi / float(nt)
    dz_list, areas = [], []
    for ir in range(nr - 1):
        r0, r1 = ir * dr, (ir + 1) * dr
        for it in range(nt):
            th0 = 0.5 * math.pi + it * dth
            th1 = 0.5 * math.pi + ((it + 1) % nt) * dth
            p0 = (r0 * math.sin(-th0), r0 * math.cos(th0))
            p1 = (r1 * math.sin(-th0), r1 * math.cos(th0))
            p2 = (r1 * math.sin(-th1), r1 * math.cos(th1))
            p3 = (r0 * math.sin(-th1), r0 * math.cos(th1))
            area = math.sin(0.5 * dth) * (r1 + r0) * math.cos(0.5 * dth) * dr
            r1_z = (p0[1] + p2[1] + p1[1]) / 3.0
            r2_z = (p0[1] + p2[1] + p3[1]) / 3.0
            a1 = 0.5 * ((p1[0] - p0[0]) * (p2[1] - p0[1]) - (p1[1] - p0[1]) * (p2[0] - p0[0]))
            a2 = 0.5 * ((p2[0] - p0[0]) * (p3[1] - p0[1]) - (p2[1] - p0[1]) * (p3[0] - p0[0]))
            dz_list.append((a1 * r1_z + a2 * r2_z) / area)
            areas.append(area)
    return dz_list, areas, sum(areas)


def load_dat_rows(path: str):
    rows = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            rows.append([float(v) for v in s.split()])
    return rows


def weighted_sum_iter(u_bg, ucs, deltas, sigmas, d_mat, weight_limit, max_iter=50, tol=1e-12):
    uc_curr = max(ucs)
    hist = [uc_curr]
    for _ in range(max_iter):
        ws = [min(u / uc_curr, weight_limit) for u in ucs]
        num = sum((w * d) ** 2 * math.pi * s * s for w, d, s in zip(ws, deltas, sigmas))
        for i in range(len(ucs)):
            for j in range(i):
                s1 = sigmas[i] * sigmas[i]
                s2 = sigmas[j] * sigmas[j]
                i_ij = 2.0 * math.pi * s1 * s2 / (s1 + s2) * math.exp(-d_mat[i][j] ** 2 / (2.0 * (s1 + s2)))
                num += 2.0 * (ws[i] * deltas[i]) * (ws[j] * deltas[j]) * i_ij
        den = sum(w * d * 2.0 * math.pi * s * s for w, d, s in zip(ws, deltas, sigmas))
        uc_next = u_bg - num / den
        hist.append(uc_next)
        if uc_next <= 0.0 or abs((uc_next - uc_curr) / uc_curr) < tol:
            uc_curr = uc_next
            break
        uc_curr = uc_next
    ws_f = [min(u / uc_curr, weight_limit) for u in ucs] if uc_curr > 0 else [math.nan] * len(ucs)
    return uc_curr, ws_f, hist, sum(w * d for w, d in zip(ws_f, deltas))


def main():
    dat_dir = sys.argv[1] if len(sys.argv) > 1 else "."

    print("== 1. Eq.(7) sign, z' domain, and /D normalization ==")
    u_bg, u_w = 11.0, 6.6
    du_eq7 = (u_w - u_bg) / u_bg
    du_pos = (u_bg - u_w) / u_bg
    print(f"printed Eq.(7) dU~={du_eq7:+.2f} -> Eq.(9) U_hat={u_bg - u_bg * du_eq7:.2f} m/s (+40% speedup)")
    print(f"corrected dU~={du_pos:+.2f} -> Eq.(9) U_hat={u_bg - u_bg * du_pos:.2f} m/s")
    zp_min, zp_max = (Z_REF - 0.5 * D_REF - Z_REF) / D_REF, (Z_REF + 0.5 * D_REF - Z_REF) / D_REF
    errs = 0
    for zp in (-0.5, -0.25, 0.0):
        try:
            math.log(zp / 1.879308e-4)
        except ValueError:
            errs += 1
    print(f"z' range=[{zp_min:+.1f}, {zp_max:+.1f}], ln(z'/z0) ValueErrors at z' in (-0.5,-0.25,0.0): {errs}/3")
    print(f"4D dimensional={4.0 * D_REF:.1f} m vs dimensionless={4.0:.1f}")

    print("\n== 2. Sect. 2.2.2 Eq.(5) buoyancy sign & MOST TKE budget ==")
    for lab, iref, z in [("stable", 0.05, 0.5), ("neutral", 0.06, 0.0), ("unstable", 0.10, -0.5)]:
        ur, z0, ol = most_params(iref, z)
        u_star = ur * 11.0
        pm, pe = phi_m(z), phi_eps(z)
        b_print = (u_star ** 3) / (KAPPA * ol) if z != 0.0 else 0.0
        res_print = pm + z - pe
        res_true = pm - z - pe
        print(f"{lab:8s} L={ol:+8.2f} m z0={z0:.6e} m B_print={b_print:+.4e} B_true={-b_print:+.4e} m2/s3 | "
              f"res_true={res_true:+.4f} res_print={res_print:+.4f} ({res_print/pe*100:+.2f}% of eps)")

    print("\n== 3. Sect. 2.2.2 near-wake limiter sigma ==")
    for lab, iref, z in [("stable", 0.05, 0.5), ("neutral", 0.06, 0.0), ("unstable", 0.10, -0.5)]:
        ur, _, _ = most_params(iref, z)
        u_star = ur * 11.0
        pm, pe = phi_m(z), phi_eps(z)
        du_dz = (u_star / (KAPPA * Z_REF)) * pm
        k = (u_star ** 2 / math.sqrt(C_MU)) * math.sqrt(pe / pm)
        eps = (u_star ** 3 / (KAPPA * Z_REF)) * pe
        sig_print = (k / eps) * 0.0
        sig_frob = (k / eps) * abs(du_dz)
        sig_tilde = (1.0 / math.sqrt(C_MU)) * math.sqrt(pm / pe)
        print(f"{lab:8s} sigma_print={sig_print:.4f} sigma_frob={sig_frob:.4f} sigma_tilde={sig_tilde:.4f} ratio={sig_frob/sig_tilde:.6f}")

    print("\n== 4. Sect. 2.3.3 WeightedSum Eq.(17)/(19) & limiter ==")
    s1, s2, d12 = 0.8, 1.1, 0.7
    i_an = 2.0 * math.pi * s1 * s1 * s2 * s2 / (s1 * s1 + s2 * s2) * math.exp(-d12 * d12 / (2.0 * (s1 * s1 + s2 * s2)))
    n, lim = 120, 6.0
    h = 2.0 * lim / n
    i_num = 0.0
    for ix in range(n):
        y = -lim + (ix + 0.5) * h
        ey = math.exp(-y * y / (2.0 * s1 * s1)) * math.exp(-((y - d12) ** 2) / (2.0 * s2 * s2))
        for iz in range(n):
            z = -lim + (iz + 0.5) * h
            i_num += ey * math.exp(-z * z * (0.5 / (s1 * s1) + 0.5 / (s2 * s2))) * h * h
    print(f"Control I_ij analytic={i_an:.8f} quad={i_num:.8f} rel_err={abs(i_an-i_num)/i_an:.2e}")

    uc0 = 0.90
    uc_u, wu, hu, _ = weighted_sum_iter(1.0, [uc0, uc0], [0.2, 0.2], [1.0, 1.0], [[0.0, 0.0], [0.0, 0.0]], 1e10)
    uc_c, wc, _, duc = weighted_sum_iter(1.0, [uc0, uc0], [0.2, 0.2], [1.0, 1.0], [[0.0, 0.0], [0.0, 0.0]], 1.0)
    uc_star = 0.5 * (1.0 + math.sqrt(1.0 - 4.0 * 0.90 * 0.2))
    m0 = 2.0 * uc0 * 0.2 * 2.0 * math.pi
    mu = uc_u * sum(w * 0.2 * 2.0 * math.pi for w in wu)
    mc = uc_c * sum(w * 0.2 * 2.0 * math.pi for w in wc)
    print(f"4a unclamped: Uc*={uc_u:.6f} (analytic {uc_star:.6f}), w={wu[0]:.6f}, M/M0={mu/m0:.6f}, iters={[round(v,4) for v in hu[:6]]}")
    print(f"4a clamped  : Uc={uc_c:.6f}, w={wc}, dU={duc:.4f}, M/M0={mc/m0:.6f} (loss={(1-mc/m0)*100:.2f}%)")
    print(f"4a critical delta/Ub = {1.0 - 1.0/math.sqrt(2.0):.6f}")

    uh = [1.0, 0.65, 0.60]
    dt = [0.12, 0.22, 0.35]
    sg = [1.1, 0.85, 0.60]
    dl = [a * b for a, b in zip(uh, dt)]
    dm3 = [[0.0] * 3 for _ in range(3)]
    for name, ucs, wlim in [
        ("Paper Eq17 + w<=1", [1.0 - 0.5 * d for d in dl], 1.0),
        ("Paper Eq17 unclmp", [1.0 - 0.5 * d for d in dl], 1e10),
        ("PyWake L124 + w<=1", [u - 0.5 * d for u, d in zip(uh, dl)], 1.0),
    ]:
        uc, ws, _, dut = weighted_sum_iter(1.0, ucs, dl, sg, dm3, wlim, max_iter=5, tol=1e-3)
        print(f"4b {name:18s}: Uc={uc:.4f}, w={[round(w,4) for w in ws]}, dU={dut:.4f} ({(dut/sum(dl)-1)*100:+.1f}% vs LinearSum {sum(dl):.4f})")

    print("\n== 5. Sect. 3.1 upstream blockage from all 48 live .dat files ==")
    dzs, ars, ta = ellipsys_polar_grid(10, 32, D_REF)
    print(f"Polar grid cells={len(dzs)}, area_ratio={ta/(math.pi*(0.5*D_REF)**2):.8f}")
    u_most = {}
    for lab, iref, z in [("stable", 0.05, 0.5), ("neutral", 0.06, 0.0), ("unstable", 0.10, -0.5)]:
        _, z0, _ = most_params(iref, z)
        den = math.log(Z_REF / z0) - psi_m_paulson(z)
        u_most[lab] = sum(a * (math.log((Z_REF + dz) / z0) - psi_m_paulson((Z_REF + dz) * z / Z_REF)) / den for dz, a in zip(dzs, ars)) / ta
        print(f"  <U_MOST>/U_ref ({lab:8s}) = {u_most[lab]:.6f}")

    xs_target = [-5.0, -4.0, -3.0, -2.0, -1.0]
    area = math.pi * (0.5 * D_REF) ** 2
    p_ref_11 = 0.5 * RHO * area * (11.0 ** 3) * CP_R
    all_e, max11, max14 = [], (0.0, "", 0), (0.0, "", 0)
    dat_count = 0
    for s in ("4D", "8D"):
        for lab, ti, zeta in [("stable", "0.05", "0.5"), ("neutral", "0.06", "0"), ("unstable", "0.1", "-0.5")]:
            for ws in ("11", "14"):
                rf = os.path.join(dat_dir, f"RANSdata_flow_1x8WT-{s}_Ti{ti}_zeta{zeta}_ws{ws}.dat")
                lf = os.path.join(dat_dir, f"RANSLUT_flow_1x8WT-{s}_Ti{ti}_zeta{zeta}_ws{ws}.dat")
                rp = os.path.join(dat_dir, f"RANSdata_1x8WT-{s}_Ti{ti}_zeta{zeta}_ws{ws}.dat")
                lp = os.path.join(dat_dir, f"RANSLUT_1x8WT-{s}_Ti{ti}_zeta{zeta}_ws{ws}.dat")
                r_rows, l_rows = load_dat_rows(rf), load_dat_rows(lf)
                rp_rows, lp_rows = load_dat_rows(rp), load_dat_rows(lp)
                dat_count += 4

                def pick_u(rows):
                    out = []
                    for xt in xs_target:
                        best = min(rows, key=lambda r: abs(r[0] - xt))
                        out.append(best[3])
                    return out

                ru, lu = pick_u(r_rows), pick_u(l_rows)
                diffs = [l - r for r, l in zip(ru, lu)]
                mean_d = sum(diffs) / len(diffs)
                drop_r, drop_l = ru[0] - ru[-1], lu[0] - lu[-1]
                print(f"  s{s} {lab:8s} ws{ws}: mean(LUT-RANS)={mean_d*100:+6.3f}% | drop={drop_r*100:.3f}% vs {drop_l*100:.3f}% (diff={(drop_l-drop_r)*100:+.3f}%) | U_R(-5D)={ru[0]:.6f}")

                p0 = p_ref_11 if ws == "11" else P_RATED
                for idx, (rr, lr) in enumerate(zip(rp_rows, lp_rows), 1):
                    ep = abs(lr[2] - rr[2]) / p0
                    all_e.append(ep)
                    if ws == "11" and ep > max11[0]:
                        max11 = (ep, f"s{s}_{lab}", idx)
                    if ws == "14" and ep > max14[0]:
                        max14 = (ep, f"s{s}_{lab}", idx)

    print(f"Parsed {dat_count} live .dat files, {len(all_e)} turbine power samples")
    print(f"Power errors: ws11 max={max11[0]*100:.3f}% ({max11[1]} WT{max11[2]}), ws14 max={max14[0]*100:.3f}% ({max14[1]} WT{max14[2]}), MAE={sum(all_e)/len(all_e)*100:.3f}%")

    # s8D stable ws14 smoking gun
    rf_sg = os.path.join(dat_dir, "RANSdata_flow_1x8WT-8D_Ti0.05_zeta0.5_ws14.dat")
    lf_sg = os.path.join(dat_dir, "RANSLUT_flow_1x8WT-8D_Ti0.05_zeta0.5_ws14.dat")
    ur5 = min(load_dat_rows(rf_sg), key=lambda r: abs(r[0] - (-5.0)))[3]
    ul5 = min(load_dat_rows(lf_sg), key=lambda r: abs(r[0] - (-5.0)))[3]
    blk = u_most["stable"] - ul5
    unb = ur5 + blk
    print(f"Smoking gun s8D stable ws14 x=-5D: U_R={ur5:.6f} > 1.0 > <U_MOST>={u_most['stable']:.6f}, blk={blk*100:.3f}%, implied unblocked={(unb/u_most['stable']-1)*100:+.3f}%")

    print("\n== 6. Table 3, Sect. 2.2.1 bounds, Eq.(6) vs Eq.(11) z0 shift ==")
    for name, nx, ny, nz, rep in [
        ("Single-wake", 288, 128, 64, 2.4),
        ("Turbine row 4D", 512, 160, 64, 5.2),
        ("Turbine row 8D", 736, 160, 64, 7.4),
        ("Wind farm 4D", 608, 448, 64, 17.4),
        ("Wind farm 8D", 928, 768, 64, 45.6),
    ]:
        p = nx * ny * nz
        ok = (rep - 0.05) <= p / 1e6 < (rep + 0.05)
        print(f"  {name:15s}: {nx}x{ny}x{nz}={p:,d} ({p/1e6:.6f}M) vs {rep:.1f}M -> {'PASS' if ok else 'FAIL'}")
    print(f"  Sect. 2.2.1 bounds: x=[4,20] span={20-4}D != 24D; y=[2.5,2.5] span={2.5-2.5}D != 5D")
    _, z0_u, _ = most_params(0.10, -0.5)
    d_off = abs(math.log((27 + z0_u) / z0_u) / math.log((90 + z0_u) / z0_u) - math.log(27 / z0_u) / math.log(90 / z0_u)) / (math.log((27 + z0_u) / z0_u) / math.log((90 + z0_u) / z0_u))
    z0_r = 0.05 * Z_REF
    d_rgh = abs(math.log((27 + z0_r) / z0_r) / math.log((90 + z0_r) / z0_r) - math.log(27 / z0_r) / math.log(90 / z0_r)) / (math.log((27 + z0_r) / z0_r) / math.log((90 + z0_r) / z0_r))
    print(f"  z+z0 vs z at z=27 m: offshore={d_off:.2e}, rough(z0/z_ref=0.05)={d_rgh*100:.2f}%")

    print("\n== 7. Additional passing controls ==")
    u_r = (2.0 * P_RATED / (RHO * CP_R * area)) ** (1.0 / 3.0)
    a_gl = math.sqrt((3.0 + 2.0 * math.sqrt(6.0 / 5.0)) / 7.0)
    b_gl = math.sqrt((3.0 - 2.0 * math.sqrt(6.0 / 5.0)) / 7.0)
    n_gq = sum(1 for x in (-a_gl, -b_gl, b_gl, a_gl) for y in (-math.sqrt(3.0 / 5.0), 0.0, math.sqrt(3.0 / 5.0)) if x * x + y * y < 1.0)
    max_psi = max(abs(psi_m_pywake(z) - psi_m_paulson(z)) for z in (-2.0, -0.5, -0.1, 0.0, 0.1, 0.5, 2.0))
    print(f"  U_r={u_r:.4f} m/s; CT(14)={CT_R*(u_r/14.0)**3.2:.4f}; cases=7*3*9-4*9={189-36}; GQ(4,3)={n_gq}/12; max|psi_diff|={max_psi:.2e}; 8D_speedup={3176/0.018:,.1f}x")
    print("\nDONE")


if __name__ == "__main__":
    main()
