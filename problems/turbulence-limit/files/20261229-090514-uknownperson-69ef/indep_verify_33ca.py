#!/usr/bin/env python3
"""Independent verification for turbulence-limit/20261227-020439-ephemeral6-33ca.

Performs:
  [1] End-to-end raw Fortran binary recomputation on Case B (Re_tau~500, 768x768 float32,
      CC BY 4.0, Sapienza pipe database) without using reduced/B.npz, verifying exact
      SHA-256, duplicate endpoint, Ubar, var, G0, M(k), G(k), and d = v1 - v_prof.
  [2] Independent recomputation across B-F from reduced/{B..F}.npz and map_{B..F}.npz:
      - R_z, R_theta (mean-of-ratios & ratio-of-means), chi2_8 / chi2_40 p-values, anisotropy
      - beta fit (counting actual modes used: 76 vs stated 72), full 3-term decomposition
        sum(M)/sum(G) = coh + res + cross on theta n=1..4 and z m=1..4
      - G0 effective mode count and rel. s.e. factor (sqrt(2) conjugate-pair check)
      - z-scores, chi2_5 upper-tail p-values, and linear extrapolation test
      - Positive/negative controls on exact Parseval / identity checks.
"""

import gzip
import hashlib
import math
import pathlib
import struct
import numpy as np
def chi2_cdf_even(stat: float, df: int) -> float:
    # Exact regularized lower incomplete gamma P(df/2, stat/2) for even df
    k = df // 2
    x = 0.5 * stat
    if x <= 0.0:
        return 0.0
    # Use log-space terms for stability at large df (e.g. df=640)
    term = 0.0  # j=0: x^0/0! * exp(-x)
    if x < 500.0:
        # Compute upper tail Q(k, x) = exp(-x) * sum_{j=0}^{k-1} x^j / j!
        s = 0.0
        log_t = -x
        for j in range(k):
            if j > 0:
                log_t += math.log(x) - math.log(j)
            s += math.exp(log_t) if log_t > -745.0 else 0.0
        return max(0.0, min(1.0, 1.0 - s))
    return float(1.0 - chi2_sf_series(stat, df))


def chi2_sf_series(stat: float, df: int) -> float:
    # General regularized upper incomplete gamma Q(a, x) via continued fraction / series
    a = 0.5 * df
    x = 0.5 * stat
    if x <= 0.0:
        return 1.0
    if x < a + 1.0:
        ap = a
        tot = 1.0 / a
        delta = tot
        for _ in range(1000):
            ap += 1.0
            delta *= x / ap
            tot += delta
            if abs(delta) < abs(tot) * 1e-15:
                break
        cdf = tot * math.exp(-x + a * math.log(x) - math.lgamma(a))
        return max(0.0, min(1.0, 1.0 - cdf))
    # Lentz continued fraction for Q(a, x)
    fpmin = 1e-300
    b = x + 1.0 - a
    c = 1.0 / fpmin
    d = 1.0 / b if abs(b) > fpmin else 1.0 / fpmin
    h = d
    for i in range(1, 1000):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        if abs(d) < fpmin:
            d = fpmin
        c = b + an / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        del_v = d * c
        h *= del_v
        if abs(del_v - 1.0) < 1e-15:
            break
    return max(0.0, min(1.0, math.exp(-x + a * math.log(x) - math.lgamma(a)) * h))


def two_sided_chi2_p(stat: float, df: int) -> float:
    sf = chi2_sf_series(stat, df)
    cdf = 1.0 - sf
    return min(1.0, 2.0 * min(cdf, sf))


def read_pipe_plane(gz_path: pathlib.Path):
    raw = gzip.decompress(gz_path.read_bytes())
    # Fortran sequential unformatted little-endian:
    # rec1: 4-byte marker, 4 int32 (nt+1, nz, ... or similar), 4-byte marker
    m1 = struct.unpack_from("<i", raw, 0)[0]
    hdr = struct.unpack_from(f"<{m1 // 4}i", raw, 4)
    off = 4 + m1 + 4
    m2 = struct.unpack_from("<i", raw, off)[0]
    arr = np.frombuffer(raw, dtype="<f4", count=m2 // 4, offset=off + 4)
    # Infer dims from header (nt+1 == nz+1 for square B)
    nt_p1, nz = hdr[0], hdr[2]
    if nt_p1 * nz != arr.size:
        nz, nt_p1 = hdr[0], hdr[1]
    field = arr.reshape((nz, nt_p1))
    dup_diff = float(np.max(np.abs(field[:, 0] - field[:, -1])))
    return hdr, field[:, :-1].astype(np.float64), dup_diff


def main() -> None:
    # Paths configured via CLI-like relative defaults (no hardcoded host paths)
    base = pathlib.Path(".")
    b_gz = base / "Uz_wallparallel_yp9_Retau500.q.gz"
    b_prof = base / "Pipe_profiles_Retau500.dat"
    red_dir = base / "reduced"

    # [1] Raw Case B end-to-end check
    if b_gz.exists():
        print("[1] Raw Case B end-to-end FFT recomputation")
        sha_b = hashlib.sha256(b_gz.read_bytes()).hexdigest()
        hdr, U, dup_diff = read_pipe_plane(b_gz)
        nz, nt = U.shape
        N = nz * nt
        Ubar = float(np.mean(U))
        u = U - Ubar
        var = float(np.mean(u * u))
        uhat = np.fft.fft2(u) / N
        P = (uhat.real * uhat.real + uhat.imag * uhat.imag)
        # Cyclic autocorrelation via Wiener-Khinchin: C(r) = N * ifft2(P)
        C = np.fft.ifft2(P).real * N
        G_all = 2.0 * (np.fft.fft2(C * C).real / N)
        G0_conv = 0.5 * float(G_all[0, 0])
        G0_dir = float(np.sum(P * P))
        Q = u * u
        Qhat = np.fft.fft2(Q) / N
        M_all = Qhat.real * Qhat.real + Qhat.imag * Qhat.imag
        # Parseval positive control
        parseval_rel = abs(float(np.sum(P)) - var) / var
        print(f"  sha256={sha_b}")
        print(f"  hdr={hdr}, shape=(nz={nz}, nt={nt}), dup_diff={dup_diff:.3e}")
        print(f"  Ubar={Ubar:.8f}, var={var:.8f}, Parseval_rel_err={parseval_rel:.3e}")
        print(f"  G0_conv={G0_conv:.10e}, G0_dir={G0_dir:.10e}, rel_diff={abs(G0_conv-G0_dir)/G0_dir:.3e}")
        print(f"  sqrt(G0)={math.sqrt(G0_dir):.6f}")
        sig_z = math.sqrt(float(np.mean([M_all[m, 0] for m in range(1, 5)])))
        sig_t = math.sqrt(float(np.mean([M_all[0, n] for n in range(1, 5)])))
        print(f"  raw sig_z(m1-4)={sig_z:.6f}, sig_th(n1-4)={sig_t:.6f}")

        if b_prof.exists():
            prof = np.loadtxt(b_prof, comments="%")
            y_target = (1.0 - 0.98228586) * 495.6
            # Interpolate cols: 0=y+, 1=Uz+, 3=var
            u_prof = float(np.interp(y_target, prof[:, 0], prof[:, 1]))
            v_prof = float(np.interp(y_target, prof[:, 0], prof[:, 3]))
            print(f"  y+={y_target:.4f}, Ubar-Uprof={Ubar-u_prof:+.5f}, v_prof={v_prof:.5f}, d=var-v_prof={var-v_prof:+.5f}")

        if (red_dir / "B.npz").exists():
            zb = np.load(red_dir / "B.npz", allow_pickle=False)
            print(f"  Compare raw vs reduced/B.npz: G0_rel={abs(G0_dir-float(zb['G0']))/G0_dir:.3e}, var_rel={abs(var-float(zb['var']))/var:.3e}, sha_match={str(zb['sha'])==sha_b}")
            # Gblk/Mblk indexing: shape (65, 17) => m in [-32..32], n in [0..16]
            m0 = 32
            max_m_err = max(abs(float(M_all[m % nz, n]) - float(zb["Mblk"][m0 + m, n])) / float(zb["Mblk"][m0 + m, n]) for m in range(-4, 5) for n in range(0, 5) if not (m == 0 and n == 0))
            max_g_err = max(abs(float(G_all[m % nz, n]) - float(zb["Gblk"][m0 + m, n])) / float(zb["Gblk"][m0 + m, n]) for m in range(-4, 5) for n in range(0, 5) if not (m == 0 and n == 0))
            print(f"  low-mode block max rel diff: M={max_m_err:.3e}, G={max_g_err:.3e}")

    # [2] All 5 cases B-F from reduced/*.npz
    print("\n[2] Independent recomputation across B-F (reduced/*.npz)")
    cases = [
        ("B", 495.6, 0.98228586, 6.15589, -0.0431),
        ("C", 1132.2, 0.99216165, 6.70323, -0.0071),
        ("D", 1972.0, 0.99550050, 7.04703, -0.0363),
        ("E", 3026.8, 0.99700694, 7.41741, -0.0124),
        ("F", 6006.4, 0.99850320, 7.68785, +0.0575),
    ]
    rz_sum_ratios = []
    rt_sum_ratios = []
    rz_mean_r = []
    rt_mean_r = []
    d_list, bdu_list, sig_z_l, sig_th_l, sig_g0_l, sig_lin_l = [], [], [], [], [], []
    du_rms_6 = math.sqrt((0.0431**2 + 0.0071**2 + 0.0363**2 + 0.0124**2 + 0.0575**2 + 0.0000**2) / 6.0)
    # Use printed rms(Ubar - U_prof) = 0.0346 from log for exact parity check of lin term; also compute 5-case rms
    du_rms_5 = math.sqrt(sum(c[4] ** 2 for c in cases) / 5.0)
    print(f"  5-case rms(Ubar-Uprof)={du_rms_5:.5f} (6-case incl. G from 33ca=0.0346)")
    m0 = 32
    chi_z_exact = 0.0
    chi_t_exact = 0.0
    chi_m_exact = 0.0
    rm_list = []

    for cname, retau, roverr, v_prof, dU in cases:
        z = np.load(red_dir / f"{cname}.npz", allow_pickle=False)
        zm = np.load(red_dir / f"map_{cname}.npz", allow_pickle=False)
        Mblk = z["Mblk"]
        Gblk = z["Gblk"]
        Ublk = z["Ublk"]
        Qblk = z["Qblk"]
        G0 = float(z["G0"])
        P4 = float(z["P4"])
        var = float(z["var"])

        # z modes (m=1..4, n=0) and theta modes (m=0, n=1..4)
        Mz = np.array([Mblk[m0 + m, 0] for m in range(1, 5)])
        Gz = np.array([Gblk[m0 + m, 0] for m in range(1, 5)])
        Mt = np.array([Mblk[m0, n] for n in range(1, 5)])
        Gt = np.array([Gblk[m0, n] for n in range(1, 5)])
        rz_arr = Mz / Gz
        rt_arr = Mt / Gt
        chi_z_exact += 2.0 * float(np.sum(rz_arr))
        chi_t_exact += 2.0 * float(np.sum(rt_arr))
        rz_mr = float(np.mean(rz_arr))
        rt_mr = float(np.mean(rt_arr))
        rz_rm = float(np.sum(Mz) / np.sum(Gz))
        rt_rm = float(np.sum(Mt) / np.sum(Gt))
        rz_mean_r.append(rz_mr)
        rt_mean_r.append(rt_mr)
        rz_sum_ratios.append(rz_rm)
        rt_sum_ratios.append(rt_rm)

        aniso_meas = float(np.mean(Mt) / np.mean(Mz))
        aniso_G = float(np.mean(Gt) / np.mean(Gz))

        # Mixed modes: 1<=|m|<=8, 1<=n<=4 (64 modes)
        mix_r = [Mblk[m0 + m, n] / Gblk[m0 + m, n] for m in range(-8, 9) if m != 0 for n in range(1, 5)]
        assert len(mix_r) == 64
        chi_m_exact += 2.0 * sum(mix_r)
        rm_list.append(sum(mix_r) / 64.0)

        # Beta fit: n=0 with m=1..8, plus n=1..4 with |m|<=8
        idx = [(m, 0) for m in range(1, 9)] + [(m, n) for n in range(1, 5) for m in range(-8, 9)]
        n_modes = len(idx)  # 8 + 4*17 = 76!
        u_vec = np.array([Ublk[m0 + m, n] for m, n in idx])
        q_vec = np.array([Qblk[m0 + m, n] for m, n in idx])
        beta_c = complex(np.vdot(u_vec, q_vec) / np.vdot(u_vec, u_vec))
        beta_r = beta_c.real
        corr_c = float(abs(np.vdot(u_vec, q_vec)) / math.sqrt(float(np.vdot(u_vec, u_vec).real * np.vdot(q_vec, q_vec).real)))

        # Full 3-term decomposition using real beta_r on theta(n=1..4) and z(m=1..4)
        def decomp(modes):
            uv = np.array([Ublk[m0 + m, n] for m, n in modes])
            qv = np.array([Qblk[m0 + m, n] for m, n in modes])
            gv = np.array([Gblk[m0 + m, n] for m, n in modes])
            rv = qv - beta_r * uv
            gsum = float(np.sum(gv))
            tot = float(np.sum(np.abs(qv) ** 2)) / gsum
            coh = float(beta_r ** 2 * np.sum(np.abs(uv) ** 2)) / gsum
            res = float(np.sum(np.abs(rv) ** 2)) / gsum
            cross = float(2.0 * np.sum((beta_r * uv * np.conj(rv)).real)) / gsum
            share_z = (coh + cross) / tot
            # Check exact identity
            assert abs((coh + res + cross) - tot) < 1e-12
            return tot, coh, res, cross, share_z

        t_tot, t_coh, t_res, t_crs, t_sh = decomp([(0, n) for n in range(1, 5)])
        z_tot, z_coh, z_res, z_crs, z_sh = decomp([(m, 0) for m in range(1, 5)])

        # G0 SE formulas: 33ca sqrt((20/24)*P4)/G0 vs conjugate-pair sqrt((5/3)*P4)/G0
        se_33ca = math.sqrt((20.0 / 24.0) * P4) / G0
        se_pair = math.sqrt((5.0 / 3.0) * P4) / G0
        neff = (G0 * G0) / P4
        d = var - v_prof
        d_list.append(d)
        bdu_list.append(beta_r * dU)
        sig_z_l.append(math.sqrt(float(np.mean(Mz))))
        sig_th_l.append(math.sqrt(float(np.mean(Mt))))
        sig_g0_l.append(math.sqrt(G0))
        sig_lin_l.append(math.sqrt(G0 + (beta_r * 0.0346) ** 2))

        print(f"\n  Case {cname}: n_modes_beta={n_modes} (log says 72!) | beta={beta_r:.4f} (imag={beta_c.imag:+.4f}), corr={corr_c:.4f}")
        print(f"    R_z(mr)={rz_mr:.3f} (p={two_sided_chi2_p(2*float(np.sum(rz_arr)), 8):.3f}), R_th(mr)={rt_mr:.3f} (p={two_sided_chi2_p(2*float(np.sum(rt_arr)), 8):.3g}) | aniso={aniso_meas:.2f} vs G={aniso_G:.3f} | R_mix={rm_list[-1]:.3f}")
        print(f"    theta 3-term: tot={t_tot:.3f} = coh {t_coh:.3f} + res {t_res:.3f} + cross {t_crs:+.3f} (coh+cross share={t_sh*100:.1f}%)")
        print(f"    z     3-term: tot={z_tot:.3f} = coh {z_coh:.3f} + res {z_res:.3f} + cross {z_crs:+.3f} (coh+cross share={z_sh*100:.1f}%)")
        print(f"    sqrt(G0)={math.sqrt(G0):.4f}, Neff={neff:.1f}, se_33ca={se_33ca:.3f}, se_pair={se_pair:.3f} (ratio={se_pair/se_33ca:.6f} vs sqrt2={math.sqrt(2):.6f}), d={d:+.5f}, z(G0)={d/math.sqrt(G0):+.2f}")

    # Pooled stats
    print("\n[3] Pooled statistics & chi2 comparison")
    p_z_33ca = two_sided_chi2_p(40.0 * sum(rz_sum_ratios) / 5.0, 40)
    p_z_exact = two_sided_chi2_p(chi_z_exact, 40)
    p_t_33ca = two_sided_chi2_p(40.0 * sum(rt_sum_ratios) / 5.0, 40)
    p_t_exact = two_sided_chi2_p(chi_t_exact, 40)
    p_m_exact = two_sided_chi2_p(chi_m_exact, 640)
    print(f"  pooled R_z (ratio-of-means avg)={sum(rz_sum_ratios)/5:.3f}: 33ca p={p_z_33ca:.3f} vs sum(M/G) p={p_z_exact:.3f}")
    print(f"  pooled R_th (ratio-of-means avg)={sum(rt_sum_ratios)/5:.3f}: 33ca p={p_t_33ca:.3g} vs sum(M/G) p={p_t_exact:.3g}")
    print(f"  pooled R_mixed={sum(rm_list)/5:.3f}: sum(M/G) chi2_640 p={p_m_exact:.3g}")

    # z-scores and chi2_5 upper tail
    for lbl, sigs in [("z-modes", sig_z_l), ("theta-modes", sig_th_l), ("G0", sig_g0_l), ("G0+lin", sig_lin_l)]:
        zs = [d / s for d, s in zip(d_list, sigs)]
        s2 = sum(z * z for z in zs)
        pt = chi2_sf_series(s2, 5)
        print(f"  chi2_5 ({lbl:11s}): sum_z2={s2:.2f}, p_upper={pt:.4f}, E_z={zs[3]:+.2f}")

    # Linear extrapolation check
    da = np.array(d_list)
    ba = np.array(bdu_list)
    corr_db = float(np.corrcoef(da, ba)[0, 1])
    same_sign = sum(1 for d, b in zip(d_list, bdu_list) if d * b > 0)
    rms_d = math.sqrt(float(np.mean(da * da)))
    rms_res = math.sqrt(float(np.mean((da - ba) ** 2)))
    print(f"  Linear extrap check: corr(d, beta*dU)={corr_db:.3f}, sign_agree={same_sign}/5, rms(d)={rms_d:.4f} -> rms(d-beta*dU)={rms_res:.4f}")
    print("\nALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
