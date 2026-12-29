"""Independent pure-stdlib verification for legacy-03fc4294fe54 (Barry et al., 2023 AMT).

Checks:
1. Table 8 vs Table 9 vs Fig. 6c half-ULP consistency (2018 15-min Non-linear).
2. Three-way contradiction in 1-min cloudy GHI MBE averages (Table 10 vs Abstract, pp. 4992/4993/4999).
3. Eq. (A12) diffuse tilted irradiance integral: explicitly distinguishes
   (a) unclipped closed-form pi*cos(theta)*cos(2*theta),
   (b) clipped (cos(Theta') >= 0) 2D numerical integral on [-theta, pi/2 - theta],
   (c) true upper-hemisphere isotropic sky view factor pi*(1+cos(theta))/2, and
   (d) full-sphere [0, pi] integral with max(0, cos(Theta')).
4. Direct read-only verification of Zenodo archives (doi:10.5281/zenodo.8335791):
   - cod_60min_faiman.tar.gz: confirm delta_COD_*_Wm2 column names.
   - gti_faiman.tar.gz: 10/29 LM fallback files + PV_01_15min_2018.dat zero-power
     uncertainty blow-up via missing +2*b in solve_quadratic_eqn vs exact -G^2/sqrt(z).
   - gti_linear.tar.gz: 18/20 calibrated 15-min files with u0 < 0, PV_06 u1/u2 &
     min sunlit T_module_inv_C, PV_14 error_Etotpoa_pv_inv & summer T_module_inv_C.
5. Rodgers (2000) Eq. (5.36) LM fixed-point check vs broken inversion_functions.py:205.
"""
from fractions import Fraction as F
import math
import os
import re
import statistics
import sys
import tarfile


def gref_box(val_str, rel_pct_str):
    v = abs(F(val_str))
    r = abs(F(rel_pct_str))
    lo = (v - F(1, 200)) / ((r + F(1, 20)) / 100)
    hi = (v + F(1, 200)) / ((r - F(1, 20)) / 100)
    return float(lo), float(hi)


def a12_numerical(theta_deg, clipped=True, n_th=240, n_ph=240):
    th = math.radians(theta_deg)
    a, b = -th, math.pi / 2.0 - th
    dth = (b - a) / n_th
    dph = (2.0 * math.pi) / n_ph
    ct, st = math.cos(th), math.sin(th)
    s = 0.0
    for i in range(n_th):
        tp = a + (i + 0.5) * dth
        ctp, stp = math.cos(tp), math.sin(tp)
        inner = 0.0
        for j in range(n_ph):
            ph = (j + 0.5) * dph
            cTh = ctp * ct + stp * st * math.cos(ph)
            if (not clipped) or (cTh >= 0.0):
                inner += cTh
        s += inner * stp * dth * dph
    return s


def full_sphere_numerical(theta_deg, n_th=240, n_ph=240):
    th = math.radians(theta_deg)
    dth = math.pi / n_th
    dph = (2.0 * math.pi) / n_ph
    ct, st = math.cos(th), math.sin(th)
    s = 0.0
    for i in range(n_th):
        tp = (i + 0.5) * dth
        ctp, stp = math.cos(tp), math.sin(tp)
        inner = 0.0
        for j in range(n_ph):
            ph = (j + 0.5) * dph
            cTh = ctp * ct + stp * st * math.cos(ph)
            if cTh > 0.0:
                inner += cTh
        s += inner * stp * dth * dph
    return s


def main():
    base = sys.argv[1]

    print('=== 1. TABLE 8 vs TABLE 9 vs FIG. 6c HALF-ULP CHECK ===')
    m_lo, m_hi = gref_box('87.55', '18.0')
    r_lo, r_hi = gref_box('172.96', '38.1')
    print(f'  Table 8 MBE=87.55 (18.0%)   -> <G_ref> in [{m_lo:.2f}, {m_hi:.2f}] W m^-2')
    print(f'  Table 9 RMSE=172.96 (38.1%) -> <G_ref> in [{r_lo:.2f}, {r_hi:.2f}] W m^-2')
    print(f'  Disjoint gap: {m_lo - r_hi:.2f} W m^-2')
    print(f'  Fig. 6c <G_ref>=486.33: 87.55/486.33={100*87.55/486.33:.3f}%, 172.96/486.33={100*172.96/486.33:.3f}%')

    print('\n=== 2. TABLE 10 THREE-WAY PROSE CONTRADICTION ===')
    lin18, nl18, lin19, nl19 = 18.32, 16.68, 13.85, 8.73
    m3d_nl18, m3d_nl19 = 0.60, 3.39
    print(f'  By-model 1D COD means (pp. 4993/4999): Lin={(lin18+lin19)/2:.3f}, Non-lin={(nl18+nl19)/2:.3f} W m^-2')
    print(f'  Cross-model annual means (p. 4992!):   2018={(lin18+nl18)/2:.3f}, 2019={(lin19+nl19)/2:.3f} W m^-2')
    print(f'  Abstract pooled 1D+3D non-lin (p.4975): {(nl18+nl19+m3d_nl18+m3d_nl19)/4:.3f} W m^-2')
    print(f'  Abstract 15-min linear 1D COD:          {(37.34+46.39)/2:.3f} W m^-2')

    print('\n=== 3. EQ. (A12): UNCLIPPED CLOSED-FORM vs CLIPPED INTEGRAL ===')
    for td in (0, 15, 30, 45, 60):
        th = math.radians(td)
        unclip_cf = math.pi * math.cos(th) * math.cos(2.0 * th)
        clip_num = a12_numerical(td, clipped=True)
        svf_true = math.pi * (1.0 + math.cos(th)) / 2.0
        fs_num = full_sphere_numerical(td)
        print(f'  theta={td:2d} deg: unclipped_cf={unclip_cf:+.4f} | clipped_num={clip_num:+.4f} '
              f'| true_SVF={svf_true:.4f} | full_sphere={fs_num:.4f}')

    print('\n=== 4. ZENODO ARCHIVE AUDIT (READ-ONLY) ===')
    with tarfile.open(os.path.join(base, 'cod_60min_faiman.tar.gz'), 'r:gz') as tf:
        wm2_cols = set()
        for m in tf.getmembers():
            if m.isfile() and m.name.endswith('.dat'):
                txt = tf.extractfile(m).read().decode('utf-8', errors='replace')
                for tok in re.split(r'[;\s]+', txt[:20000]):
                    if tok.startswith('delta_COD_') and tok.endswith('_Wm2'):
                        wm2_cols.add(tok)
        print(f'  COD 60-min *_Wm2 columns: {sorted(wm2_cols)}')

    fail_files = []
    tot_files = 0
    pv01_rows = {}
    with tarfile.open(os.path.join(base, 'gti_faiman.tar.gz'), 'r:gz') as tf:
        for m in tf.getmembers():
            if not (m.isfile() and m.name.endswith('.dat')):
                continue
            tot_files += 1
            raw = tf.extractfile(m).read().decode('utf-8', errors='replace')
            if 'No solution found by the optimisation routine' in raw:
                fail_files.append(os.path.basename(m.name))
            if 'PV_01_15min_2018.dat' in m.name:
                for l in raw.splitlines():
                    if any(t in l for t in ('2018-09-18 05:15:00', '2018-09-18 05:45:00', '2018-09-18 06:15:00', '2018-09-18 07:30:00')):
                        ps = l.split(';')
                        pv01_rows[ps[0][:16]] = (float(ps[5]), float(ps[2]), float(ps[6]), float(ps[8]))
    print(f'  gti_faiman LM fallback files: {len(fail_files)}/{tot_files}')
    for fn in sorted(fail_files):
        print(f'    - {fn}')

    # COSMO wind speed at PV_01 (lat_47.80_lon_10.42) on 2018-09-18
    cosmo_v = {}
    with tarfile.open(os.path.join(base, 'cosmo_pvcal_output.tar.gz'), 'r:gz') as tf:
        for m in tf.getmembers():
            if 'lat_47.80_lon_10.42' in m.name and '20180918_surface_props.dat' in m.name:
                for l in tf.extractfile(m).read().decode('utf-8', errors='replace').splitlines():
                    if l.strip().startswith('18.09.2018;'):
                        ps = re.split(r'\s+', l.strip())
                        cosmo_v[ps[0][:16]] = float(ps[1])
    for ts, ck in [('2018-09-18 05:15', '18.09.2018;05:15'), ('2018-09-18 05:45', '18.09.2018;05:45')]:
        P, G, tmod, err_z = pv01_rows[ts]
        v = cosmo_v[ck]
        s, ds, zeta, dz, u1, du1, u2, du2 = 60.0, 3.0, 0.0045, 0.000225, 35.0, 7.0, 3.0, 0.6
        U = u1 + u2 * v
        a = -s * zeta / U
        b = s * (1.0 - zeta * (tmod - 25.0))
        dG_da_bug = -b / (2.0 * a * a)
        da_ds, da_dz, da_du1, da_du2 = a / s, a / zeta, -a / U, -a * v / U
        err_param_bug = abs(dG_da_bug) * math.sqrt(
            (da_ds * ds) ** 2 + (da_dz * dz) ** 2 + (da_du1 * du1) ** 2 + (da_du2 * du2) ** 2
        )
        print(f'  PV_01 {ts} (P=0, v={v:.3f} m/s): buggy_param_err={err_param_bug:.3f} vs zenodo={err_z:.3f} W m^-2 (exact dG/da=0)')

    # gti_linear stats
    with tarfile.open(os.path.join(base, 'gti_linear.tar.gz'), 'r:gz') as tf:
        neg_u0, tot_15 = 0, 0
        for m in tf.getmembers():
            if not (m.isfile() and m.name.endswith('.dat')):
                continue
            bn = os.path.basename(m.name)
            lines = tf.extractfile(m).read().decode('utf-8', errors='replace').splitlines()
            if '15min_2018' in bn or '15min_2019' in bn:
                u0s = [float(re.search(r'#u0:\s*([-0-9.eE+]+)', l).group(1)) for l in lines[:80] if l.startswith('#u0:')]
                if u0s:
                    tot_15 += 1
                    if u0s[-1] < 0:
                        neg_u0 += 1
            if bn in ('tilted_irradiance_cloud_fraction_PV_06_15min_2018.dat', 'tilted_irradiance_cloud_fraction_PV_14_15min_2019.dat'):
                ci = [i for i, l in enumerate(lines) if l.startswith('variable;')][0]
                cols = [c.strip() for c in lines[ci].split(';')]
                errs, tmods, tsum = [], [], []
                for l in lines[ci + 2:]:
                    if not l.strip() or l.startswith('#'):
                        continue
                    ps = l.split(';')
                    if len(ps) != len(cols):
                        continue
                    r = dict(zip(cols, ps))
                    ev, gv, tv = float(r['error_Etotpoa_pv_inv']), float(r['Etotpoa_pv_inv']), float(r['T_module_inv_C'])
                    if math.isfinite(ev) and ev > -900:
                        errs.append(ev)
                    if math.isfinite(gv) and gv > 50 and math.isfinite(tv) and tv > -900:
                        tmods.append((tv, ps[0], gv))
                        if ps[0][:7] in ('2019-06', '2019-07', '2019-08'):
                            tsum.append((tv, ps[0], gv))
                tmods.sort()
                print(f'  {bn}: err_n={len(errs)}, med={statistics.median(errs):.2f}, max={max(errs):.2f} W m^-2, '
                      f'min_T={tmods[0][0]:.2f} C @ {tmods[0][1]} (G={tmods[0][2]:.1f})')
                if tsum:
                    tsum.sort()
                    print(f'    summer(Jun-Aug,G>50): min={tsum[0][0]:.2f} C, max={tsum[-1][0]:.2f} C')
        print(f'  gti_linear 15-min calibrated u0<0: {neg_u0}/{tot_15}')

    print('\n=== 5. RODGERS (2000) EQ. (5.36) LM BENCHMARK ===')
    def solve_2x2(M, rhs):
        det = M[0][0] * M[1][1] - M[0][1] * M[1][0]
        return [(M[1][1] * rhs[0] - M[0][1] * rhs[1]) / det, (-M[1][0] * rhs[0] + M[0][0] * rhs[1]) / det]
    xa = [60.0, 35.0]
    sa_inv = [1.0 / 9.0, 1.0 / 49.0]
    K = [1.0, 2.0]
    y_obs = 160.0
    M0 = [[sa_inv[0] + K[0] * K[0], K[0] * K[1]], [K[1] * K[0], sa_inv[1] + K[1] * K[1]]]
    r0 = [K[0] * (y_obs - (K[0] * xa[0] + K[1] * xa[1])), K[1] * (y_obs - (K[0] * xa[0] + K[1] * xa[1]))]
    ds0 = solve_2x2(M0, r0)
    x_star = [xa[0] + ds0[0], xa[1] + ds0[1]]
    for gamma in (1.0, 10.0, 100.0):
        Mg = [[(1 + gamma) * sa_inv[0] + K[0] * K[0], K[0] * K[1]], [K[1] * K[0], (1 + gamma) * sa_inv[1] + K[1] * K[1]]]
        F_s = K[0] * x_star[0] + K[1] * x_star[1]
        lr = [K[0] * (y_obs - F_s + K[0] * (x_star[0] - xa[0]) + K[1] * (x_star[1] - xa[1])),
              K[1] * (y_obs - F_s + K[0] * (x_star[0] - xa[0]) + K[1] * (x_star[1] - xa[1]))]
        db = solve_2x2(Mg, lr)
        dr = solve_2x2(Mg, [lr[0] + gamma * sa_inv[0] * (x_star[0] - xa[0]), lr[1] + gamma * sa_inv[1] * (x_star[1] - xa[1])])
        print(f'  gamma={gamma:5.1f}: ||x_rod - x*||={math.hypot(xa[0]+dr[0]-x_star[0], xa[1]+dr[1]-x_star[1]):.2e} | '
              f'||x_bug - x*||={math.hypot(xa[0]+db[0]-x_star[0], xa[1]+db[1]-x_star[1]):.4f}')


if __name__ == '__main__':
    main()
