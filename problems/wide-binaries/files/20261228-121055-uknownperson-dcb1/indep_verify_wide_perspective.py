#!/usr/bin/env python3
"""Independent verification of OpenSciLang record 20261226-162953-ephemeral6-ce24
(wide-perspective).

Does not import or execute any script from the original record.
Reads sweep.csv solely for post-computation comparison against our own
independent Monte Carlo results.
"""
import argparse
import csv
import math
import sys
import time
from pathlib import Path

import numpy as np
import sympy as sp

GM_SUN = 1.32712440018e20  # m^3 s^-2
AU_M = 1.495978707e11      # m
ARCSEC_RAD = math.pi / (180.0 * 3600.0)
PC_AU = 1.0 / ARCSEC_RAD   # 206264.80624709636

# Standard Hipparcos Galactic -> ICRS (Equatorial J2000) rotation matrix A_G^T
# (ESA Hipparcos and Tycho Catalogues, Vol. 1, Eq. 1.5.11)
A_ICRS_FROM_GAL = np.array([
    [-0.0548755604162154, +0.4941094278755837, -0.8676661490190047],
    [-0.8734370902348850, -0.4448296299600112, -0.1980763734312015],
    [-0.4838350155487132, +0.7469822444972189, +0.4559837761750669],
])


def v_circ_kms(M_sun, s_au):
    """Circular orbital speed sqrt(GM/s) in km/s."""
    return math.sqrt(GM_SUN * M_sun / (s_au * AU_M)) / 1000.0


def random_pairs_exact(n, theta, rng):
    """Generate n isotropic midpoint directions n_m, isotropic PA unit tangents e,
    exact star 1/2 unit line-of-sight vectors separated by angle theta, and local
    equatorial (east, north) basis vectors at n1 and n2.
    """
    z = rng.uniform(-1.0, 1.0, size=n)
    phi = rng.uniform(0.0, 2.0 * math.pi, size=n)
    st = np.sqrt(1.0 - z * z)
    nm = np.stack([st * np.cos(phi), st * np.sin(phi), z], axis=1)

    east_m = np.stack([-np.sin(phi), np.cos(phi), np.zeros(n)], axis=1)
    north_m = np.cross(nm, east_m)

    psi = rng.uniform(0.0, 2.0 * math.pi, size=n)
    e = np.cos(psi)[:, None] * east_m + np.sin(psi)[:, None] * north_m

    ch = math.cos(0.5 * theta)
    sh = math.sin(0.5 * theta)
    n1 = ch * nm - sh * e
    n2 = ch * nm + sh * e

    def local_en(u):
        rxy = np.hypot(u[:, 0], u[:, 1])
        rxy_safe = np.where(rxy < 1e-15, 1e-15, rxy)
        east = np.stack([-u[:, 1] / rxy_safe, u[:, 0] / rxy_safe, np.zeros(len(u))], axis=1)
        north = np.cross(u, east)
        return east, north

    e1, no1 = local_en(n1)
    e2, no2 = local_en(n2)
    return nm, e, n1, n2, e1, no1, e2, no2


def compute_D123(V, nm, n1, n2, e1, no1, e2, no2):
    vt1 = V - np.sum(V * n1, axis=1, keepdims=True) * n1
    vt2 = V - np.sum(V * n2, axis=1, keepdims=True) * n2
    dv = vt1 - vt2
    D1 = np.linalg.norm(dv, axis=1)
    dv_proj = dv - np.sum(dv * nm, axis=1, keepdims=True) * nm
    D2 = np.linalg.norm(dv_proj, axis=1)
    d_east = np.sum(vt1 * e1, axis=1) - np.sum(vt2 * e2, axis=1)
    d_north = np.sum(vt1 * no1, axis=1) - np.sum(vt2 * no2, axis=1)
    D3 = np.hypot(d_east, d_north)
    return D1, D2, D3


def sample_iso(n, speed, rng):
    z = rng.uniform(-1.0, 1.0, size=n)
    phi = rng.uniform(0.0, 2.0 * math.pi, size=n)
    st = np.sqrt(1.0 - z * z)
    return speed * np.stack([st * np.cos(phi), st * np.sin(phi), z], axis=1)


def sample_bensby(n, rng, mix=True):
    """Heliocentric equatorial velocities from Bensby, Feltzing, Oey (2014) Appendix A:
    Thin disk:  sigma=(35,20,16), V_asym=-15, X=0.85
    Thick disk: sigma=(67,38,35), V_asym=-46, X=0.09
    Halo:       sigma=(160,90,90), V_asym=-220, X=0.0015
    Solar motion (Schonrich et al. 2010): (11.10, 12.24, 7.25) km/s subtracted.
    """
    sun = np.array([11.10, 12.24, 7.25])
    if not mix:
        uvw = rng.normal(loc=[0.0, -15.0, 0.0], scale=[35.0, 20.0, 16.0], size=(n, 3))
    else:
        w = np.array([0.85, 0.09, 0.0015])
        w /= w.sum()
        comp = rng.choice(3, size=n, p=w)
        means = np.array([[0.0, -15.0, 0.0], [0.0, -46.0, 0.0], [0.0, -220.0, 0.0]])
        sigs = np.array([[35.0, 20.0, 16.0], [67.0, 38.0, 35.0], [160.0, 90.0, 90.0]])
        uvw = means[comp] + rng.normal(size=(n, 3)) * sigs[comp]
    v_gal = uvw - sun[None, :]
    return v_gal @ A_ICRS_FROM_GAL.T


def symbolic_check():
    print("\n[1. Exact symbolic derivation (SymPy)]", flush=True)
    th, Vr, Ve, Vp = sp.symbols("theta V_r V_e V_p", real=True)
    c, s = sp.cos(th / 2), sp.sin(th / 2)
    # Orthonormal frame: x = n_m, y = e (from star 1 to star 2), z = n_m x e
    n1 = sp.Matrix([c, -s, 0])
    n2 = sp.Matrix([c, s, 0])
    nm = sp.Matrix([1, 0, 0])
    V = sp.Matrix([Vr, Ve, Vp])
    vt1 = V - V.dot(n1) * n1
    vt2 = V - V.dot(n2) * n2
    dv = sp.simplify(vt1 - vt2)
    dv_expected = sp.Matrix([sp.sin(th) * Ve, sp.sin(th) * Vr, 0])
    assert sp.simplify(dv - dv_expected) == sp.Matrix([0, 0, 0])
    dv_proj = sp.simplify(dv - dv.dot(nm) * nm)
    D1_sq = sp.simplify(dv.dot(dv))
    D2_sq = sp.simplify(dv_proj.dot(dv_proj))
    series_ratio = sp.series(sp.sin(th) / th, th, 0, 6).removeO()
    print(f"  v_t1 - v_t2 (exact)     = {dv.T.tolist()[0]} = +sin(theta)*(V_e*n_m + V_r*e)")
    print(f"  (v_t1 - v_t2)_proj      = {dv_proj.T.tolist()[0]} = +sin(theta)*V_r*e")
    print(f"  D1^2 = {D1_sq},  D2^2 = {D2_sq}")
    print(f"  sin(theta)/theta        = {series_ratio} + O(theta^6)")
    print(f"  sin(2*theta)/sin(theta) = 2*cos(theta)")
    # Prose check: record wrote -theta*(V_e*n_m + V_r*e), opposite sign to +sin(theta)*(V_e*n_m + V_r*e)
    dv_prose_first_order = sp.Matrix([-th * Ve, -th * Vr, 0])
    dv_fo = dv.applyfunc(lambda expr: sp.series(expr, th, 0, 2).removeO())
    diff_plus = sp.simplify(dv_fo - (-dv_prose_first_order))
    assert diff_plus == sp.Matrix([0, 0, 0])
    print("  Confirmed: record prose first-order vector has OPPOSITE sign (-theta instead of +theta);")
    print("             magnitudes D1, D2 are unaffected because |-dv| == |dv|.")


def galactic_matrix_check():
    print("\n[2. Hipparcos Galactic->ICRS matrix check]", flush=True)
    orth_err = np.max(np.abs(A_ICRS_FROM_GAL.T @ A_ICRS_FROM_GAL - np.eye(3)))
    det = np.linalg.det(A_ICRS_FROM_GAL)
    ngp = A_ICRS_FROM_GAL @ np.array([0.0, 0.0, 1.0])
    gc = A_ICRS_FROM_GAL @ np.array([1.0, 0.0, 0.0])

    def vec_to_radec(v):
        ra = math.degrees(math.atan2(v[1], v[0])) % 360.0
        dec = math.degrees(math.asin(v[2]))
        return ra, dec

    ngp_ra, ngp_dec = vec_to_radec(ngp)
    gc_ra, gc_dec = vec_to_radec(gc)
    print(f"  max|A^T A - I| = {orth_err:.2e}, det(A) = {det:.15f}")
    print(f"  NGP (RA, Dec)  = ({ngp_ra:.5f} deg, {ngp_dec:+.5f} deg)  [ref: 192.85948, +27.12825]")
    print(f"  GC  (RA, Dec)  = ({gc_ra:.5f} deg, {gc_dec:+.5f} deg)  [ref: 266.40510, -28.93617]")
    assert orth_err < 1e-14 and abs(det - 1.0) < 1e-14


def controls_check(rng):
    print("\n[3. Positive, negative, and analytic controls]", flush=True)
    n_ctl = 100000
    nm, e, n1, n2, e1, no1, e2, no2 = random_pairs_exact(n_ctl, 1e-3, rng)

    # Positive control 1: V = 0
    D1, D2, D3 = compute_D123(np.zeros((n_ctl, 3)), nm, n1, n2, e1, no1, e2, no2)
    print(f"  V=0 (N={n_ctl}): max(D1,D2,D3) = ({D1.max():.1f}, {D2.max():.1f}, {D3.max():.1f})")
    assert D1.max() == 0.0 and D2.max() == 0.0 and D3.max() == 0.0

    # Positive control 2: V perp plane (|V|=40)
    perp = np.cross(nm, e)
    D1, D2, D3 = compute_D123(40.0 * perp, nm, n1, n2, e1, no1, e2, no2)
    print(f"  V perp plane (|V|=40, th=1e-3): max D1={D1.max():.2e}, max D2={D2.max():.2e}, med D3={np.median(D3):.6f} km/s")
    assert D1.max() < 1e-13 and D2.max() < 1e-13

    # Negative control: theta doubled & exact vs first-order relative error
    print("  Theta-doubled ratio & exact-vs-first-order max relative error (N=20000):")
    max_errs = {}
    for th in (1e-4, 1e-3, 1e-2):
        nm1, e_1, n1a, n2a, e1a, no1a, e2a, no2a = random_pairs_exact(20000, th, rng)
        ch2, sh2 = math.cos(th), math.sin(th)
        n1b = ch2 * nm1 - sh2 * e_1
        n2b = ch2 * nm1 + sh2 * e_1
        Va = sample_iso(20000, 40.0, rng)
        d1a, d2a, _ = compute_D123(Va, nm1, n1a, n2a, e1a, no1a, e2a, no2a)
        d1b, _, _ = compute_D123(Va, nm1, n1b, n2b, e1a, no1a, e2a, no2a)
        vr = np.sum(Va * nm1, axis=1)
        ve = np.sum(Va * e_1, axis=1)
        d1_fo = th * np.hypot(vr, ve)
        # Filter tiny denominators only for numerical stability check
        mask = d1_fo > 1e-12
        rel = np.abs(d1a[mask] - d1_fo[mask]) / d1_fo[mask]
        max_errs[th] = rel.max()
        print(
            f"    th={th:.0e}: med(D1_2th/D1_th)={np.median(d1b/d1a):.6f} "
            f"(exact {2*math.cos(th):.6f}), max|D1-D1_fo|/D1_fo={rel.max():.3e} "
            f"(analytic th^2/6={th*th/6:.3e})"
        )
    print(f"  Error scaling ratio (1e-2 / 1e-3) = {max_errs[1e-2]/max_errs[1e-3]:.2f} (expected 100.0)")

    # Analytic isotropic quantiles for |V|=40
    V_iso = sample_iso(n_ctl, 40.0, rng)
    D1, D2, _ = compute_D123(V_iso, nm, n1, n2, e1, no1, e2, no2)
    sc = 1e-3 * 40.0
    print(
        f"  Isotropic D1/(th*V) (N={n_ctl}): med={np.median(D1)/sc:.4f} (analytic {math.sqrt(0.75):.4f}), "
        f"p90={np.percentile(D1,90)/sc:.4f} (analytic {math.sqrt(0.99):.4f})"
    )
    print(
        f"  Isotropic D2/(th*V) (N={n_ctl}): med={np.median(D2)/sc:.4f} (analytic 0.5000), "
        f"p90={np.percentile(D2,90)/sc:.4f} (analytic 0.9000)"
    )

    # Problem-statement rough-estimate checks (40 km/s along LOS and along pair separation)
    print("  Rough-estimate check (M=1.5, |V|=40):")
    for s_kau, d_pc in ((10, 100), (30, 50)):
        th = s_kau * 1000.0 / (d_pc * PC_AU)
        vc = v_circ_kms(1.5, s_kau * 1000.0)
        d1_los = math.sin(th) * 40.0
        # Along pair separation e: vt1 - vt2 = sin(theta)*40*n_m -> D1 = sin(theta)*40, D2 = 0 (exact!)
        # Along star-1's LOS n1: slight asymmetry gives small D2 = sin(theta)*sin(theta/2)*40
        d2_along_n1 = math.sin(th) * math.sin(0.5 * th) * 40.0
        d2_along_e = 0.0
        print(
            f"    s={s_kau} kau, d={d_pc} pc: th={th:.6f} rad, D1={d1_los:.6f} km/s, "
            f"vc={vc:.5f} km/s, D1/vc={100*d1_los/vc:.2f}%, "
            f"D2(V||e)={d2_along_e:.1e}, D2(V||n1)={d2_along_n1:.2e} km/s"
        )


def full_grid_and_k_check(rng, sweep_csv):
    print("\n[4. Independent full 504-cell sweep & scaling constants k]", flush=True)
    s_list = [1000.0, 2000.0, 5000.0, 10000.0, 20000.0, 30000.0, 50000.0]
    d_list = [10.0, 25.0, 50.0, 100.0, 150.0, 250.0]
    m_list = [0.5, 1.0, 1.5, 2.0]
    cases = ["a_iso40", "b_thin", "b_mix"]

    # High-precision reference k at (s=10 kau, d=100 pc, M=1, N=200000)
    n_k = 200000
    th_ref = 10000.0 / (100.0 * PC_AU)
    vc_ref = v_circ_kms(1.0, 10000.0)
    nm, e, n1, n2, e1, no1, e2, no2 = random_pairs_exact(n_k, th_ref, rng)
    k_vals = {}
    for case in cases:
        if case == "a_iso40":
            V = sample_iso(n_k, 40.0, rng)
        elif case == "b_thin":
            V = sample_bensby(n_k, rng, mix=False)
        else:
            V = sample_bensby(n_k, rng, mix=True)
        D1, D2, D3 = compute_D123(V, nm, n1, n2, e1, no1, e2, no2)
        k1 = (D1 / vc_ref) * 100.0
        k2 = (D2 / vc_ref) * 100.0
        k3 = (D3 / vc_ref) * 100.0
        k_vals[case] = {
            "D1_med": float(np.median(k1)), "D1_p90": float(np.percentile(k1, 90)),
            "D2_med": float(np.median(k2)), "D2_p90": float(np.percentile(k2, 90)),
            "D3_med": float(np.median(k3)), "D3_p90": float(np.percentile(k3, 90)),
        }
        kv = k_vals[case]
        print(
            f"  k {case:7s} (N={n_k}): D1={kv['D1_med']:.3f}/{kv['D1_p90']:.3f}, "
            f"D2={kv['D2_med']:.3f}/{kv['D2_p90']:.3f}, D3={kv['D3_med']:.3f}/{kv['D3_p90']:.3f}",
            flush=True,
        )

    # Independent direct MC recomputation of ALL 504 cells (N=40000 per (case, s, d))
    n_grid = 40000
    indep_grid = {}
    k_spread = {c: {col: [] for col in ("D1_med", "D1_p90", "D2_med", "D2_p90", "D3_med", "D3_p90")} for c in cases}
    for case in cases:
        for s_au in s_list:
            for d_pc in d_list:
                th = s_au / (d_pc * PC_AU)
                nm, e, n1, n2, e1, no1, e2, no2 = random_pairs_exact(n_grid, th, rng)
                if case == "a_iso40":
                    V = sample_iso(n_grid, 40.0, rng)
                elif case == "b_thin":
                    V = sample_bensby(n_grid, rng, mix=False)
                else:
                    V = sample_bensby(n_grid, rng, mix=True)
                D1, D2, D3 = compute_D123(V, nm, n1, n2, e1, no1, e2, no2)
                q = {
                    "D1_med": float(np.median(D1)), "D1_p90": float(np.percentile(D1, 90)),
                    "D2_med": float(np.median(D2)), "D2_p90": float(np.percentile(D2, 90)),
                    "D3_med": float(np.median(D3)), "D3_p90": float(np.percentile(D3, 90)),
                }
                for M in m_list:
                    vc = v_circ_kms(M, s_au)
                    rec = {col: q[col] / vc for col in q}
                    indep_grid[(case, s_au, d_pc, M)] = rec
                    inv_fac = d_pc * math.sqrt(M) / ((s_au / 10000.0) ** 1.5)
                    for col in q:
                        k_spread[case][col].append(rec[col] * inv_fac)
    print(f"  Direct MC recomputed {len(indep_grid)} cells (N={n_grid} per (case, s, d)).")

    print("  Relative std (CV) of k across 168 cells per model (our MC):")
    for case in cases:
        cvs = []
        for col in ("D1_med", "D1_p90", "D2_med", "D2_p90", "D3_med", "D3_p90"):
            arr = np.array(k_spread[case][col])
            cvs.append(f"{col}={100*arr.std()/arr.mean():.2f}%")
        print(f"    {case:7s}: " + ", ".join(cvs))

    print("  Ratio p90/med of k (our N=200000 reference):")
    for case in cases:
        kv = k_vals[case]
        print(
            f"    {case:7s}: D1={kv['D1_p90']/kv['D1_med']:.3f}, "
            f"D2={kv['D2_p90']/kv['D2_med']:.3f}, D3={kv['D3_p90']/kv['D3_med']:.3f}"
        )

    # Print b_mix M=1, s=20 kau, d=50/100/250 pc headline checks
    print("  Headline ratio check (b_mix, M=1, s=20 kau):")
    for d_pc in (50.0, 100.0, 250.0):
        r = indep_grid[("b_mix", 20000.0, d_pc, 1.0)]
        print(f"    d={d_pc:5.1f} pc: D1={100*r['D1_med']:.2f}%, D2={100*r['D2_med']:.2f}%, D3={100*r['D3_med']:.2f}%")

    # Distance thresholds d* (b_mix, M=1)
    print("\n[5. Distance thresholds d* (pc) for b_mix, M=1]", flush=True)
    kv = k_vals["b_mix"]
    for s_kau in (2, 5, 10, 20, 30, 50):
        fac = (s_kau / 10.0) ** 1.5
        print(
            f"  s={s_kau:2d} kau: D2(5%/10%)=({kv['D2_med']*fac/0.05:.1f}, {kv['D2_med']*fac/0.10:.1f}), "
            f"D3=({kv['D3_med']*fac/0.05:.1f}, {kv['D3_med']*fac/0.10:.1f}), "
            f"D1=({kv['D1_med']*fac/0.05:.1f}, {kv['D1_med']*fac/0.10:.1f})"
        )

    # Compare against ALL 504 rows of sweep.csv (read-only data check)
    if sweep_csv and Path(sweep_csv).exists():
        print(f"\n[6. Cell-by-cell comparison against ALL rows of {Path(sweep_csv).name}]", flush=True)
        rows = list(csv.DictReader(open(sweep_csv, encoding="utf-8")))
        cols = ("D1_med", "D1_p90", "D2_med", "D2_p90", "D3_med", "D3_p90")
        diffs_mc = {c: [] for c in cols}
        diffs_sc = {c: [] for c in cols}
        max_vc_rel = 0.0
        max_th_rel = 0.0
        k_csv = {c: {col: [] for col in cols} for c in cases}
        worst = {c: (0.0, None) for c in cols}
        for row in rows:
            case = row["case"]
            s_au = float(row["s_au"])
            d_pc = float(row["d_pc"])
            M = float(row["M_sun"])
            vc_obs = float(row["vc_kms"])
            th_obs = float(row["theta_rad"])
            vc_exp = v_circ_kms(M, s_au)
            th_exp = s_au / (d_pc * PC_AU)
            max_vc_rel = max(max_vc_rel, abs(vc_obs - vc_exp) / vc_exp)
            max_th_rel = max(max_th_rel, abs(th_obs - th_exp) / th_exp)
            inv_fac = d_pc * math.sqrt(M) / ((s_au / 10000.0) ** 1.5)
            fac = 1.0 / inv_fac
            mc = indep_grid[(case, s_au, d_pc, M)]
            kv_c = k_vals[case]
            for col in cols:
                obs = float(row[col])
                k_csv[case][col].append(obs * inv_fac)
                rel_mc = (obs - mc[col]) / mc[col]
                rel_sc = (obs - kv_c[col] * fac) / (kv_c[col] * fac)
                diffs_mc[col].append(rel_mc)
                diffs_sc[col].append(rel_sc)
                if abs(rel_mc) > worst[col][0]:
                    worst[col] = (abs(rel_mc), (case, int(s_au), int(d_pc), M, obs, mc[col]))
        print(f"  Rows compared: {len(rows)} / 504")
        print(f"  max rel diff vc_kms={max_vc_rel:.2e}, theta_rad={max_th_rel:.2e}")
        print("  Direct MC vs sweep.csv (signed mean / RMS / max |rel diff|):")
        for col in cols:
            a = np.array(diffs_mc[col])
            w_val, w_info = worst[col]
            print(
                f"    {col}: mean={100*a.mean():+.3f}%, rms={100*np.sqrt(np.mean(a*a)):.2f}%, "
                f"max={100*w_val:.2f}% at {w_info[:4]}"
            )
        print("  CV of k inside sweep.csv itself (168 cells per model):")
        for case in cases:
            cvs = []
            for col in cols:
                arr = np.array(k_csv[case][col])
                cvs.append(f"{col}={100*arr.std()/arr.mean():.2f}%")
            print(f"    {case:7s}: " + ", ".join(cvs))
    else:
        print("\n[6. sweep.csv not provided or not found; skipping CSV comparison]")


def rv_subtraction_check(rng):
    print("\n[7. RV subtraction experiment (b_mix, s=30 kau, d=50 pc, N=100000)]", flush=True)
    n_rv = 100000
    th_rv = 30000.0 / (50.0 * PC_AU)
    nm, e, n1, n2, e1, no1, e2, no2 = random_pairs_exact(n_rv, th_rv, rng)
    V = sample_bensby(n_rv, rng, mix=True)
    vt1 = V - np.sum(V * n1, axis=1, keepdims=True) * n1
    vt2 = V - np.sum(V * n2, axis=1, keepdims=True) * n2
    dv_proj = (vt1 - vt2) - np.sum((vt1 - vt2) * nm, axis=1, keepdims=True) * nm
    vr_m = np.sum(V * nm, axis=1)
    vr_1 = np.sum(V * n1, axis=1)
    vr_1_err = vr_1 + rng.normal(0.0, 1.0, size=n_rv)
    V_mean = np.mean(V, axis=0)
    vr_mean = nm @ V_mean
    for label, vr_hat, sgn in [
        ("exact Vr (+sign)", vr_m, +1.0),
        ("star 1 Vr (+sign)", vr_1, +1.0),
        ("star 1 Vr+1km/s (+)", vr_1_err, +1.0),
        ("no subtraction", np.zeros(n_rv), +1.0),
        ("pop mean (+sign)", vr_mean, +1.0),
        ("exact Vr (WRONG -)", vr_m, -1.0),
    ]:
        res = np.linalg.norm(dv_proj - (sgn * th_rv * vr_hat)[:, None] * e, axis=1)
        print(f"  {label:20s}: med={np.median(res):.5f} km/s, p90={np.percentile(res, 90):.5f} km/s")
    res_none = np.linalg.norm(dv_proj, axis=1)
    res_mean = np.linalg.norm(dv_proj - (th_rv * vr_mean)[:, None] * e, axis=1)
    print(f"  pop mean median reduction: {100.0 * (1.0 - np.median(res_mean) / np.median(res_none)):.1f}%")


def elbadry_check(rng):
    print("\n[8. El-Badry 2019 comparison (sigma_1D=25 km/s, N=100000)]", flush=True)
    for d_pc in (34.4, 100.0):
        parts = []
        for s_pc in (0.1, 1.0, 10.0):
            th = s_pc / d_pc
            nm, e, n1, n2, e1, no1, e2, no2 = random_pairs_exact(100000, th, rng)
            Vg = rng.normal(0.0, 25.0, size=(100000, 3))
            vt1 = Vg - np.sum(Vg * n1, axis=1, keepdims=True) * n1
            vt2 = Vg - np.sum(Vg * n2, axis=1, keepdims=True) * n2
            dv = vt1 - vt2
            dv_proj = dv - np.sum(dv * nm, axis=1, keepdims=True) * nm
            d2 = np.linalg.norm(dv_proj, axis=1)
            d_ra = np.abs(np.sum(vt1 * e1, axis=1) - np.sum(vt2 * e2, axis=1))
            d_dec = np.abs(np.sum(vt1 * no1, axis=1) - np.sum(vt2 * no2, axis=1))
            d_1d = np.concatenate([d_ra, d_dec])
            d3 = np.hypot(d_ra, d_dec)
            parts.append(
                f"s={s_pc}pc: |d1D|_med={np.median(d_1d):.3f}, D2_med={np.median(d2):.3f}, D3_med={np.median(d3):.3f}"
            )
        print(f"  d={d_pc:5.1f} pc: " + " | ".join(parts))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sweep-csv", default="", help="Path to original sweep.csv for read-only comparison")
    args = ap.parse_args()

    t0 = time.time()
    rng = np.random.default_rng(314159265)
    print("=== INDEPENDENT VERIFICATION: 20261226-162953-ephemeral6-ce24 ===")
    print(f"Environment: Python {sys.version.split()[0]}, NumPy {np.__version__}, SymPy {sp.__version__}")
    print("Seed: 314159265 (independent of original seeds 20261227/20261228/20261229)")
    print("Note: Author Python scripts were NOT executed or inspected.")

    symbolic_check()
    galactic_matrix_check()
    controls_check(rng)
    full_grid_and_k_check(rng, args.sweep_csv)
    rv_subtraction_check(rng)
    elbadry_check(rng)
    print(f"\nALL DONE in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
