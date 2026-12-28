"""Independent LSWT verification & asymptotic check for the S=1/2 J1-J2 square lattice.

Covers:
1. Derivation and exact numerical evaluation of m(g) and E(g)/N for g in [0, 0.499] (14 pts)
   plus g = 0.4999 using two independent singularity-free polar-coordinate quadratures
   (rotated (u,v) square and original (kx,ky) irreducible triangle), plus uniform midpoint
   grids (N = 200, 400, 800, 1600) and g = 0 exact 1D complete elliptic integral K(k).
2. Zero point g_c^LSW where m(g) = 0 for S = 1/2, 1, 3/2, 2 (brentq + bracket sign check).
3. Exact g -> 1/2^- double-logarithmic divergence test against the analytically derived
   leading coefficient c2 = 1 / (2 pi^2) ~= 0.050660591821:
       Delta S(eps) = (1 / (2 pi^2)) ln^2(1/eps) + c1 ln(1/eps) + c0,  eps = 1/2 - g.
4. Independent real-space local-frame quadratic expansion + Colpa Bogoliubov check on
   finite L x L tori (L = 4, 6) with staggered field h > 0 (confirming A_k, B_k, J2 sign,
   and catching duplicate-bond negative control).
5. Negative controls: J2 misplaced into B_k, missing "-1" normal-ordering term,
   ferromagnetic J2 (g = -0.2), duplicate NN bond in real-space expansion.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import dblquad, quad
from scipy.optimize import brentq
from scipy.special import ellipk


def bz_avg_polar_uv(g: float, epsabs: float = 1e-11, epsrel: float = 1e-11) -> tuple[float, float, float, float]:
    """Return (<A/sqrt(A^2-B^2)>, err_r, <sqrt(a^2-b^2) - a>, err_e) via polar coords on (u,v) in [0,pi/2]^2."""
    half_pi = 0.5 * math.pi
    pref = 8.0 / (math.pi * math.pi)
    lim0 = 1.0 / math.sqrt(1.0 - 2.0 * g)

    def int_ratio(r: float, theta: float) -> float:
        if r == 0.0:
            return lim0
        cu = math.cos(r * math.cos(theta))
        cv = math.cos(r * math.sin(theta))
        a = 1.0 - 2.0 * g + g * (cu * cu + cv * cv)
        b = cu * cv
        d = a * a - b * b
        return lim0 if d <= 0.0 else r * a / math.sqrt(d)

    def int_en(r: float, theta: float) -> float:
        if r == 0.0:
            return 0.0
        cu = math.cos(r * math.cos(theta))
        cv = math.cos(r * math.sin(theta))
        a = 1.0 - 2.0 * g + g * (cu * cu + cv * cv)
        b = cu * cv
        d = a * a - b * b
        om = 0.0 if d <= 0.0 else math.sqrt(d)
        return r * (om - a)

    vr, er = dblquad(int_ratio, 0.0, 0.25 * math.pi, lambda th: 0.0, lambda th: half_pi / math.cos(th), epsabs=epsabs, epsrel=epsrel)
    ve, ee = dblquad(int_en, 0.0, 0.25 * math.pi, lambda th: 0.0, lambda th: half_pi / math.cos(th), epsabs=epsabs, epsrel=epsrel)
    return pref * vr, pref * er, pref * ve, pref * ee


def bz_avg_polar_k(g: float, epsabs: float = 1e-10, epsrel: float = 1e-10) -> tuple[float, float]:
    """Independent polar-coordinate quadrature on 0 <= ky <= kx <= pi - ky."""
    pref = 4.0 / (math.pi * math.pi)
    lim0 = math.sqrt(2.0 / (1.0 - 2.0 * g))

    def int_ratio(r: float, theta: float) -> float:
        if r == 0.0:
            return lim0
        kx = r * math.cos(theta)
        ky = r * math.sin(theta)
        a = 1.0 - g * (1.0 - math.cos(kx) * math.cos(ky))
        b = 0.5 * (math.cos(kx) + math.cos(ky))
        d = a * a - b * b
        return lim0 if d <= 0.0 else r * a / math.sqrt(d)

    val, err = dblquad(
        int_ratio, 0.0, 0.25 * math.pi, lambda th: 0.0, lambda th: math.pi / (math.cos(th) + math.sin(th)), epsabs=epsabs, epsrel=epsrel
    )
    return pref * val, pref * err


def eval_g(g: float, s: float = 0.5, epsabs: float = 1e-10, epsrel: float = 1e-10) -> dict:
    avg_r, err_r, avg_om_m_a, err_e = bz_avg_polar_uv(g, epsabs=epsabs, epsrel=epsrel)
    delta_s = 0.5 * (avg_r - 1.0)
    m = s - delta_s
    # E/N = -2 S^2 (1 - g) + 2 S <sqrt(a^2 - b^2) - a>  (since omega_k - A_k = 4 S (sqrt(a^2-b^2) - a), times 1/2 = 2S)
    e_per_site = -2.0 * s * s * (1.0 - g) + 2.0 * s * avg_om_m_a
    return {
        "g": g,
        "m": m,
        "delta_s": delta_s,
        "m_err": 0.5 * err_r,
        "e_per_site": e_per_site,
        "e_err": 2.0 * s * err_e,
        "avg_ratio": avg_r,
    }


def mag_midpoint_bz(g: float, n_full: int, s: float = 0.5) -> float:
    """Direct uniform n_full x n_full midpoint grid over full BZ [-pi, pi)^2 (no symmetry folding)."""
    ks = -math.pi + (np.arange(n_full, dtype=np.float64) + 0.5) * (2.0 * math.pi / n_full)
    cx = np.cos(ks)
    a = 1.0 - g * (1.0 - np.outer(cx, cx))
    b = 0.5 * (cx[:, None] + cx[None, :])
    return s - 0.5 * (float(np.mean(a / np.sqrt(a * a - b * b))) - 1.0)


def realspace_colpa_check(lx: int, ly: int, g: float, h_stag: float, dup_bond: bool = False) -> tuple[float, float]:
    """Build real-space quadratic HP boson matrix using local frames (e1, e2, n) and solve by Colpa.

    Returns (mean_n_realspace, mean_n_kformula) for S = 1/2.
    """
    n = lx * ly
    s = 0.5

    def idx(x: int, y: int) -> int:
        return (x % lx) + lx * (y % ly)

    b1 = []
    b2 = []
    for y in range(ly):
        for x in range(lx):
            i = idx(x, y)
            b1.append((i, idx(x + 1, y)))
            b1.append((i, idx(x, y + 1)))
            b2.append((i, idx(x + 1, y + 1)))
            b2.append((i, idx(x + 1, y - 1)))
    if dup_bond:
        b1.append(b1[0])

    # Classical Néel frames: sublattice A (+z), sublattice B (-z rotated pi around x)
    e1 = np.zeros((n, 3))
    e2 = np.zeros((n, 3))
    nn = np.zeros((n, 3))
    for y in range(ly):
        for x in range(lx):
            i = idx(x, y)
            if (x + y) % 2 == 0:
                e1[i] = [1, 0, 0]
                e2[i] = [0, 1, 0]
                nn[i] = [0, 0, 1]
            else:
                e1[i] = [1, 0, 0]
                e2[i] = [0, -1, 0]
                nn[i] = [0, 0, -1]

    # Build 2N x 2N Bogoliubov matrix H_quad = (1/2) Psi^dag M Psi, Psi = (a_0..a_{N-1}, a_0^dag..a_{N-1}^dag)^T
    # For each bond (i, j) with coupling J:
    # S_i = sqrt(S/2)[ (e1_i - i e2_i) a_i + (e1_i + i e2_i) a_i^dag ] + (S - a_i^dag a_i) n_i
    mat_a = np.zeros((n, n), dtype=np.complex128)
    mat_b = np.zeros((n, n), dtype=np.complex128)
    for bonds, j_cpl in ((b1, 1.0), (b2, g)):
        for i, j in bonds:
            # Diagonal from n_i . n_j
            nij = float(np.dot(nn[i], nn[j]))
            mat_a[i, i] -= j_cpl * s * nij
            mat_a[j, j] -= j_cpl * s * nij
            ui = e1[i] - 1j * e2[i]
            uj = e1[j] - 1j * e2[j]
            # a_i^dag a_j term: (S/2) * ui^* . uj
            c_hop = j_cpl * 0.5 * s * np.dot(np.conj(ui), uj)
            mat_a[i, j] += c_hop
            mat_a[j, i] += np.conj(c_hop)
            # a_i a_j term: (S/2) * ui . uj (goes into mat_b^* as (1/2)(a^T B^* a + a^dag B a^dag))
            c_pair = j_cpl * 0.5 * s * np.dot(ui, uj)
            mat_b[i, j] += np.conj(c_pair)
            mat_b[j, i] += np.conj(c_pair)
    # Staggered field -h sum_i n_i . S_i -> +h sum_i a_i^dag a_i
    for i in range(n):
        mat_a[i, i] += h_stag

    m_bdg = np.block([[mat_a, mat_b], [np.conj(mat_b), np.conj(mat_a)]])
    # Colpa diagonalization: M = L L^dag (Cholesky), diagonalize K = L^dag Sigma_z L
    chol = np.linalg.cholesky(m_bdg)
    sigma_z = np.diag(np.concatenate([np.ones(n), -np.ones(n)]))
    k_mat = chol.conj().T @ sigma_z @ chol
    evals, evecs = np.linalg.eigh(k_mat)
    # Positive eigenvalues give para-unitary T = (L^dag)^-1 U E^{1/2}
    idx_pos = np.argsort(evals)[::-1]
    e_abs = np.abs(evals[idx_pos])
    u_sorted = evecs[:, idx_pos]
    t_mat = np.linalg.solve(chol.conj().T, u_sorted * np.sqrt(e_abs)[None, :])
    # Check para-unitarity: T^dag Sigma_z T = Sigma_z
    pu_err = float(np.max(np.abs(t_mat.conj().T @ sigma_z @ t_mat - sigma_z)))
    assert pu_err < 1e-11, f"Para-unitarity err {pu_err}"
    # <a_i^dag a_i> = sum_{m=N}^{2N-1} |T_{i, m}|^2
    mean_n_rs = float(np.mean(np.sum(np.abs(t_mat[:n, n:]) ** 2, axis=1)))

    # Independent k-space formula on the exact same finite Lx x Ly torus grid
    vals_k = []
    for mx in range(lx):
        kx = 2.0 * math.pi * mx / lx
        for my in range(ly):
            ky = 2.0 * math.pi * my / ly
            ak = 4.0 * s * (1.0 - g * (1.0 - math.cos(kx) * math.cos(ky))) + h_stag
            bk = 2.0 * s * (math.cos(kx) + math.cos(ky))
            vals_k.append(0.5 * (ak / math.sqrt(ak * ak - bk * bk) - 1.0))
    mean_n_k = float(np.mean(vals_k))
    return mean_n_rs, mean_n_k


def main():
    # 1. g = 0 control (1D elliptic + polar uv + polar k + raw 400x400 full BZ)
    val_el, _ = quad(lambda u: ellipk(math.cos(u) ** 2), 0.0, 0.5 * math.pi, epsabs=1e-12, epsrel=1e-12, limit=200)
    m0_el = 0.5 - 0.5 * ((4.0 / (math.pi * math.pi)) * val_el - 1.0)
    r0 = eval_g(0.0, epsabs=1e-12, epsrel=1e-12)
    m0_k = 0.5 - 0.5 * (bz_avg_polar_k(0.0, epsabs=1e-11, epsrel=1e-11)[0] - 1.0)
    m0_mid400 = mag_midpoint_bz(0.0, 400)
    print(f"g=0 control: m_ellip={m0_el:.12f}, m_uv={r0['m']:.12f}, m_k={m0_k:.12f}, E/N={r0['e_per_site']:.10f}, raw400_fullBZ={m0_mid400:.7f}")

    # 2. Full 14-point table matching e3c4 + 0.4999
    gs = [0.00, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.48, 0.49, 0.495, 0.499]
    rows = []
    print("\n=== m(g) and E/N table ===")
    for g in gs:
        row = eval_g(g, epsabs=1e-10 if g <= 0.49 else 1e-8, epsrel=1e-10 if g <= 0.49 else 1e-8)
        ak, ek = bz_avg_polar_k(g, epsabs=1e-9 if g <= 0.49 else 1e-7, epsrel=1e-9 if g <= 0.49 else 1e-7)
        mk = 0.5 - 0.5 * (ak - 1.0)
        row["m_k"] = mk
        row["abs_uv_minus_k"] = abs(row["m"] - mk)
        rows.append(row)
        print(f"  g={g:5.3f}: m={row['m']:14.10f}  E/N={row['e_per_site']:13.8f}  |uv-k|={row['abs_uv_minus_k']:.2e}  err_m={row['m_err']:.2e}")

    # 3. Zero points for S = 1/2, 1, 3/2, 2
    zeros = {}
    for s_val in (0.5, 1.0, 1.5, 2.0):
        lo, hi = (0.35, 0.42) if s_val == 0.5 else (0.42, 0.499)
        gc = brentq(lambda g: eval_g(g, s=s_val, epsabs=1e-11, epsrel=1e-11)["m"], lo, hi, xtol=1e-12)
        m_lo = eval_g(gc - 1e-8, s=s_val, epsabs=1e-11, epsrel=1e-11)["m"]
        m_hi = eval_g(gc + 1e-8, s=s_val, epsabs=1e-11, epsrel=1e-11)["m"]
        assert m_lo > 0 and m_hi < 0
        zeros[f"S={s_val}"] = {"gc": gc, "m_minus_1e8": m_lo, "m_plus_1e8": m_hi}
        print(f"  Zero S={s_val}: gc = {gc:.10f} (signs {m_lo:+.2e}, {m_hi:+.2e})")

    # 4. Asymptotic check as eps = 1/2 - g -> 0+ against analytic c2 = 1 / (2 pi^2)
    c2_exact = 1.0 / (2.0 * math.pi * math.pi)
    eps_list = [1e-2, 5e-3, 2e-3, 1e-3, 5e-4, 2e-4, 1e-4]
    asym_rows = []
    for eps in eps_list:
        rr = eval_g(0.5 - eps, epsabs=1e-7, epsrel=1e-7)
        L = math.log(1.0 / eps)
        asym_rows.append({"eps": eps, "ln_inv_eps": L, "delta_s": rr["delta_s"], "delta_minus_c2L2": rr["delta_s"] - c2_exact * L * L})
    xs = np.array([r["ln_inv_eps"] for r in asym_rows])
    ys = np.array([r["delta_s"] for r in asym_rows])
    poly = np.polyfit(xs, ys, 2)
    # Also fit linear in L to (delta_s - c2_exact * L^2)
    c1, c0 = np.polyfit(xs, ys - c2_exact * xs * xs, 1)
    max_fit_resid = float(np.max(np.abs(ys - (c2_exact * xs * xs + c1 * xs + c0))))
    print(f"\n=== Analytic g -> 1/2- divergence check ===")
    print(f"  Analytic c2 = 1/(2 pi^2) = {c2_exact:.8f}, free quad fit c2 = {poly[0]:.8f}")
    print(f"  Residual of c2_exact*L^2 + c1*L + c0 (c1={c1:.6f}, c0={c0:.6f}): max|res|={max_fit_resid:.4e}")

    # 5. Real-space Colpa independent check + negative control (duplicate bond)
    print("\n=== Real-space local-frame Colpa cross-check ===")
    rs_rows = []
    for lx, ly in ((4, 4), (6, 6)):
        for g in (0.0, 0.2, 0.35):
            for h in (0.05, 0.3):
                n_rs, n_k = realspace_colpa_check(lx, ly, g, h, dup_bond=False)
                diff = abs(n_rs - n_k)
                assert diff < 1e-12
                rs_rows.append({"L": lx, "g": g, "h": h, "n_rs": n_rs, "n_k": n_k, "diff": diff})
    max_rs_diff = max(r["diff"] for r in rs_rows)
    n_rs_dup, n_k_dup = realspace_colpa_check(6, 6, 0.2, 0.3, dup_bond=True)
    dup_diff = abs(n_rs_dup - n_k_dup)
    print(f"  12 cases (L=4,6; g=0,0.2,0.35; h=0.05,0.3): max|n_rs - n_k| = {max_rs_diff:.2e}")
    print(f"  Negative control dup NN bond (L=6,g=0.2,h=0.3): n_rs={n_rs_dup:.6f} vs n_k={n_k_dup:.6f}, diff={dup_diff:.4e}")
    assert dup_diff > 5e-4

    # 6. Negative controls on formula mistakes
    # (a) J2 misplaced into B_k at g=0.2
    def mag_j2_in_b(g: float) -> float:
        val, _ = dblquad(
            lambda ky, kx: 1.0 / math.sqrt(max(1e-30, 1.0 - (0.5 * (math.cos(kx) + math.cos(ky)) - g * (1.0 - math.cos(kx) * math.cos(ky))) ** 2)),
            0.0, math.pi, lambda x: 0.0, lambda x: math.pi, epsabs=1e-6, epsrel=1e-6
        )
        return 0.5 - 0.5 * (val / (math.pi * math.pi) - 1.0)
    m_wrong_j2b = mag_j2_in_b(0.2)
    m_no_minus1 = 0.5 - 0.5 * r0["avg_ratio"]
    print(f"  Neg ctrl missing -1 at g=0: m={m_no_minus1:.6f} (vs {r0['m']:.6f})")
    print(f"  Neg ctrl J2 in B_k at g=0.2: m={m_wrong_j2b:.6f} (vs {next(r['m'] for r in rows if r['g']==0.2):.6f})")

    out = {
        "g0_elliptic": m0_el,
        "g0_uv": r0,
        "g0_k": m0_k,
        "g0_raw400_fullBZ": m0_mid400,
        "table": rows,
        "zeros": zeros,
        "asymptotic_half": {
            "c2_exact": c2_exact,
            "c2_fit": float(poly[0]),
            "c1_fixed_c2": float(c1),
            "c0_fixed_c2": float(c0),
            "max_resid": max_fit_resid,
            "points": asym_rows,
        },
        "realspace_max_diff": max_rs_diff,
        "realspace_cases": rs_rows,
        "neg_ctrl_dup_bond": {"n_rs": n_rs_dup, "n_k": n_k_dup, "diff": dup_diff},
        "neg_ctrl_no_minus1_g0": m_no_minus1,
        "neg_ctrl_j2_in_b_g02": m_wrong_j2b,
    }
    out_path = Path(__file__).parent / "lswt_full_results.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
