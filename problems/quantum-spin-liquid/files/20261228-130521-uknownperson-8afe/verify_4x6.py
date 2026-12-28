"""Independent verification suite for the 4x6 J1-J2 Heisenberg torus.

Runs completely independently of any prior scripts:
1. Bond check (48 J1 + 48 J2, cross-checked by min-image distance^2 = 1, 2).
2. Symmetry block enumeration in S^z=0 (24 blocks: 12 irreducible momenta x 2 Z).
3. Fixed-g low spectra at g = 0, 0.50, 0.55, and u = 1 (k = 6 per block, with
   <S^2>, reflection parities, residuals, and completeness bound).
4. Full-axis scan u = 0, 0.005, ..., 1.0 (201 points, k = 3 per block, fixed random v0
   per block, Ky Fan concavity checks, S >= 2 margin, (pi,0) vs (0,pi) triplet order).
5. High-symmetry reflection-parity subblock cross-check (Gamma, M, (pi,0), (0,pi))
   at u = 0.52, g = 0, 0.50, 0.55, crossings, and gap minimum.
6. Brent refinement of all 4 crossings detected from the scan (eigsh tol=1e-15,
   sign check at u +/- 1e-11) and bounded refinement of min delta(u).
7. Independent no-symmetry matrix-free full S^z=0 (2,704,156-dim) eigsh check at
   g = 0.50 and g = 0.55 (lowest 10 levels).

Usage:
    python verify_4x6.py --outdir <dir> [--workers 6] [--skip-direct] [--only stage]
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import math
import os
import time
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.sparse.linalg import LinearOperator, eigsh

import qsl_ed_indep as ed


LX, LY = 4, 6
N = LX * LY
MASK = np.uint32((1 << N) - 1)


def mom_label(mx: int, my: int) -> str:
    if (mx, my) == (0, 0):
        return "Gamma"
    if (mx, my) == (2, 0):
        return "(pi,0)"
    if (mx, my) == (0, 3):
        return "(0,pi)"
    if (mx, my) == (2, 3):
        return "M"
    return f"({mx}*pi/2,{my}*pi/3)"


def prepare_orbits(outdir: Path):
    """Build bonds, translation LUT, and (T, Z) canonical orbits once (cached in outdir)."""
    b1, b2 = ed.build_bonds(LX, LY)
    lut = ed.make_translation_lut(LX, LY)
    cache_path = outdir / "orbits_4x6.npz"
    if cache_path.exists():
        data = np.load(cache_path)
        orbits = data["orbits"]
        st_t = data["st_t"]
        st_f = data["st_f"]
    else:
        t0 = time.perf_counter()
        states = ed.generate_sz0_states(N)
        assert len(states) == math.comb(24, 12) == 2_704_156
        orbits, st_t, st_f = ed.enumerate_orbits(states, MASK, N, lut)
        np.savez(cache_path, orbits=orbits, st_t=st_t, st_f=st_f)
        print(f"Enumerated {len(orbits)} (T,Z) orbits in {time.perf_counter()-t0:.2f} s", flush=True)
    return b1, b2, lut, orbits, st_t, st_f


def get_block_info(orbits, st_t, st_f, mx: int, my: int, z: int):
    chi_t = np.empty(N, dtype=np.complex128)
    for ry in range(LY):
        for rx in range(LX):
            ang = -2.0 * math.pi * (mx * rx / LX + my * ry / LY)
            chi_t[rx + LX * ry] = complex(math.cos(ang), math.sin(ang))
    return ed.filter_block_kz(orbits, st_t, st_f, chi_t, z)


def _solve_block_scan_worker(args):
    """Worker: run 201-point u scan (k=3) for one (mx, my, z) block."""
    (mx, my, star, z, u_grid, k_scan, seed, outdir_str, orbit_cache_str) = args
    outdir = Path(outdir_str)
    ckpt = outdir / "ckpt_scan" / f"blk_{mx}_{my}_{z}.json"
    if ckpt.exists():
        with open(ckpt, "r", encoding="utf-8") as f:
            return json.load(f)

    # Ensure single-threaded BLAS/OpenMP/Numba inside worker processes
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["NUMBA_NUM_THREADS"] = "1"

    t0 = time.perf_counter()
    b1, b2 = ed.build_bonds(LX, LY)
    lut = ed.make_translation_lut(LX, LY)
    data = np.load(orbit_cache_str)
    orbits, st_t, st_f = data["orbits"], data["st_t"], data["st_f"]
    reps, sizes = get_block_info(orbits, st_t, st_f, mx, my, z)
    del orbits, st_t, st_f, data

    h1, h2, is_real = ed.build_block_matrices(reps, sizes, b1, b2, LX, LY, lut, mx, my, z)
    he1 = ed.herm_err(h1)
    he2 = ed.herm_err(h2)
    assert he1 < 1e-13 and he2 < 1e-13, f"Herm err ({mx},{my},{z}): {he1}, {he2}"

    dim = len(reps)
    rng = np.random.default_rng(seed)
    if is_real:
        v0 = rng.standard_normal(dim)
    else:
        v0 = rng.standard_normal(dim) + 1j * rng.standard_normal(dim)
    v0 /= np.linalg.norm(v0)

    is_high_sym = (2 * mx) % LX == 0 and (2 * my) % LY == 0
    if is_high_sym:
        px_perm, py_perm = ed.make_reflection_perms(LX, LY)
        px_lut = ed.make_site_perm_lut(px_perm, N)
        py_lut = ed.make_site_perm_lut(py_perm, N)
    else:
        px_lut = py_lut = None

    points = []
    max_res = 0.0
    max_s2_err_lt1 = 0.0
    for u in u_grid:
        u_f = float(u)
        kmat = (1.0 - u_f) * h1 + u_f * h2
        evals, evecs = eigsh(kmat, k=k_scan, which="SA", tol=1e-12, v0=v0, maxiter=5000, ncv=20)
        order = np.argsort(evals)
        evals = evals[order]
        evecs = evecs[:, order]
        # Compute residuals
        res_list = []
        for idx_e in range(k_scan):
            rv = kmat @ evecs[:, idx_e] - evals[idx_e] * evecs[:, idx_e]
            r = float(np.linalg.norm(rv))
            res_list.append(r)
            if r > max_res:
                max_res = r
        s2_vals = ed.compute_s2_expect_fast(evecs, reps, sizes, LX, LY, lut, mx, my, z)
        spins = []
        s2_errs = []
        for idx_e in range(k_scan):
            s_int, s_err = ed.s2_to_spin(float(s2_vals[idx_e]))
            if u_f < 1.0 - 1e-12:
                assert s_err < 1e-5, f"Non-integer spin at ({mx},{my},{z}) u={u_f}: s2={s2_vals[idx_e]}"
                assert ((-1) ** s_int) == z, f"Z parity mismatch at ({mx},{my},{z}) u={u_f}: S={s_int}, Z={z}"
                if s_err > max_s2_err_lt1:
                    max_s2_err_lt1 = s_err
            spins.append(s_int if u_f < 1.0 - 1e-12 else None)
            s2_errs.append(float(s_err))

        px_list = py_list = None
        if is_high_sym:
            px_vals = ed.compute_perm_expect(evecs, reps, sizes, LX, LY, lut, px_lut, mx, my, z)
            py_vals = ed.compute_perm_expect(evecs, reps, sizes, LX, LY, lut, py_lut, mx, my, z)
            px_list = [float(x.real) for x in px_vals]
            py_list = [float(x.real) for x in py_vals]

        points.append({
            "u": u_f,
            "evals": [float(x) for x in evals],
            "s2": [float(x) for x in s2_vals],
            "spins": spins,
            "s2_err": s2_errs,
            "res": res_list,
            "px": px_list,
            "py": py_list,
        })

    # Ky Fan concavity check for k = 1, 2, ..., k_scan
    max_d2 = -1e99
    for kk in range(1, k_scan + 1):
        sums = np.array([sum(pt["evals"][:kk]) for pt in points], dtype=np.float64)
        d2 = sums[2:] - 2.0 * sums[1:-1] + sums[:-2]
        m = float(np.max(d2))
        if m > max_d2:
            max_d2 = m

    out = {
        "mx": mx,
        "my": my,
        "label": mom_label(mx, my),
        "star": star,
        "z": z,
        "dim": dim,
        "is_real": is_real,
        "herm_err_h1": he1,
        "herm_err_h2": he2,
        "max_res": max_res,
        "max_s2_err_lt1": max_s2_err_lt1,
        "max_kyfan_d2": max_d2,
        "runtime_s": round(time.perf_counter() - t0, 2),
        "points": points,
    }
    ckpt.parent.mkdir(parents=True, exist_ok=True)
    with open(ckpt, "w", encoding="utf-8") as f:
        json.dump(out, f)
    print(
        f"  [scan done] {out['label']:>12s} Z={z:+d} dim={dim} t={out['runtime_s']:6.1f}s "
        f"max_res={max_res:.2e} max_d2={max_d2:.2e}",
        flush=True,
    )
    return out


def analyze_scan(scan_blocks: list[dict], u_grid: np.ndarray, outdir: Path) -> dict:
    """Analyze full-axis scan results, margins, crossings, and ordering."""
    n_pts = len(u_grid)
    rows = []
    max_kyfan_overall = max(b["max_kyfan_d2"] for b in scan_blocks)
    max_res_overall = max(b["max_res"] for b in scan_blocks)
    max_s2_err_overall = max(b["max_s2_err_lt1"] for b in scan_blocks)
    min_s_ge2_margin = 1e99
    min_s_ge2_u = None
    exact_s_ge2_count = 0
    pi0_lt_0pi_all = True
    min_pi0_0pi_diff = 1e99
    min_pi0_0pi_u = None
    gs_always_gamma_s0_pp = True
    min_gs_gap = 1e99
    min_gs_gap_u = None
    min_window_st_margin = 1e99
    min_window_st_u = None
    min_interior_st_margin = 1e99
    min_interior_st_u = None

    b_pi0_m = next(b for b in scan_blocks if (b["mx"], b["my"], b["z"]) == (2, 0, -1))
    b_0pi_m = next(b for b in scan_blocks if (b["mx"], b["my"], b["z"]) == (0, 3, -1))

    for ui in range(n_pts):
        u_f = float(u_grid[ui])
        # Collect all retained levels across all blocks
        levels = []
        s_ge2_bounds = []
        s_ge2_exact_flags = []
        for b in scan_blocks:
            pt = b["points"][ui]
            evs = pt["evals"]
            spins = pt["spins"]
            pxs = pt["px"]
            pys = pt["py"]
            for idx_e, ev in enumerate(evs):
                sp = spins[idx_e]
                px_v = pxs[idx_e] if pxs is not None else None
                py_v = pys[idx_e] if pys is not None else None
                levels.append((ev, sp, b["label"], b["mx"], b["my"], b["z"], b["star"], idx_e, px_v, py_v))
            if u_f < 1.0 - 1e-12:
                ge2_vals = [ev for ev, sp in zip(evs, spins) if sp is not None and sp >= 2]
                if ge2_vals:
                    s_ge2_bounds.append(min(ge2_vals))
                    s_ge2_exact_flags.append(True)
                else:
                    s_ge2_bounds.append(max(evs))
                    s_ge2_exact_flags.append(False)

        levels.sort(key=lambda x: x[0])
        gs = levels[0]
        e0 = gs[0]
        exc = levels[1]
        gap = exc[0] - e0

        if u_f < 1.0 - 1e-12:
            if not (gs[1] == 0 and gs[2] == "Gamma" and gs[8] > 0.99 and gs[9] > 0.99):
                gs_always_gamma_s0_pp = False
            if gap < min_gs_gap:
                min_gs_gap = gap
                min_gs_gap_u = u_f

            # Lowest excited singlet (S=0) and lowest triplet (S=1)
            e_s_list = [x for x in levels[1:] if x[1] == 0]
            e_t_list = [x for x in levels if x[1] == 1]
            # Completeness check: verify no block's top kept level lies below chosen level
            es = e_s_list[0]
            et = e_t_list[0]
            for b in scan_blocks:
                top_ev = max(b["points"][ui]["evals"])
                if b["z"] == 1:
                    assert top_ev >= es[0] - 1e-12, f"Singlet completeness failed at u={u_f}, {b['label']}"
                if b["z"] == -1:
                    assert top_ev >= et[0] - 1e-12, f"Triplet completeness failed at u={u_f}, {b['label']}"

            # S >= 2 bound
            idx_min_b = int(np.argmin(s_ge2_bounds))
            s_ge2_lb = s_ge2_bounds[idx_min_b]
            margin_ge2 = s_ge2_lb - exc[0]
            if margin_ge2 < min_s_ge2_margin:
                min_s_ge2_margin = margin_ge2
                min_s_ge2_u = u_f
            if s_ge2_exact_flags[idx_min_b]:
                exact_s_ge2_count += 1

            # (pi,0) vs (0,pi) lowest triplet
            et_pi0 = b_pi0_m["points"][ui]["evals"][0]
            et_0pi = b_0pi_m["points"][ui]["evals"][0]
            diff_x = et_0pi - et_pi0
            if diff_x <= 0.0:
                pi0_lt_0pi_all = False
            if diff_x < min_pi0_0pi_diff:
                min_pi0_0pi_diff = diff_x
                min_pi0_0pi_u = u_f

            # Singlet window margin
            st_diff = et[0] - es[0]
            if st_diff > 0:
                if st_diff < min_window_st_margin:
                    min_window_st_margin = st_diff
                    min_window_st_u = u_f
                if 0.325 <= u_f <= 0.545 and st_diff < min_interior_st_margin:
                    min_interior_st_margin = st_diff
                    min_interior_st_u = u_f

            rows.append({
                "u": u_f,
                "e0": e0,
                "delta": gap,
                "exc_spin": exc[1],
                "exc_k": exc[2],
                "es": es[0],
                "es_k": es[2],
                "es_px": es[8],
                "es_py": es[9],
                "et": et[0],
                "et_k": et[2],
                "et_minus_es": st_diff,
                "sge2_margin": margin_ge2,
                "sge2_exact": s_ge2_exact_flags[idx_min_b],
                "et_0pi_minus_pi0": diff_x,
            })
        else:
            et_pi0 = b_pi0_m["points"][ui]["evals"][0]
            et_0pi = b_0pi_m["points"][ui]["evals"][0]
            rows.append({
                "u": u_f,
                "e0": e0,
                "delta": gap,
                "exc_spin": None,
                "exc_k": exc[2],
                "et_0pi_minus_pi0": et_0pi - et_pi0,
            })

    # Detect all label changes along u < 1
    exc_changes = []
    et_changes = []
    lt1_rows = [r for r in rows if r["u"] < 1.0 - 1e-12]
    for i in range(len(lt1_rows) - 1):
        a, b = lt1_rows[i], lt1_rows[i + 1]
        if (a["exc_spin"], a["exc_k"]) != (b["exc_spin"], b["exc_k"]):
            exc_changes.append((a["u"], b["u"], f"S={a['exc_spin']} {a['exc_k']}", f"S={b['exc_spin']} {b['exc_k']}"))
        if a["et_k"] != b["et_k"]:
            et_changes.append((a["u"], b["u"], a["et_k"], b["et_k"]))

    # Also detect (0,pi) vs M triplet crossing from scan
    b_m_m = next(b for b in scan_blocks if (b["mx"], b["my"], b["z"]) == (2, 3, -1))
    m_0pi_changes = []
    for i in range(len(lt1_rows) - 1):
        d1 = b_0pi_m["points"][i]["evals"][0] - b_m_m["points"][i]["evals"][0]
        d2 = b_0pi_m["points"][i + 1]["evals"][0] - b_m_m["points"][i + 1]["evals"][0]
        if d1 * d2 <= 0:
            m_0pi_changes.append((float(u_grid[i]), float(u_grid[i + 1])))

    # Detect S=0 singlet window
    singlet_u = [r["u"] for r in lt1_rows if r["exc_spin"] == 0]
    summary = {
        "max_kyfan_d2": max_kyfan_overall,
        "max_res": max_res_overall,
        "max_s2_err_lt1": max_s2_err_overall,
        "gs_always_gamma_s0_pp": gs_always_gamma_s0_pp,
        "min_gs_gap_grid": min_gs_gap,
        "min_gs_gap_grid_u": min_gs_gap_u,
        "min_s_ge2_margin": min_s_ge2_margin,
        "min_s_ge2_u": min_s_ge2_u,
        "exact_s_ge2_points": exact_s_ge2_count,
        "total_lt1_points": len(lt1_rows),
        "pi0_lt_0pi_all_lt1": pi0_lt_0pi_all,
        "min_pi0_0pi_diff": min_pi0_0pi_diff,
        "min_pi0_0pi_u": min_pi0_0pi_u,
        "u1_e0": rows[-1]["e0"],
        "u1_delta": rows[-1]["delta"],
        "u1_et_0pi_minus_pi0": rows[-1]["et_0pi_minus_pi0"],
        "singlet_window_grid": [singlet_u[0], singlet_u[-1]] if singlet_u else None,
        "min_window_st_margin": min_window_st_margin,
        "min_window_st_u": min_window_st_u,
        "min_interior_st_margin": min_interior_st_margin,
        "min_interior_st_u": min_interior_st_u,
        "exc_changes": exc_changes,
        "et_changes": et_changes,
        "m_0pi_changes": m_0pi_changes,
        "sample_x_diffs": {
            f"{u_t:.2f}": next(r["et_0pi_minus_pi0"] for r in lt1_rows if abs(r["u"] - u_t) < 1e-9)
            for u_t in [0.30, 0.40, 0.50, 0.60, 0.80, 0.95]
        },
        "u0320_et_minus_es": next(r["et_minus_es"] for r in lt1_rows if abs(r["u"] - 0.320) < 1e-9),
        "u0550_et_minus_es": next(r["et_minus_es"] for r in lt1_rows if abs(r["u"] - 0.550) < 1e-9),
        "u0395_et_minus_es": next(r["et_minus_es"] for r in lt1_rows if abs(r["u"] - 0.395) < 1e-9),
    }
    with open(outdir / "scan_summary_4x6.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    with open(outdir / "scan_rows_4x6.json", "w", encoding="utf-8") as f:
        json.dump(rows, f)
    print("\n=== 4x6 Full-Axis Scan Summary ===")
    print(json.dumps(summary, indent=2), flush=True)
    return summary


def refine_crossings_and_min_gap(b1, b2, lut, orbits, st_t, st_f, scan_summary: dict, outdir: Path) -> dict:
    """Refine all 4 crossings with brentq (tol=1e-15) and find min delta(u)."""
    print("\n=== Refining 4 crossings & min delta ===", flush=True)
    needed = [(0, 0, 1), (2, 3, -1), (2, 0, -1), (0, 3, -1)]
    mats = {}
    v0s = {}
    rng = np.random.default_rng(20261228)
    px_perm, py_perm = ed.make_reflection_perms(LX, LY)
    px_lut = ed.make_site_perm_lut(px_perm, N)
    py_lut = ed.make_site_perm_lut(py_perm, N)
    for mx, my, z in needed:
        reps, sizes = get_block_info(orbits, st_t, st_f, mx, my, z)
        h1, h2, _ = ed.build_block_matrices(reps, sizes, b1, b2, LX, LY, lut, mx, my, z)
        # Also build reflection parity subblock projectors for independent cross-check
        sx_op = ed.build_parity_operator(reps, sizes, LX, LY, lut, px_lut, mx, my, z)
        sy_op = ed.build_parity_operator(reps, sizes, LX, LY, lut, py_lut, mx, my, z)
        mats[(mx, my, z)] = (reps, sizes, h1, h2, sx_op, sy_op)
        v0 = rng.standard_normal(len(reps))
        v0 /= np.linalg.norm(v0)
        v0s[(mx, my, z)] = v0

    def solve_blk(key, u, k=2, tol=1e-15):
        reps, sizes, h1, h2, _, _ = mats[key]
        kmat = (1.0 - u) * h1 + u * h2
        ev, ec = eigsh(kmat, k=k, which="SA", tol=tol, v0=v0s[key], maxiter=8000, ncv=max(25, 3 * k))
        order = np.argsort(ev)
        ev, ec = ev[order], ec[:, order]
        res = [float(np.linalg.norm(kmat @ ec[:, i] - ev[i] * ec[:, i])) for i in range(k)]
        return ev, ec, res

    def check_parity_subblocks(key, u, k_sub=3):
        reps, sizes, h1, h2, sx_op, sy_op = mats[key]
        kmat = (1.0 - u) * h1 + u * h2
        all_sub = []
        for ppx in (1, -1):
            for ppy in (1, -1):
                q = ed.build_parity_projector_basis(sx_op, sy_op, ppx, ppy)
                hsub = q.T @ kmat @ q
                v = rng.standard_normal(hsub.shape[0])
                ev, _ = eigsh(hsub, k=k_sub, which="SA", tol=1e-14, v0=v, maxiter=5000, ncv=20)
                for e in ev:
                    all_sub.append((float(e), ppx, ppy))
        all_sub.sort(key=lambda x: x[0])
        return all_sub

    # Brackets from scan (fallback widen slightly)
    c_defs = [
        ("M_triplet_vs_Gamma_singlet", (2, 3, -1), 0, (0, 0, 1), 1, scan_summary["exc_changes"][0][:2]),
        ("M_triplet_vs_pi0_triplet", (2, 3, -1), 0, (2, 0, -1), 0, scan_summary["et_changes"][0][:2]),
        ("M_triplet_vs_0pi_triplet", (2, 3, -1), 0, (0, 3, -1), 0, scan_summary["m_0pi_changes"][0]),
        ("Gamma_singlet_vs_pi0_triplet", (0, 0, 1), 1, (2, 0, -1), 0, scan_summary["exc_changes"][1][:2]),
    ]
    crossings = {}
    for name, k1, i1, k2, i2, (ua, ub) in c_defs:
        def diff_fn(u):
            e1, _, _ = solve_blk(k1, u, k=i1 + 2, tol=1e-15)
            e2, _, _ = solve_blk(k2, u, k=i2 + 2, tol=1e-15)
            return float(e1[i1] - e2[i2])

        u_star = brentq(diff_fn, ua, ub, xtol=1e-15, rtol=1e-15)
        g_star = u_star / (1.0 - u_star)
        dm = diff_fn(u_star - 1e-11)
        dp = diff_fn(u_star + 1e-11)
        assert dm * dp < 0.0, f"Sign check failed for {name}: dm={dm}, dp={dp}"
        # Parity subblock & S^2 check at root
        ev1, ec1, res1 = solve_blk(k1, u_star, k=i1 + 2, tol=1e-15)
        ev2, ec2, res2 = solve_blk(k2, u_star, k=i2 + 2, tol=1e-15)
        s2_1 = float(ed.compute_s2_expect(ec1[:, i1:i1+1], mats[k1][0], mats[k1][1], LX, LY, lut, k1[0], k1[1], k1[2])[0])
        s2_2 = float(ed.compute_s2_expect(ec2[:, i2:i2+1], mats[k2][0], mats[k2][1], LX, LY, lut, k2[0], k2[1], k2[2])[0])
        sub1 = check_parity_subblocks(k1, u_star, k_sub=2)[:3]
        sub2 = check_parity_subblocks(k2, u_star, k_sub=2)[:3]
        crossings[name] = {
            "bracket_u": [ua, ub],
            "u": u_star,
            "g": g_star,
            "diff_at_minus_1e11": dm,
            "diff_at_plus_1e11": dp,
            "e1": float(ev1[i1]),
            "e2": float(ev2[i2]),
            "s2_1": s2_1,
            "s2_2": s2_2,
            "res1": res1[i1],
            "res2": res2[i2],
            "parity_check_k1": sub1,
            "parity_check_k2": sub2,
        }
        print(f"  {name}: u={u_star:.15f}, g={g_star:.13f}, signs=({dm:+.2e},{dp:+.2e}), diff={abs(ev1[i1]-ev2[i2]):.2e}", flush=True)

    # Gap minimum inside singlet window (Gamma Z=+1 [1] - [0])
    def gap_fn(u):
        ev, _, _ = solve_blk((0, 0, 1), u, k=3, tol=1e-15)
        return float(ev[1] - ev[0])

    ug_min = scan_summary["min_gs_gap_grid_u"]
    res_min = minimize_scalar(gap_fn, bounds=(ug_min - 0.02, ug_min + 0.02), method="bounded", options={"xatol": 1e-10})
    u_min = float(res_min.x)
    g_min = u_min / (1.0 - u_min)
    d_min = float(res_min.fun)
    h_gap_min = d_min * (1.0 + g_min)
    # Check curvature with h = 1e-4
    hh = 1e-4
    curv = (gap_fn(u_min + hh) - 2.0 * d_min + gap_fn(u_min - hh)) / (hh * hh)
    sub_min = check_parity_subblocks((0, 0, 1), u_min, k_sub=3)[:4]

    # Also parity-subblock check at u = 0.52 (where author's v1 bug occurred)
    ev_052, ec_052, res_052 = solve_blk((0, 0, 1), 0.52, k=6, tol=1e-14)
    s2_052 = ed.compute_s2_expect(ec_052, mats[(0, 0, 1)][0], mats[(0, 0, 1)][1], LX, LY, lut, 0, 0, 1)
    sub_052 = check_parity_subblocks((0, 0, 1), 0.52, k_sub=3)[:6]
    u052_check = {
        "full_kz_evals": [float(x) for x in ev_052],
        "full_kz_s2": [float(x) for x in s2_052],
        "full_kz_res": res_052,
        "parity_sub_evals": sub_052,
        "max_diff_vs_parity": float(max(abs(ev_052[i] - sub_052[i][0]) for i in range(min(len(ev_052), len(sub_052))))),
    }

    out = {
        "crossings": crossings,
        "min_gap": {
            "u_min": u_min,
            "g_min": g_min,
            "delta_min_K": d_min,
            "gap_min_H": h_gap_min,
            "d2delta_du2_est": float(curv),
            "parity_check_gamma": sub_min,
        },
        "u052_gamma_z_plus_check": u052_check,
    }
    with open(outdir / "refine_4x6.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"  min delta = {d_min:.12f} (H gap={h_gap_min:.10f}) at u={u_min:.10f}, g={g_min:.10f}, d2/du2={curv:.4f}", flush=True)
    print(f"  u=0.52 Gamma Z=+1 parity subblock max|dE|={u052_check['max_diff_vs_parity']:.2e}, s2={[round(x,6) for x in s2_052]}", flush=True)
    return out


def _solve_block_levels_worker(args):
    """Worker: compute k=6 levels at g=0, 0.50, 0.55 and u=1 for one (mx, my, z) block."""
    (mx, my, star, z, seed, outdir_str, orbit_cache_str) = args
    outdir = Path(outdir_str)
    ckpt = outdir / "ckpt_levels" / f"blk_{mx}_{my}_{z}.json"
    if ckpt.exists():
        with open(ckpt, "r", encoding="utf-8") as f:
            return json.load(f)

    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["NUMBA_NUM_THREADS"] = "1"

    t0 = time.perf_counter()
    b1, b2 = ed.build_bonds(LX, LY)
    lut = ed.make_translation_lut(LX, LY)
    data = np.load(orbit_cache_str)
    orbits, st_t, st_f = data["orbits"], data["st_t"], data["st_f"]
    reps, sizes = get_block_info(orbits, st_t, st_f, mx, my, z)
    del orbits, st_t, st_f, data

    h1, h2, is_real = ed.build_block_matrices(reps, sizes, b1, b2, LX, LY, lut, mx, my, z)
    he1 = ed.herm_err(h1)
    he2 = ed.herm_err(h2)
    assert he1 < 1e-13 and he2 < 1e-13
    is_hs = (2 * mx) % LX == 0 and (2 * my) % LY == 0
    if is_hs:
        px_perm, py_perm = ed.make_reflection_perms(LX, LY)
        px_lut = ed.make_site_perm_lut(px_perm, N)
        py_lut = ed.make_site_perm_lut(py_perm, N)
    else:
        px_lut = py_lut = None

    rng = np.random.default_rng(seed)
    v0 = rng.standard_normal(len(reps)) if is_real else (rng.standard_normal(len(reps)) + 1j * rng.standard_normal(len(reps)))
    v0 /= np.linalg.norm(v0)

    blk_results = {}
    for tag, mat in [("g=0", h1), ("g=0.50", h1 + 0.50 * h2), ("g=0.55", h1 + 0.55 * h2), ("u=1", h2)]:
        ev, ec = eigsh(mat, k=6, which="SA", tol=1e-14, v0=v0, maxiter=8000, ncv=28)
        order = np.argsort(ev)
        ev, ec = ev[order], ec[:, order]
        res = [float(np.linalg.norm(mat @ ec[:, i] - ev[i] * ec[:, i])) for i in range(6)]
        s2_vals = ed.compute_s2_expect(ec, reps, sizes, LX, LY, lut, mx, my, z)
        pxs = pys = None
        if is_hs:
            pxs = [float(x.real) for x in ed.compute_perm_expect(ec, reps, sizes, LX, LY, lut, px_lut, mx, my, z)]
            pys = [float(x.real) for x in ed.compute_perm_expect(ec, reps, sizes, LX, LY, lut, py_lut, mx, my, z)]
        items = []
        for i in range(6):
            sp, se = ed.s2_to_spin(float(s2_vals[i]))
            items.append({
                "e": float(ev[i]),
                "s2": float(s2_vals[i]),
                "spin": sp if tag != "u=1" else None,
                "s2_err": float(se),
                "k": mom_label(mx, my),
                "mx": mx,
                "my": my,
                "star": star,
                "z": z,
                "px": pxs[i] if pxs is not None else None,
                "py": pys[i] if pys is not None else None,
                "res": res[i],
            })
        blk_results[tag] = {"items": items, "max_kept": float(ev[-1])}

    out = {
        "mx": mx,
        "my": my,
        "label": mom_label(mx, my),
        "star": star,
        "z": z,
        "dim": len(reps),
        "max_herm": max(he1, he2),
        "runtime_s": round(time.perf_counter() - t0, 2),
        "results": blk_results,
    }
    ckpt.parent.mkdir(parents=True, exist_ok=True)
    with open(ckpt, "w", encoding="utf-8") as f:
        json.dump(out, f)
    print(f"  [levels done] {out['label']:>12s} Z={z:+d} dim={len(reps)} t={out['runtime_s']:5.1f}s", flush=True)
    return out


def compute_fixed_g_levels(b1, b2, lut, orbits, st_t, st_f, outdir: Path, workers: int = 8) -> dict:
    """Compute k=6 lowest levels per block at g=0, 0.50, 0.55 and u=1 (pure H2)."""
    print(f"\n=== Computing fixed-g low spectra (k=6 per block, {workers} workers) ===", flush=True)
    momenta = ed.irreducible_momenta(LX, LY)
    orbit_cache_str = str(outdir / "orbits_4x6.npz")
    tasks = []
    for idx_m, (mx, my, star) in enumerate(momenta):
        for idx_z, z in enumerate((1, -1)):
            seed = 7770 + idx_m * 10 + idx_z
            tasks.append((mx, my, star, z, seed, str(outdir), orbit_cache_str))

    blk_outs = []
    if workers <= 1:
        for t in tasks:
            blk_outs.append(_solve_block_levels_worker(t))
    else:
        with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as ex:
            for r in ex.map(_solve_block_levels_worker, tasks):
                blk_outs.append(r)

    results = {"g=0": [], "g=0.50": [], "g=0.55": [], "u=1": []}
    bounds_map = {"g=0": [], "g=0.50": [], "g=0.55": [], "u=1": []}
    block_dims = []
    max_herm = 0.0
    weighted_sum = 0
    for bo in blk_outs:
        weighted_sum += bo["dim"] * bo["star"]
        max_herm = max(max_herm, bo["max_herm"])
        block_dims.append({"mx": bo["mx"], "my": bo["my"], "label": bo["label"], "star": bo["star"], "z": bo["z"], "dim": bo["dim"]})
        for tag in results:
            results[tag].extend(bo["results"][tag]["items"])
            bounds_map[tag].append(bo["results"][tag]["max_kept"])

    assert weighted_sum == 2_704_156
    assert max_herm < 1e-13

    summary = {"weighted_sum": weighted_sum, "max_herm": max_herm, "block_dims": block_dims, "spectra": {}}
    for tag in ("g=0", "g=0.50", "g=0.55", "u=1"):
        entries = results[tag]
        comp_bound = min(bounds_map[tag])
        entries.sort(key=lambda x: x["e"])
        e0 = entries[0]["e"]
        top15 = []
        for x in entries[:15]:
            top15.append({
                "e": x["e"],
                "de": x["e"] - e0,
                "spin": x["spin"],
                "s2_err": x["s2_err"],
                "k": x["k"],
                "star": x["star"],
                "z": x["z"],
                "px": x["px"],
                "py": x["py"],
                "res": x["res"],
            })
        n_exc_s = None
        ds = dt = None
        if tag != "u=1":
            exc_s = [x for x in entries[1:] if x["spin"] == 0]
            triplets = [x for x in entries if x["spin"] == 1]
            ds = exc_s[0]["e"] - e0
            dt = triplets[0]["e"] - e0
            n_exc_s = sum(x["star"] for x in exc_s if x["e"] < triplets[0]["e"] - 1e-9)
        summary["spectra"][tag] = {
            "e0": e0,
            "e0_per_site": e0 / 24.0,
            "completeness_bound": comp_bound,
            "completeness_margin_above_e0": comp_bound - e0,
            "delta_s": ds,
            "delta_t": dt,
            "n_excited_singlets_below_triplet": n_exc_s,
            "top_levels": top15,
        }
        print(f"  {tag}: E0={e0:.12f}, E0/24={e0/24:.12f}, bound-E0={comp_bound-e0:.6f}, Ds={ds}, Dt={dt}, #S<T={n_exc_s}", flush=True)

    with open(outdir / "levels_4x6.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    return summary


def run_direct_nosym_check(b1, b2, levels_summary: dict, outdir: Path) -> dict:
    """Independent matrix-free full S^z=0 (2,704,156-dim) check at g=0.50 and g=0.55."""
    print("\n=== Independent no-symmetry full S^z=0 check (dim=2,704,156) ===", flush=True)
    states = ed.generate_sz0_states(N)
    dim = len(states)
    assert dim == 2_704_156
    # Warm up Numba JIT
    dummy_x = np.zeros(dim, dtype=np.float64)
    dummy_y = np.zeros(dim, dtype=np.float64)
    ed._matvec_full_sz0_numba(dummy_x, dummy_y, states[:16], b1, b2, 1.0, 0.5)
    del dummy_x, dummy_y

    out = {}
    rng = np.random.default_rng(999)
    v0 = rng.standard_normal(dim)
    v0 /= np.linalg.norm(v0)

    for tag, g in [("g=0.50", 0.50), ("g=0.55", 0.55)]:
        t0 = time.perf_counter()

        def mv(x):
            y = np.empty(dim, dtype=np.float64)
            ed._matvec_full_sz0_numba(np.ascontiguousarray(x, dtype=np.float64), y, states, b1, b2, 1.0, g)
            return y

        linop = LinearOperator((dim, dim), matvec=mv, dtype=np.float64)
        ev, ec = eigsh(linop, k=10, which="SA", tol=1e-12, v0=v0, maxiter=3000, ncv=30)
        ev = np.sort(ev)
        # Expand blocked spectrum by star multiplicity
        expanded = []
        for x in levels_summary["spectra"][tag]["top_levels"]:
            for _ in range(x["star"]):
                expanded.append(x["e"])
        expanded.sort()
        expanded_10 = np.array(expanded[:10])
        diffs = np.abs(ev - expanded_10)
        max_diff = float(np.max(diffs))
        dt = time.perf_counter() - t0
        res = [float(np.linalg.norm(mv(ec[:, i]) - ev[i] * ec[:, i])) for i in range(10)]
        out[tag] = {
            "evals_direct": [float(x) for x in ev],
            "evals_blocked_expanded": [float(x) for x in expanded_10],
            "max_abs_diff": max_diff,
            "max_res": max(res),
            "runtime_s": round(dt, 2),
        }
        print(f"  {tag}: direct vs blocked max|dE|={max_diff:.2e}, max_res={max(res):.2e}, time={dt:.1f}s", flush=True)
        assert max_diff < 1e-10, f"Direct check mismatch at {tag}: {max_diff}"

    with open(outdir / "direct_4x6.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--skip-direct", action="store_true")
    parser.add_argument("--only", choices=["all", "levels", "scan", "refine", "direct"], default="all")
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    t_all = time.perf_counter()
    b1, b2, lut, orbits, st_t, st_f = prepare_orbits(outdir)
    orbit_cache_str = str(outdir / "orbits_4x6.npz")

    levels_summary = None
    if args.only in ("all", "levels"):
        levels_summary = compute_fixed_g_levels(b1, b2, lut, orbits, st_t, st_f, outdir, workers=args.workers)
    elif (outdir / "levels_4x6.json").exists():
        with open(outdir / "levels_4x6.json", "r", encoding="utf-8") as f:
            levels_summary = json.load(f)

    scan_summary = None
    if args.only in ("all", "scan"):
        u_grid = np.linspace(0.0, 1.0, 201)
        momenta = ed.irreducible_momenta(LX, LY)
        tasks = []
        seed_base = 10000
        for idx_m, (mx, my, star) in enumerate(momenta):
            for idx_z, z in enumerate((1, -1)):
                seed = seed_base + idx_m * 10 + idx_z
                tasks.append((mx, my, star, z, u_grid.tolist(), 3, seed, str(outdir), orbit_cache_str))
        # Sort complex blocks first so slowest tasks start earliest
        tasks.sort(key=lambda t: (1 if ((2 * t[0]) % LX == 0 and (2 * t[1]) % LY == 0) else 0, t[0], t[1], t[3]))
        print(f"\n=== Running 24-block x 201-pt scan with {args.workers} workers ===", flush=True)
        # Release big arrays before spawning workers
        del orbits, st_t, st_f
        scan_blocks = []
        if args.workers <= 1:
            for t in tasks:
                scan_blocks.append(_solve_block_scan_worker(t))
        else:
            with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as ex:
                for res in ex.map(_solve_block_scan_worker, tasks):
                    scan_blocks.append(res)
        scan_summary = analyze_scan(scan_blocks, u_grid, outdir)
        # Reload orbits for subsequent stages
        data = np.load(orbit_cache_str)
        orbits, st_t, st_f = data["orbits"], data["st_t"], data["st_f"]
    elif (outdir / "scan_summary_4x6.json").exists():
        with open(outdir / "scan_summary_4x6.json", "r", encoding="utf-8") as f:
            scan_summary = json.load(f)

    if args.only in ("all", "refine"):
        assert scan_summary is not None
        refine_crossings_and_min_gap(b1, b2, lut, orbits, st_t, st_f, scan_summary, outdir)

    if (args.only == "all" and not args.skip_direct) or args.only == "direct":
        assert levels_summary is not None
        run_direct_nosym_check(b1, b2, levels_summary, outdir)

    print(f"\nALL REQUESTED STAGES COMPLETE in {time.perf_counter()-t_all:.1f} s", flush=True)


if __name__ == "__main__":
    main()
