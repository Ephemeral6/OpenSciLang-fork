"""Independent verification of 20261227-035100-gavinnull-bc6a.

Never runs or imports the author's scaling.py. Reads the 8 raw JSON geometries
from kelvin-flat-tcp and kelvin-curved-tcp as data only, and independently tests:
  1. Newell normals, planarity, cell volumes, normalized area S, combinatorial simplicity
  2. Edge nullspace lambda vs dihedral sine rule sin(alpha_k)
  3. Log-linear compatibility system: log(lambda_F) + omega . s (Lemmas 3 & 6)
  4. Unconstrained M from g_j + M t - g_i = lambda_F n_F, asymmetry, B = (M+M^T)/4,
     and comparison against rank.md closed-form M_closed = sum lam_F |F_F| n_F n_F^T / det L
  5. Exhaustive vertex B-power diagram check using rigorous bounding sphere with margin H = 1
     (in units of lambda_max(B) * V^{2/3})
  6. All 4 controls: non-simple cubic, A15 stretch diag(1,1,1.1) & shear x+=0.15z,
     edge lambda perturbation 1e-3, and A15 vertex jitter 1e-4.
"""

from __future__ import annotations

import json
import math
import os
import platform
import sys
import time
import numpy as np


def newell_normal_area(pts: np.ndarray) -> tuple[np.ndarray, float, float]:
    c = pts.mean(axis=0)
    nv = np.zeros(3, dtype=np.float64)
    k = len(pts)
    for i in range(k):
        nv += np.cross(pts[i] - c, pts[(i + 1) % k] - c)
    ln = float(np.linalg.norm(nv))
    area = 0.5 * ln
    n = nv / ln
    plan = float(np.max(np.abs((pts - c) @ n)))
    return n, area, plan


def verify_bc6a_structure(
    name: str,
    data: dict,
    lin_map: np.ndarray | None = None,
    jitter_amp: float = 0.0,
    jitter_seed: int = 123,
    edge_lam_perturb: float = 0.0,
) -> dict:
    t0 = time.perf_counter()
    L = np.array(data["lattice"], dtype=np.float64)
    verts = np.array(data["vertices_xyz"], dtype=np.float64)
    if lin_map is not None:
        # Row vectors: x_new = x @ A
        L = L @ lin_map
        verts = verts @ lin_map
    if jitter_amp > 0.0:
        rng = np.random.default_rng(jitter_seed)
        verts = verts + rng.normal(0.0, jitter_amp, size=verts.shape)
    if float(np.linalg.det(L)) < 0:
        L[0] = -L[0]
    vol_box = abs(float(np.linalg.det(L)))

    n_cells = int(data["cells"])
    n_verts = len(verts)
    films_raw = data["films"]
    n_films = len(films_raw)

    # Approximate cell centers for normal orientation
    cell_pts: list[list[np.ndarray]] = [[] for _ in range(n_cells)]
    for f in films_raw:
        ca, cb = int(f["cells"][0]), int(f["cells"][1])
        sh = np.array(f["shift"], dtype=np.int64)
        pts = np.array([verts[int(v)] + np.array(s, dtype=np.float64) @ L for v, s in f["verts"]], dtype=np.float64)
        cell_pts[ca].extend(pts)
        cell_pts[cb].extend(pts - sh @ L)
    cell_centers = np.array([np.mean(ps, axis=0) for ps in cell_pts], dtype=np.float64)

    films = []
    cell_vols = np.zeros(n_cells, dtype=np.float64)
    max_plan = 0.0
    total_area = 0.0
    edge_map: dict[tuple, list[tuple]] = {}

    for fidx, f in enumerate(films_raw):
        ca, cb = int(f["cells"][0]), int(f["cells"][1])
        sh = np.array(f["shift"], dtype=np.int64)
        fv = f["verts"]
        pts = np.array([verts[int(v)] + np.array(s, dtype=np.float64) @ L for v, s in fv], dtype=np.float64)
        n, area, plan = newell_normal_area(pts)
        max_plan = max(max_plan, plan)
        c_ab = (cell_centers[cb] + sh @ L) - cell_centers[ca]
        if float(np.dot(n, c_ab)) < 0:
            n = -n
        fc = pts.mean(axis=0)
        total_area += area
        cell_vols[ca] += float(np.dot(fc - cell_centers[ca], n)) * area / 3.0
        cell_vols[cb] += float(np.dot((fc - sh @ L) - cell_centers[cb], -n)) * area / 3.0
        films.append({
            "ca": ca, "cb": cb, "shift": sh, "pts": pts, "fc": fc,
            "n": n, "area": area, "plan": plan,
            "verts_raw": [(int(v), tuple(int(x) for x in s)) for v, s in fv],
        })
        k = len(fv)
        for i in range(k):
            v1, s1 = int(fv[i][0]), tuple(int(x) for x in fv[i][1])
            v2, s2 = int(fv[(i + 1) % k][0]), tuple(int(x) for x in fv[(i + 1) % k][1])
            if (v1, s1) > (v2, s2):
                v1, s1, v2, s2 = v2, s2, v1, s1
            ds = (s2[0] - s1[0], s2[1] - s1[1], s2[2] - s1[2])
            key = ((v1, (0, 0, 0)), (v2, ds))
            # Store shift subtracted from film to bring this edge to canonical frame
            edge_map.setdefault(key, []).append((fidx, (-s1[0], -s1[1], -s1[2])))

    # Combinatorial simplicity check
    edge_counts = set(len(v) for v in edge_map.values())
    assert edge_counts == {3}, f"{name}: edge counts {edge_counts}"
    vert_cells: list[set[tuple[int, tuple[int, int, int]]]] = [set() for _ in range(n_verts)]
    for fi in films:
        sh_f = fi["shift"]
        for vid, s in fi["verts_raw"]:
            vert_cells[vid].add((fi["ca"], (-s[0], -s[1], -s[2])))
            vert_cells[vid].add((fi["cb"], (int(sh_f[0]) - s[0], int(sh_f[1]) - s[1], int(sh_f[2]) - s[2])))
    vcell_counts = set(len(vc) for vc in vert_cells)
    assert vcell_counts == {4}, f"{name}: vertex cell counts {vcell_counts}"

    v_avg = vol_box / n_cells
    S_norm = (2.0 * total_area / n_cells) / (v_avg ** (2.0 / 3.0))
    vol_err_rel = float(np.max(np.abs(cell_vols - v_avg))) / v_avg

    # Step 2 & 3: Edge nullspace lambda vs sine rule, AND log-linear system:
    # For each edge e and each pair of incident films (f_a at shift s_a, f_b at shift s_b):
    #   (log lam_a + omega . (s_a @ L)) - (log lam_b + omega . (s_b @ L)) = log(r_a / r_b)
    # Fix log lam_0 = 0 to remove global scale. Unknowns: log lam_1..log lam_{F-1}, omega_x, omega_y, omega_z.
    max_sine_err = 0.0
    all_edge_lam_pos = True
    log_rows = []
    log_rhs = []

    edge_idx_counter = 0
    for key, inc in edge_map.items():
        cell_imgs: list[tuple[int, tuple[int, int, int]]] = []
        inc_info = []
        for fidx, sh_sub in inc:
            fi = films[fidx]
            c_a = (fi["ca"], sh_sub)
            c_b = (fi["cb"], (int(fi["shift"][0]) + sh_sub[0], int(fi["shift"][1]) + sh_sub[1], int(fi["shift"][2]) + sh_sub[2]))
            inc_info.append((fidx, sh_sub, c_a, c_b, fi["n"]))
            if c_a not in cell_imgs:
                cell_imgs.append(c_a)
            if c_b not in cell_imgs:
                cell_imgs.append(c_b)
        assert len(cell_imgs) == 3
        c0, c1, c2 = cell_imgs
        cyc_fidx, cyc_sh, cyc_n = [], [], []
        for u, w in [(c0, c1), (c1, c2), (c2, c0)]:
            for fidx, sh_sub, c_a, c_b, nvec in inc_info:
                if c_a == u and c_b == w:
                    cyc_fidx.append(fidx); cyc_sh.append(sh_sub); cyc_n.append(nvec)
                    break
                elif c_a == w and c_b == u:
                    cyc_fidx.append(fidx); cyc_sh.append(sh_sub); cyc_n.append(-nvec)
                    break
        Nmat = np.column_stack(cyc_n)
        _, _, vt = np.linalg.svd(Nmat)
        lam = vt[-1]
        if float(np.sum(lam)) < 0:
            lam = -lam
        if np.any(lam <= 0):
            all_edge_lam_pos = False
            lam = np.abs(lam) + 1e-30
        else:
            # Sine rule comparison
            sines = []
            for k in range(3):
                n_prev = cyc_n[(k - 1) % 3]
                n_next = -cyc_n[k]
                cos_ext = float(np.clip(np.dot(-n_prev, -n_next), -1.0, 1.0))
                sines.append(math.sqrt(max(0.0, 1.0 - cos_ext * cos_ext)))
            sines_a = np.array(sines) / max(sines)
            lam_opp = np.array([lam[(k + 1) % 3] for k in range(3)])
            lam_opp = lam_opp / float(np.max(lam_opp))
            max_sine_err = max(max_sine_err, float(np.max(np.abs(lam_opp - sines_a))))

        if edge_lam_perturb != 0.0 and edge_idx_counter == 0:
            lam = lam.copy()
            lam[0] *= (1.0 + edge_lam_perturb)
        edge_idx_counter += 1

        # Add 2 log-ratio equations: (0 vs 1) and (0 vs 2)
        for j in (1, 2):
            row = np.zeros((n_films - 1) + 3, dtype=np.float64)
            fa, fb = cyc_fidx[0], cyc_fidx[j]
            sa = np.array(cyc_sh[0], dtype=np.float64) @ L
            sb = np.array(cyc_sh[j], dtype=np.float64) @ L
            if fa > 0:
                row[fa - 1] += 1.0
            if fb > 0:
                row[fb - 1] -= 1.0
            row[n_films - 1 :] = sa - sb
            log_rows.append(row)
            log_rhs.append(math.log(float(lam[0]) / float(lam[j])))

    A_log = np.vstack(log_rows)
    b_log = np.array(log_rhs, dtype=np.float64)
    sol_log, _, rank_log, s_log = np.linalg.lstsq(A_log, b_log, rcond=None)
    edge_res = float(np.max(np.abs(A_log @ sol_log - b_log)))
    log_full_rank = (rank_log == A_log.shape[1])
    log_lam = np.zeros(n_films, dtype=np.float64)
    log_lam[1:] = sol_log[: n_films - 1]
    omega = sol_log[n_films - 1 :]
    omega_norm = float(np.linalg.norm(omega))
    lam_global = np.exp(log_lam)
    lam_global /= float(np.max(lam_global))

    # Step 4: Solve g_cb + M @ t - g_ca = lam_f * n_f (unconstrained 9 components of M)
    n_g = 3 * (n_cells - 1)
    A_grad = np.zeros((3 * n_films, n_g + 9), dtype=np.float64)
    b_grad = np.zeros(3 * n_films, dtype=np.float64)
    for fidx, fi in enumerate(films):
        ca, cb = fi["ca"], fi["cb"]
        tvec = fi["shift"].astype(np.float64) @ L
        for ax in range(3):
            r = 3 * fidx + ax
            if cb > 0:
                A_grad[r, 3 * (cb - 1) + ax] += 1.0
            if ca > 0:
                A_grad[r, 3 * (ca - 1) + ax] -= 1.0
            for j in range(3):
                A_grad[r, n_g + 3 * ax + j] += tvec[j]
            b_grad[r] = lam_global[fidx] * fi["n"][ax]
    sol_grad, _, rank_grad, _ = np.linalg.lstsq(A_grad, b_grad, rcond=None)
    grad_full_rank = (rank_grad == A_grad.shape[1])
    grad_res = float(np.linalg.norm(A_grad @ sol_grad - b_grad)) / float(np.linalg.norm(b_grad))
    g_cells = np.zeros((n_cells, 3), dtype=np.float64)
    g_cells[1:] = sol_grad[:n_g].reshape(n_cells - 1, 3)
    M_mat = sol_grad[n_g:].reshape(3, 3)
    M_asym = float(np.linalg.norm(M_mat - M_mat.T)) / float(np.linalg.norm(M_mat))

    # rank.md closed-form metric: M_closed = sum lam_F |F_F| n_F n_F^T / |det L|
    M_closed = np.zeros((3, 3), dtype=np.float64)
    for fidx, fi in enumerate(films):
        n = fi["n"]
        M_closed += lam_global[fidx] * fi["area"] * np.outer(n, n)
    M_closed /= vol_box
    M_closed_diff = float(np.linalg.norm(M_closed - M_mat)) / float(np.linalg.norm(M_mat))

    # B = (M + M^T) / 4
    M_sym = 0.5 * (M_mat + M_mat.T)
    B = 0.5 * M_sym
    b_eigs = np.linalg.eigvalsh(B)
    b_pd = bool(np.all(b_eigs > 0))
    B_norm = B / B[2, 2]

    # Step 5: Sites p_i = M_sym^{-1} g_i, joint solve for periodic weights w_i and global site shift tau
    p_cells = np.linalg.solve(M_sym, g_cells.T).T
    A_w = np.zeros((n_films, (n_cells - 1) + 3), dtype=np.float64)
    b_w = np.zeros(n_films, dtype=np.float64)
    for fidx, fi in enumerate(films):
        ca, cb = fi["ca"], fi["cb"]
        tvec = fi["shift"].astype(np.float64) @ L
        fc = fi["fc"]
        da = fc - p_cells[ca]
        db = fc - (p_cells[cb] + tvec)
        if cb > 0:
            A_w[fidx, cb - 1] += 1.0
        if ca > 0:
            A_w[fidx, ca - 1] -= 1.0
        A_w[fidx, n_cells - 1 :] = -2.0 * (B @ (da - db))
        b_w[fidx] = float(db @ B @ db - da @ B @ da)
    sol_w, _, _, _ = np.linalg.lstsq(A_w, b_w, rcond=None)
    w_cells = np.zeros(n_cells, dtype=np.float64)
    w_cells[1:] = sol_w[: n_cells - 1]
    p_cells = p_cells + sol_w[n_cells - 1 :]

    # Rigorous bounding-sphere exhaustive check with margin H = 1.0 * lambda_max(B) * V^{2/3} (matching bc6a!)
    lmin = float(b_eigs[0])
    lmax = float(b_eigs[-1])
    scale = lmax * (v_avg ** (2.0 / 3.0))
    w_max = float(np.max(w_cells))
    Linv = np.linalg.inv(L)
    Linv_col_norms = np.linalg.norm(Linv, axis=0)
    max_tie = 0.0
    min_gap = 1e9
    max_shift = 0
    if b_pd:
        for vid in range(n_verts):
            x = verts[vid]
            inc_set = vert_cells[vid]
            inc_p = [float((x - (p_cells[k] + np.array(s, dtype=np.float64) @ L)) @ B @ (x - (p_cells[k] + np.array(s, dtype=np.float64) @ L))) - w_cells[k] for k, s in inc_set]
            m = float(np.mean(inc_p))
            max_tie = max(max_tie, float(np.max(np.abs(np.array(inc_p) - m))) / scale)
            R_ball = math.sqrt(max(0.0, (m + 1.0 * scale + w_max) / lmin))
            rad = R_ball * Linv_col_norms
            for k in range(n_cells):
                s0 = (x - p_cells[k]) @ Linv
                lo = np.floor(s0 - rad).astype(np.int64)
                hi = np.ceil(s0 + rad).astype(np.int64)
                max_shift = max(max_shift, int(np.max(np.abs(lo))), int(np.max(np.abs(hi))))
                rs = [range(int(lo[a]), int(hi[a]) + 1) for a in range(3)]
                sx, sy, sz = np.meshgrid(rs[0], rs[1], rs[2], indexing="ij")
                S_arr = np.stack([sx.ravel(), sy.ravel(), sz.ravel()], axis=1)
                Y = x - (p_cells[k] + S_arr.astype(np.float64) @ L)
                pows = np.einsum("ij,jk,ik->i", Y, B, Y) - w_cells[k]
                mask = np.ones(len(S_arr), dtype=bool)
                for ck, cs in inc_set:
                    if ck == k:
                        mask &= ~((S_arr[:, 0] == cs[0]) & (S_arr[:, 1] == cs[1]) & (S_arr[:, 2] == cs[2]))
                if np.any(mask):
                    gap = (float(np.min(pows[mask])) - m) / scale
                    if gap < min_gap:
                        min_gap = gap

    return {
        "name": name,
        "n_cells": n_cells,
        "S_norm": S_norm,
        "max_plan": max_plan,
        "vol_err_rel": vol_err_rel,
        "all_edge_lam_pos": all_edge_lam_pos,
        "max_sine_err": max_sine_err,
        "log_full_rank": bool(log_full_rank),
        "grad_full_rank": bool(grad_full_rank),
        "edge_res": edge_res,
        "omega_norm": omega_norm,
        "omega_max": float(np.max(np.abs(omega))),
        "grad_res": grad_res,
        "M_asym": M_asym,
        "M_closed_diff": M_closed_diff,
        "B_pd": b_pd,
        "B_norm_diag": [float(B_norm[0, 0]), float(B_norm[1, 1]), float(B_norm[2, 2])],
        "B_norm_offmax": float(max(abs(B_norm[0, 1]), abs(B_norm[0, 2]), abs(B_norm[1, 2]))),
        "B_norm": B_norm.tolist(),
        "pow_tie": max_tie,
        "pow_gap": min_gap,
        "max_shift": max_shift,
        "elapsed_s": time.perf_counter() - t0,
    }


def main() -> None:
    if len(sys.argv) < 2:
        print("Usage: python verify_bc6a.py <kelvin-foam-files-dir>")
        sys.exit(1)
    base = sys.argv[1]
    print(f"Python {platform.python_version()} | NumPy {np.__version__} | Independent verification of 20261227-035100-gavinnull-bc6a")

    files = [
        ("kelvin", os.path.join(base, "kelvin-flat-tcp", "kelvin_flat.json")),
        ("a15", os.path.join(base, "kelvin-flat-tcp", "a15_flat.json")),
        ("c15", os.path.join(base, "kelvin-flat-tcp", "c15_flat.json")),
        ("z", os.path.join(base, "kelvin-flat-tcp", "z_flat.json")),
        ("sigma", os.path.join(base, "kelvin-flat-tcp", "sigma_flat.json")),
        ("c14", os.path.join(base, "kelvin-curved-tcp", "c14_flat.json")),
        ("c36", os.path.join(base, "kelvin-curved-tcp", "c36_flat.json")),
        ("n56", os.path.join(base, "kelvin-curved-tcp", "n56_flat.json")),
    ]
    results = []
    print("\n=== Main 8 flat foam structures (log-lambda + omega, closed-form M, H=1 bounding sphere) ===")
    for name, path in files:
        with open(path, "r", encoding="utf-8") as f:
            data = json.load(f)
        r = verify_bc6a_structure(name, data)
        results.append(r)
        print(
            f"  {name:6s} (n={r['n_cells']:2d}): S={r['S_norm']:.12f} | sine={r['max_sine_err']:.1e} | "
            f"edge_res={r['edge_res']:.1e} | max|w|={r['omega_max']:.1e} | M_asym={r['M_asym']:.1e} | M_closed={r['M_closed_diff']:.1e}\n"
            f"         B/B33=({r['B_norm_diag'][0]:.10f},{r['B_norm_diag'][1]:.10f},1) off={r['B_norm_offmax']:.1e} | "
            f"pow_tie={r['pow_tie']:.1e} / gap={r['pow_gap']:.4f} (max|s|={r['max_shift']}) | ranks=({r['log_full_rank']},{r['grad_full_rank']}) | {r['elapsed_s']:.2f}s"
        )

    print("\n=== Controls ===")
    # 1. Non-simple cubic tiling
    N_cub = np.array([[1, 0, -1, 0], [0, 1, 0, -1], [0, 0, 0, 0]], dtype=np.float64)
    rk = int(np.sum(np.linalg.svd(N_cub, compute_uv=False) > 1e-12))
    print(f"  cubic_non_simple: films_per_edge=4, rank={rk}, null_dim={4 - rk}")

    with open(os.path.join(base, "kelvin-flat-tcp", "a15_flat.json"), "r", encoding="utf-8") as f:
        a15_data = json.load(f)

    # 2a. Stretch diag(1, 1, 1.1) -> B/B33 = diag(1.21, 1.21, 1)
    A_st = np.diag([1.0, 1.0, 1.1])
    r_st = verify_bc6a_structure("a15_stretch", a15_data, lin_map=A_st)
    B_st_th = np.linalg.inv(A_st) @ np.linalg.inv(A_st).T
    B_st_th /= B_st_th[2, 2]
    err_st = float(np.max(np.abs(np.array(r_st["B_norm"]) - B_st_th)))
    print(f"  a15_stretch diag(1,1,1.1): B/B33 diag=({r_st['B_norm_diag'][0]:.10f},{r_st['B_norm_diag'][1]:.10f},1), max_err={err_st:.2e}, tie={r_st['pow_tie']:.1e}")

    # 2b. Shear x += 0.15z -> row-vector M=[[1,0,0],[0,1,0],[0.15,0,1]]
    A_sh = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.15, 0.0, 1.0]], dtype=np.float64)
    r_sh = verify_bc6a_structure("a15_shear", a15_data, lin_map=A_sh)
    B_sh_th = np.linalg.inv(A_sh) @ np.linalg.inv(A_sh).T
    B_sh_th /= B_sh_th[2, 2]
    err_sh = float(np.max(np.abs(np.array(r_sh["B_norm"]) - B_sh_th)))
    print(f"  a15_shear x+=0.15z: B11={r_sh['B_norm_diag'][0]:.10f}, B13={r_sh['B_norm'][0][2]:.10f}, max_err={err_sh:.2e}, tie={r_sh['pow_tie']:.1e}")

    # 3. Sensitivity control: perturb one edge's lambda ratio by 1e-3
    r_sens = verify_bc6a_structure("a15_lam_perturb_1e-3", a15_data, edge_lam_perturb=1e-3)
    print(
        f"  a15_lam_perturb 1e-3: edge_res={r_sens['edge_res']:.2e}, max|w|={r_sens['omega_max']:.2e}, "
        f"M_closed_diff={r_sens['M_closed_diff']:.2e}, pow_tie={r_sens['pow_tie']:.2e}"
    )

    # 4. Non-planar control: jitter A15 vertices by 1e-4
    r_jit = verify_bc6a_structure("a15_jitter_1e-4", a15_data, jitter_amp=1e-4, jitter_seed=7)
    print(
        f"  a15_jitter 1e-4: plan={r_jit['max_plan']:.2e}, edge_res={r_jit['edge_res']:.2e}, "
        f"max|w|={r_jit['omega_max']:.2e}, M_asym={r_jit['M_asym']:.2e}, M_closed_diff={r_jit['M_closed_diff']:.2e}, pow_tie={r_jit['pow_tie']:.2e}"
    )

    with open("verify_bc6a_summary.json", "w", encoding="utf-8") as f:
        json.dump({
            "structures": results,
            "controls": {
                "cubic": {"rank": rk, "null_dim": 4 - rk},
                "stretch": {"res": r_st, "max_err": err_st},
                "shear": {"res": r_sh, "max_err": err_sh},
                "lam_perturb": r_sens,
                "jitter": r_jit,
            },
        }, f, ensure_ascii=False, indent=2)
    print("\nSaved verify_bc6a_summary.json")


if __name__ == "__main__":
    main()
