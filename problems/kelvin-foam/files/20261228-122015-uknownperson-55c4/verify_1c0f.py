"""Independent verification of 20261227-032423-gavinnull-1c0f.

Does NOT run or import the author's lift_edges.py. Reads raw flat-foam JSON
geometries as data only, reconstructs the affine lifting and metric Q from
scratch, verifies the power-diagram property using a rigorous bounding-sphere
lattice cutoff (stronger than a fixed 5x5x5 box), checks incidence nullspace
dimension, checks rank.md closed-form M, checks Corollary 4 volume Jacobian
rank, and runs positive and negative controls.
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
    """Compute unit normal (Newell), polygon area, and max planarity error."""
    c = pts.mean(axis=0)
    nvec = np.zeros(3, dtype=np.float64)
    k = len(pts)
    for i in range(k):
        a = pts[i] - c
        b = pts[(i + 1) % k] - c
        nvec += np.cross(a, b)
    area = 0.5 * float(np.linalg.norm(nvec))
    n = nvec / float(np.linalg.norm(nvec))
    # Max deviation from plane through centroid
    plan = float(np.max(np.abs((pts - c) @ n)))
    return n, area, plan


def verify_structure(
    name: str,
    data: dict,
    shear_m: np.ndarray | None = None,
    perturb_seed: int | None = None,
    perturb_amp: float = 1e-5,
) -> dict:
    t0 = time.perf_counter()
    L = np.array(data["lattice"], dtype=np.float64)  # rows are lattice vectors
    verts = np.array(data["vertices_xyz"], dtype=np.float64)
    if shear_m is not None:
        # Row-vector transform: x -> x @ M
        L = L @ shear_m
        verts = verts @ shear_m
    if perturb_seed is not None:
        rng = np.random.default_rng(perturb_seed)
        verts = verts.copy()
        verts[0] += rng.normal(0.0, perturb_amp, size=3)

    n_cells = int(data["cells"])
    n_verts = len(verts)
    films_raw = data["films"]
    n_films = len(films_raw)

    # Ensure positive orientation of L
    vol_box = abs(float(np.linalg.det(L)))
    if float(np.linalg.det(L)) < 0:
        L[0] = -L[0]

    # Parse films: canonicalize oriented normal pointing from cell_a (at 0) to cell_b (at shift)
    # Using exact geometry from verts listed in film["verts"] = [[vid, [sx, sy, sz]], ...]
    film_info = []
    # Also compute cell volumes via divergence theorem (using signed tetrahedra around centroid)
    cell_tet_vols = np.zeros(n_cells, dtype=np.float64)
    cell_centroids_num = np.zeros((n_cells, 3), dtype=np.float64)
    cell_area_sum = np.zeros(n_cells, dtype=np.float64)
    cell_pts: list[list[np.ndarray]] = [[] for _ in range(n_cells)]

    # Build oriented polygon vertices for each film
    for fidx, f in enumerate(films_raw):
        ca, cb = int(f["cells"][0]), int(f["cells"][1])
        shift = np.array(f["shift"], dtype=np.int64)
        fv = f["verts"]
        pts = np.array([verts[int(vid)] + np.array(sh, dtype=np.float64) @ L for vid, sh in fv], dtype=np.float64)
        cell_pts[ca].extend(pts)
        # Note: in cell cb's frame, shift is -shift
        pts_b = pts - shift @ L
        cell_pts[cb].extend(pts_b)

    cell_centers = np.array([np.mean(ps, axis=0) for ps in cell_pts], dtype=np.float64)

    max_planarity = 0.0
    total_area = 0.0
    # Track edges: canonical undirected edge key ((v1, s1), (v2, s2)) shifted so min vertex has shift (0,0,0)
    # Store list of (film_idx, film_shift_applied_to_film, edge_dir_unit, film_normal_oriented_a_to_b)
    edge_map: dict[tuple[tuple[int, tuple[int, int, int]], tuple[int, tuple[int, int, int]]], list[tuple]] = {}

    for fidx, f in enumerate(films_raw):
        ca, cb = int(f["cells"][0]), int(f["cells"][1])
        shift = np.array(f["shift"], dtype=np.int64)
        fv = f["verts"]
        pts = np.array([verts[int(vid)] + np.array(sh, dtype=np.float64) @ L for vid, sh in fv], dtype=np.float64)
        n, area, plan = newell_normal_area(pts)
        max_planarity = max(max_planarity, plan)
        # Orient n from ca (at 0) toward cb (at shift): vector center(cb)+shift@L - center(ca)
        c_ab = (cell_centers[cb] + shift @ L) - cell_centers[ca]
        if float(np.dot(n, c_ab)) < 0:
            n = -n
            # reverse winding when computing signed volume for ca
            pts_vol = pts[::-1]
        else:
            pts_vol = pts
        total_area += area
        cell_area_sum[ca] += area
        cell_area_sum[cb] += area

        # Volume contribution: sum signed tet (p0 - ref, pi - ref, p_{i+1} - ref) / 6
        fc = pts_vol.mean(axis=0)
        # For ca: outward normal is n, so dot(fc - cell_centers[ca], n) > 0
        cell_tet_vols[ca] += float(np.dot(fc - cell_centers[ca], n)) * area / 3.0
        # For cb: in cb's frame, face centroid is fc - shift@L, outward normal is -n
        cell_tet_vols[cb] += float(np.dot((fc - shift @ L) - cell_centers[cb], -n)) * area / 3.0

        film_info.append({
            "ca": ca,
            "cb": cb,
            "shift": shift,
            "pts": pts,
            "centroid": fc,
            "n": n,  # unit normal from ca(0) to cb(shift)
            "area": area,
            "plan": plan,
            "verts_raw": [(int(vid), tuple(int(x) for x in sh)) for vid, sh in fv],
        })

        # Add edges of this film to edge_map
        k = len(fv)
        for i in range(k):
            v1, s1 = int(fv[i][0]), tuple(int(x) for x in fv[i][1])
            v2, s2 = int(fv[(i + 1) % k][0]), tuple(int(x) for x in fv[(i + 1) % k][1])
            # Canonicalize so (v1, s1) < (v2, s2) using integer key
            if (v1, s1) > (v2, s2):
                v1, s1, v2, s2 = v2, s2, v1, s1
            # Shift so v1 has shift (0,0,0)
            ds = (s2[0] - s1[0], s2[1] - s1[1], s2[2] - s1[2])
            key = ((v1, (0, 0, 0)), (v2, ds))
            # Remember which lattice shift was subtracted: -s1
            edge_map.setdefault(key, []).append((fidx, (-s1[0], -s1[1], -s1[2])))

    # Check exact combinatorial simplicity:
    # 1. Every edge appears in exactly 3 film instances
    edge_counts = [len(v) for v in edge_map.values()]
    assert min(edge_counts) == 3 and max(edge_counts) == 3, f"{name}: non-simple edge counts {set(edge_counts)}"
    n_edges = len(edge_map)

    # 2. Check every vertex belongs to exactly 4 cell images
    vert_cells: list[set[tuple[int, tuple[int, int, int]]]] = [set() for _ in range(n_verts)]
    for fidx, fi in enumerate(film_info):
        sh_f = fi["shift"]
        ca, cb = fi["ca"], fi["cb"]
        for vid, s in fi["verts_raw"]:
            # Vertex vid at shift (0,0,0) sees film shifted by -s
            sa = (-s[0], -s[1], -s[2])
            sb = (int(sh_f[0]) - s[0], int(sh_f[1]) - s[1], int(sh_f[2]) - s[2])
            vert_cells[vid].add((ca, sa))
            vert_cells[vid].add((cb, sb))
    vcell_counts = [len(vc) for vc in vert_cells]
    assert min(vcell_counts) == 4 and max(vcell_counts) == 4, f"{name}: non-simple vertex counts {set(vcell_counts)}"

    # Normalized surface area S (equal-volume convention: each film bounds 2 cells, so total surface area per cell = 2*total_area/n)
    v_avg = vol_box / n_cells
    S_norm = (2.0 * total_area / n_cells) / (v_avg ** (2.0 / 3.0))
    vol_err_rel = float(np.max(np.abs(cell_tet_vols - v_avg))) / v_avg
    vol_sum_rel = abs(float(np.sum(cell_tet_vols)) - vol_box) / vol_box

    # Step 2: Edge lemma - find exact oriented positive nullspace vector of [n1, n2, n3] around each edge
    # AND independently compare with sine-rule ratios sin(alpha_k)!
    edge_ratio_rows = []
    min_ratio_comp = 1e9
    max_sine_err = 0.0
    for key, inc in edge_map.items():
        (v1, _), (v2, ds2) = key
        e_vec = (verts[v2] + np.array(ds2, dtype=np.float64) @ L) - verts[v1]
        e_dir = e_vec / float(np.linalg.norm(e_vec))
        # Identify the 3 distinct cell images meeting at this edge
        cell_imgs: list[tuple[int, tuple[int, int, int]]] = []
        inc_info = []
        for fidx, shift_sub in inc:
            fi = film_info[fidx]
            sa = shift_sub
            sb = (int(fi["shift"][0]) + shift_sub[0], int(fi["shift"][1]) + shift_sub[1], int(fi["shift"][2]) + shift_sub[2])
            for c_img in (sa, sb):
                pass
            c_a = (fi["ca"], sa)
            c_b = (fi["cb"], sb)
            inc_info.append((fidx, c_a, c_b, fi["n"]))
            if c_a not in cell_imgs:
                cell_imgs.append(c_a)
            if c_b not in cell_imgs:
                cell_imgs.append(c_b)
        assert len(cell_imgs) == 3, f"{name}: edge has {len(cell_imgs)} cells"
        # Cyclic order: pick film 0 going c0 -> c1, film 1 going c1 -> c2, film 2 going c2 -> c0
        # Orient normals cyclically so sum_k lambda_k n_k = 0 with lambda_k > 0
        # Simply solve with SVD on [n0, n1, n2] and verify signs match cyclic orientation!
        c0, c1, c2 = cell_imgs
        cyc_pairs = [(c0, c1), (c1, c2), (c2, c0)]
        cyc_fidx = []
        cyc_n = []
        for u, w in cyc_pairs:
            found = False
            for fidx, c_a, c_b, nvec in inc_info:
                if (c_a == u and c_b == w):
                    cyc_fidx.append(fidx)
                    cyc_n.append(nvec)
                    found = True
                    break
                elif (c_a == w and c_b == u):
                    cyc_fidx.append(fidx)
                    cyc_n.append(-nvec)
                    found = True
                    break
            assert found
        Nmat = np.column_stack(cyc_n)  # 3x3
        _, _, vt = np.linalg.svd(Nmat)
        lam = vt[-1]
        if float(np.sum(lam)) < 0:
            lam = -lam
        if np.any(lam <= 0):
            # Track failure cleanly (for negative control)
            min_ratio_comp = min(min_ratio_comp, float(np.min(lam)))
        else:
            lam = lam / float(np.max(lam))
            min_ratio_comp = min(min_ratio_comp, float(np.min(lam)))
            # Independent sine-rule check:
            # Dihedral angle alpha_k of cell c_k between its two incident normals (pointing INTO c_k)
            # For c1: normal from c1->c2 is cyc_n[1], from c1->c0 is -cyc_n[0]. Outward normals satisfy dot = cos(pi - alpha_1) = -cos(alpha_1)
            sines = []
            for idx_k in range(3):
                # cell idx_k lies between film (idx_k - 1) mod 3 and film idx_k
                n_prev = cyc_n[(idx_k - 1) % 3]  # points INTO cell idx_k
                n_next = -cyc_n[idx_k]            # points INTO cell idx_k
                # angle between outward normals (-n_prev, n_next? wait: -n_prev is outward, -n_next=cyc_n[idx_k] is outward)
                cos_ext = float(np.clip(np.dot(-n_prev, -n_next), -1.0, 1.0))
                # sin(alpha) = sin(pi - ext) = sin(ext)
                sines.append(math.sqrt(max(0.0, 1.0 - cos_ext * cos_ext)))
            sines_arr = np.array(sines)
            sines_arr = sines_arr / float(np.max(sines_arr))
            # Remember: opposite film to cell idx_k is film (idx_k + 1) mod 3!
            lam_opp = np.array([lam[(idx_k + 1) % 3] for idx_k in range(3)])
            lam_opp = lam_opp / float(np.max(lam_opp))
            max_sine_err = max(max_sine_err, float(np.max(np.abs(lam_opp - sines_arr))))

        # Add 2 linear equations relating lambda of the 3 films:
        # lam[1]*f0 - lam[0]*f1 = 0 and lam[2]*f0 - lam[0]*f2 = 0
        row1 = np.zeros(n_films, dtype=np.float64)
        row1[cyc_fidx[0]] += lam[1]
        row1[cyc_fidx[1]] -= lam[0]
        row2 = np.zeros(n_films, dtype=np.float64)
        row2[cyc_fidx[0]] += lam[2]
        row2[cyc_fidx[2]] -= lam[0]
        edge_ratio_rows.append(row1)
        edge_ratio_rows.append(row2)

    A_lam = np.vstack(edge_ratio_rows)
    # Also normalize rows of A_lam by row norm to keep singular values well-scaled
    row_norms = np.linalg.norm(A_lam, axis=1, keepdims=True)
    A_lam_norm = A_lam / np.where(row_norms > 0, row_norms, 1.0)
    _, s_lam, vt_lam = np.linalg.svd(A_lam_norm, full_matrices=False)
    s_lam_min2 = (float(s_lam[-1]), float(s_lam[-2]))
    lam_global = vt_lam[-1]
    if float(np.sum(lam_global)) < 0:
        lam_global = -lam_global
    lam_pos = bool(np.all(lam_global > 0))
    lam_global = lam_global / float(np.max(lam_global))
    lam_range = (float(np.min(lam_global)), float(np.max(lam_global)))

    # Step 3: Solve g_cb + B^T @ shift_vec - g_ca = lam_f * n_f  (actually g_{c+t} = g_c + B @ t)
    # Fix g_0 = 0 to remove global gradient shift. Unknowns: 3*(n_cells-1) for g_1..g_{n-1}, plus 9 for B (unconstrained!).
    n_g = 3 * (n_cells - 1)
    A_grad = np.zeros((3 * n_films, n_g + 9), dtype=np.float64)
    b_grad = np.zeros(3 * n_films, dtype=np.float64)
    for fidx, fi in enumerate(film_info):
        ca, cb = fi["ca"], fi["cb"]
        tvec = fi["shift"].astype(np.float64) @ L
        for ax in range(3):
            r = 3 * fidx + ax
            if cb > 0:
                A_grad[r, 3 * (cb - 1) + ax] += 1.0
            if ca > 0:
                A_grad[r, 3 * (ca - 1) + ax] -= 1.0
            # (B @ tvec)[ax] = sum_j B[ax, j] * tvec[j]
            for j in range(3):
                A_grad[r, n_g + 3 * ax + j] += tvec[j]
            b_grad[r] = lam_global[fidx] * fi["n"][ax]

    sol_grad, _, _, s_grad = np.linalg.lstsq(A_grad, b_grad, rcond=None)
    grad_res = float(np.linalg.norm(A_grad @ sol_grad - b_grad)) / float(np.linalg.norm(b_grad))
    g_cells = np.zeros((n_cells, 3), dtype=np.float64)
    g_cells[1:] = sol_grad[:n_g].reshape(n_cells - 1, 3)
    B_mat = sol_grad[n_g:].reshape(3, 3)
    B_asym = float(np.linalg.norm(B_mat - B_mat.T)) / float(np.linalg.norm(B_mat))

    # Closed-form metric from kelvin-a15-local/rank.md:
    # M_closed = (1 / |R^3/L|) * sum_{f mod L} lam_f * |F_f| * n_f n_f^T
    M_closed = np.zeros((3, 3), dtype=np.float64)
    for fidx, fi in enumerate(film_info):
        n = fi["n"]
        M_closed += lam_global[fidx] * fi["area"] * np.outer(n, n)
    M_closed /= vol_box
    M_closed_diff = float(np.linalg.norm(M_closed - B_mat)) / float(np.linalg.norm(B_mat))

    # Define Q = (B + B^T) / 4 so that power distance is (x-p)^T Q (x-p) - w
    B_sym = 0.5 * (B_mat + B_mat.T)
    Q = 0.5 * B_sym
    q_eigs = np.linalg.eigvalsh(Q)
    q_pd = bool(np.all(q_eigs > 0))
    Q_norm = Q / Q[2, 2]

    # Step 4: Recover sites p_i = B_sym^{-1} g_i and periodic weights w_i
    # With Q = B_sym / 2: A_i(x) = g_i . x + beta_i, and A_j(x) - A_i(x) = lam_f * n_f . (x - fc)
    # => beta_j + (g_j + B_sym t) . fc_? Careful: in film f between ca(0) and cb(shift):
    # A_{cb+t}(x) - A_{ca}(x) = lam_f * n_f . (x - fc)
    # At x = fc: g_{cb+t}.fc + beta_{cb+t} - (g_{ca}.fc + beta_{ca}) = 0
    # And beta_{cb+t} = beta_{cb} + 0.5*t^T B_sym t - g_{cb}.t  (since A_{c+t}(x+t) = A_c(x) + B_sym t . x + 0.5 t^T B_sym t)
    # Double check: g_{cb+t}.(x+t) + beta_{cb+t} = g_{cb}.x + beta_{cb} + (B_sym t).x + 0.5 t^T B_sym t
    # => (g_{cb} + B_sym t).t + beta_{cb+t} = beta_{cb} + 0.5 t^T B_sym t
    # => beta_{cb+t} = beta_{cb} - g_{cb}.t - 0.5 t^T B_sym t.
    # Therefore: beta_{cb} - beta_{ca} = g_{ca}.fc - (g_{cb} + B_sym t).fc + g_{cb}.t + 0.5 t^T B_sym t
    # Equivalently, directly in terms of w_i = beta_i + p_i^T Q p_i (where p_i = B_sym^{-1} g_i):
    # (fc - p_{cb} - t)^T Q (fc - p_{cb} - t) - w_{cb} = (fc - p_{ca})^T Q (fc - p_{ca}) - w_{ca}
    # => w_{cb} - w_{ca} = (fc - p_{cb} - t)^T Q (fc - p_{cb} - t) - (fc - p_{ca})^T Q (fc - p_{ca})!
    # Solve jointly for periodic weights w_1..w_{n-1} (w_0=0) AND global site shift tau (p_i -> p_i + tau).
    # Note: shifting all p_i by tau shifts (fc - (p_cb + t) - tau)^T Q (fc - (p_cb + t) - tau)
    #       - (fc - p_ca - tau)^T Q (fc - p_ca - tau) by +2 * (Q @ t) . tau!
    p_cells = np.linalg.solve(B_sym, g_cells.T).T  # n_cells x 3
    A_w = np.zeros((n_films, (n_cells - 1) + 3), dtype=np.float64)
    b_w = np.zeros(n_films, dtype=np.float64)
    for fidx, fi in enumerate(film_info):
        ca, cb = fi["ca"], fi["cb"]
        tvec = fi["shift"].astype(np.float64) @ L
        fc = fi["centroid"]
        da = fc - p_cells[ca]
        db = fc - (p_cells[cb] + tvec)
        if cb > 0:
            A_w[fidx, cb - 1] += 1.0
        if ca > 0:
            A_w[fidx, ca - 1] -= 1.0
        # Moving tau to LHS: w_cb - w_ca - 2*(Q @ (p_cb + t - p_ca)) . tau = db^T Q db - da^T Q da
        A_w[fidx, n_cells - 1 :] = -2.0 * (Q @ (da - db))
        b_w[fidx] = float(db @ Q @ db - da @ Q @ da)
    sol_w, _, _, _ = np.linalg.lstsq(A_w, b_w, rcond=None)
    w_cells = np.zeros(n_cells, dtype=np.float64)
    w_cells[1:] = sol_w[: n_cells - 1]
    tau = sol_w[n_cells - 1 :]
    p_cells = p_cells + tau
    w_res = float(np.linalg.norm(A_w @ sol_w - b_w)) / max(1.0, float(np.linalg.norm(b_w)))

    # Step 5: RIGOROUS bounding-sphere exhaustive Q-power diagram check at EVERY vertex!
    # Also track max shift |s_a| needed by the sphere, to compare with 1c0f's fixed [-2..2]^3 box!
    lam_min_Q = float(q_eigs[0])
    lam_max_Q = float(q_eigs[-1])
    scale_pow = lam_max_Q * (v_avg ** (2.0 / 3.0))
    w_max = float(np.max(w_cells))
    Linv = np.linalg.inv(L)
    # Row norm of Linv? Careful: y = x - p_k - s @ L => s = (x - p_k - y) @ Linv
    # So |s_a - s0_a| = |y @ Linv[:, a]| <= R * ||Linv[:, a]||
    Linv_col_norms = np.linalg.norm(Linv, axis=0)

    max_tie_err = 0.0
    min_gap = 1e9
    max_shift_checked = 0
    total_candidates_checked = 0
    margin_H = 0.5 * scale_pow  # check all images with power <= m + 0.5 * scale_pow

    if q_pd:
        for vid in range(n_verts):
            x = verts[vid]
            inc_set = vert_cells[vid]
            inc_pows = []
            for k, s in inc_set:
                y = x - (p_cells[k] + np.array(s, dtype=np.float64) @ L)
                inc_pows.append(float(y @ Q @ y) - w_cells[k])
            m = float(np.mean(inc_pows))
            tie = float(np.max(np.abs(np.array(inc_pows) - m))) / scale_pow
            max_tie_err = max(max_tie_err, tie)

            # Rigorous bounding sphere: any (k, s) with pow <= m + margin_H has:
            # lam_min_Q * |y|^2 <= m + margin_H + w_max
            rhs = (m + margin_H + w_max) / lam_min_Q
            R_ball = math.sqrt(max(0.0, rhs))
            # Enumerate all (k, s) in the bounding box containing the ball
            for k in range(n_cells):
                s0 = (x - p_cells[k]) @ Linv
                rad = R_ball * Linv_col_norms
                lo = np.floor(s0 - rad).astype(np.int64)
                hi = np.ceil(s0 + rad).astype(np.int64)
                ranges = [range(int(lo[a]), int(hi[a]) + 1) for a in range(3)]
                max_shift_checked = max(max_shift_checked, int(np.max(np.abs(lo))), int(np.max(np.abs(hi))))
                # Vectorized grid over shifts for cell k
                sx, sy, sz = np.meshgrid(ranges[0], ranges[1], ranges[2], indexing="ij")
                S_arr = np.stack([sx.ravel(), sy.ravel(), sz.ravel()], axis=1)
                total_candidates_checked += len(S_arr)
                Y = x - (p_cells[k] + S_arr.astype(np.float64) @ L)
                pows = np.einsum("ij,jk,ik->i", Y, Q, Y) - w_cells[k]
                # Mask out the 4 incident cell images
                mask = np.ones(len(S_arr), dtype=bool)
                for ck, cs in inc_set:
                    if ck == k:
                        hit = (S_arr[:, 0] == cs[0]) & (S_arr[:, 1] == cs[1]) & (S_arr[:, 2] == cs[2])
                        mask &= ~hit
                if np.any(mask):
                    gap = (float(np.min(pows[mask])) - m) / scale_pow
                    if gap < min_gap:
                        min_gap = gap

    # Step 6: Incidence nullspace dimension (unknowns: 3*n_verts + 9 for L + 4*n_films for (n_f, d_f))
    # Equations: for each film f, (v + s@L) . n_f - d_f = 0 for each incident vertex; and ||n_f||^2 - 1 = 0
    n_u = 3 * n_verts + 9 + 4 * n_films
    rows = []
    for fidx, fi in enumerate(film_info):
        n = fi["n"]
        # offset d_f = n . fc
        d_off = float(np.dot(n, fi["centroid"]))
        for vid, sh in fi["verts_raw"]:
            sv = np.array(sh, dtype=np.float64)
            pv = verts[vid] + sv @ L
            r = np.zeros(n_u, dtype=np.float64)
            # d/d(verts[vid]) = n
            r[3 * vid : 3 * vid + 3] = n
            # d/d(L[a, j]) = sv[a] * n[j]
            for a in range(3):
                r[3 * n_verts + 3 * a : 3 * n_verts + 3 * a + 3] = sv[a] * n
            # d/d(n_f) = pv
            nf_off = 3 * n_verts + 9 + 4 * fidx
            r[nf_off : nf_off + 3] = pv
            # d/d(d_f) = -1
            r[nf_off + 3] = -1.0
            rows.append(r)
        # Unit normal constraint: 2 * n . dn = 0
        rn = np.zeros(n_u, dtype=np.float64)
        nf_off = 3 * n_verts + 9 + 4 * fidx
        rn[nf_off : nf_off + 3] = 2.0 * n
        rows.append(rn)
    J_inc = np.vstack(rows)
    s_inc = np.linalg.svd(J_inc, compute_uv=False)
    # Count singular values below threshold 1e-9 * s_inc[0]
    tol = 1e-9 * float(s_inc[0])
    null_dim = int(n_u - np.sum(s_inc > tol))
    sv_above = float(s_inc[n_u - null_dim - 1]) if n_u - null_dim - 1 >= 0 else 0.0
    sv_below = float(s_inc[n_u - null_dim]) if n_u - null_dim < len(s_inc) else 0.0

    # Step 7: Analytic volume Jacobian rank check (Corollary 4)
    # Positive-weighted Laplacian dV_i/dw_j (in Euclidean space after x -> G x, where G^T G = Q)
    # Weight per film: |F_tilde| / (2 ||p_tilde_j - p_tilde_i||) * det(G)^{-1} = |F_tilde| / (2 det(G) ||G(p_j - p_i)||)
    # In physical coordinates, |F_f| / (2 * ||p_j - p_i||_Q) ... let's use G directly!
    vol_rank = -1
    if q_pd:
        evals, evecs = np.linalg.eigh(Q)
        G = evecs @ np.diag(np.sqrt(evals)) @ evecs.T  # G^T G = Q
        detG = float(np.linalg.det(G))
        Lap = np.zeros((n_cells, n_cells), dtype=np.float64)
        for fi in film_info:
            ca, cb = fi["ca"], fi["cb"]
            if ca == cb:
                continue  # self-loop contributes 0 to Laplacian
            tvec = fi["shift"].astype(np.float64) @ L
            dp_tilde = G @ ((fi["cb"] >= 0) and ((p_cells[cb] + tvec) - p_cells[ca]))
            dist_tilde = float(np.linalg.norm(dp_tilde))
            # Area transform of polygon with normal n under linear map G: |F_tilde| = |F| * det(G) * ||G^{-T} n||
            n_G = np.linalg.solve(G.T, fi["n"])
            area_tilde = fi["area"] * detG * float(np.linalg.norm(n_G))
            # dV_i / dw_j = (1/detG) * dV_tilde_i / dw_j
            w_edge = area_tilde / (2.0 * detG * dist_tilde)
            Lap[ca, ca] += w_edge
            Lap[cb, cb] += w_edge
            Lap[ca, cb] -= w_edge
            Lap[cb, ca] -= w_edge
        # Add lattice uniform scaling column: dV_i / d(alpha) = 3 * V_i
        dV_mat = np.column_stack([Lap, 3.0 * cell_tet_vols])
        s_dv = np.linalg.svd(dV_mat, compute_uv=False)
        vol_rank = int(np.sum(s_dv > 1e-10 * float(s_dv[0])))

    return {
        "name": name,
        "n_cells": n_cells,
        "n_verts": n_verts,
        "n_films": n_films,
        "n_edges": n_edges,
        "S_norm": S_norm,
        "max_planarity": max_planarity,
        "vol_err_rel": vol_err_rel,
        "vol_sum_rel": vol_sum_rel,
        "min_ratio_comp": min_ratio_comp,
        "max_sine_err": max_sine_err,
        "s_lam_min1": s_lam_min2[0],
        "s_lam_min2": s_lam_min2[1],
        "lam_pos": lam_pos,
        "lam_range": lam_range,
        "grad_res": grad_res,
        "B_asym": B_asym,
        "M_closed_diff": M_closed_diff,
        "Q_pd": q_pd,
        "Q_norm_diag": [float(Q_norm[0, 0]), float(Q_norm[1, 1]), float(Q_norm[2, 2])],
        "Q_norm_offdiag_max": float(max(abs(Q_norm[0, 1]), abs(Q_norm[0, 2]), abs(Q_norm[1, 2]))),
        "Q_norm": Q_norm.tolist(),
        "w_res": w_res,
        "max_tie_err": max_tie_err,
        "min_gap": min_gap,
        "max_shift_checked": max_shift_checked,
        "total_candidates_checked": total_candidates_checked,
        "null_dim": null_dim,
        "expected_4n13": 4 * n_cells + 13,
        "inc_sv_below": sv_below,
        "inc_sv_above": sv_above,
        "vol_rank": vol_rank,
        "elapsed_s": time.perf_counter() - t0,
    }


def check_cubic_non_simple() -> dict:
    """Negative control: simple cubic tiling has 4 cells per edge -> 2D edge nullspace."""
    # Normals of the 4 faces meeting at a z-parallel edge: +x, +y, -x, -y
    N = np.array([[1, 0, -1, 0], [0, 1, 0, -1], [0, 0, 0, 0]], dtype=np.float64)
    s = np.linalg.svd(N, compute_uv=False)
    rank = int(np.sum(s > 1e-12))
    null_dim = 4 - rank
    return {"cells_per_edge": 4, "rank": rank, "null_dim": null_dim}


def main() -> None:
    if len(sys.argv) < 2:
        print("Usage: python verify_1c0f.py <kelvin-foam-files-dir>")
        sys.exit(1)
    base = sys.argv[1]
    print(f"Python {platform.python_version()} | NumPy {np.__version__} | Independent verification of 20261227-032423-gavinnull-1c0f")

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
    print("\n=== Main 8 flat foam structures (independent reconstruction + bounding-sphere check) ===")
    for name, path in files:
        with open(path, "r", encoding="utf-8") as f:
            data = json.load(f)
        res = verify_structure(name, data)
        results.append(res)
        print(
            f"  {name:6s} (n={res['n_cells']:2d}, V={res['n_verts']:3d}, F={res['n_films']:3d}, E={res['n_edges']:3d}): "
            f"S={res['S_norm']:.12f} | plan={res['max_planarity']:.1e} | vol_err={res['vol_err_rel']:.1e}\n"
            f"         sine_err={res['max_sine_err']:.1e} | lam_sv=({res['s_lam_min1']:.1e}, {res['s_lam_min2']:.3f}) | lam∈[{res['lam_range'][0]:.3f},{res['lam_range'][1]:.3f}]\n"
            f"         grad_res={res['grad_res']:.1e} | B_asym={res['B_asym']:.1e} | M_closed_diff={res['M_closed_diff']:.1e}\n"
            f"         Q/Q33 diag=({res['Q_norm_diag'][0]:.10f}, {res['Q_norm_diag'][1]:.10f}, {res['Q_norm_diag'][2]:.10f}) off={res['Q_norm_offdiag_max']:.1e}\n"
            f"         pow_tie={res['max_tie_err']:.1e} | pow_gap={res['min_gap']:.4f} | max|s|={res['max_shift_checked']} | cands={res['total_candidates_checked']}\n"
            f"         inc_null={res['null_dim']} (4n+13={res['expected_4n13']}, sv={res['inc_sv_below']:.1e}/{res['inc_sv_above']:.1e}) | vol_rank={res['vol_rank']}/{res['n_cells']} | {res['elapsed_s']:.2f}s"
        )

    # Positive control: A15 shear x_new = x @ M, M = [[1,0,0],[0,1,0],[0.15,0,1]]
    print("\n=== Positive control: A15 sheared by M = [[1,0,0],[0,1,0],[0.15,0,1]] ===")
    with open(os.path.join(base, "kelvin-flat-tcp", "a15_flat.json"), "r", encoding="utf-8") as f:
        a15_data = json.load(f)
    M_shear = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.15, 0.0, 1.0]], dtype=np.float64)
    res_sh = verify_structure("a15_shear", a15_data, shear_m=M_shear)
    # Theoretical Q for row vectors x_new = x @ M: ||x||^2 = ||x_new @ M^{-1}||^2 = x_new (M^{-1} M^{-T}) x_new^T
    Minv = np.linalg.inv(M_shear)
    Q_theo = Minv @ Minv.T
    Q_theo /= Q_theo[2, 2]
    Q_sh = np.array(res_sh["Q_norm"])
    shear_err = float(np.max(np.abs(Q_sh - Q_theo)))
    print(f"  Q_recovered/Q33:\n{Q_sh}")
    print(f"  Q_theory/Q33 (M^-1 M^-T):\n{Q_theo}")
    print(f"  max |Q_rec - Q_theo| = {shear_err:.2e} | pow_tie={res_sh['max_tie_err']:.1e} | pow_gap={res_sh['min_gap']:.4f} | max|s|={res_sh['max_shift_checked']}")

    # Negative control 1: Z perturbed vertex ~1e-5
    print("\n=== Negative control 1: Z vertex 0 perturbed (Gaussian amp=1e-5, seed=42) ===")
    with open(os.path.join(base, "kelvin-flat-tcp", "z_flat.json"), "r", encoding="utf-8") as f:
        z_data = json.load(f)
    res_p = verify_structure("z_perturb", z_data, perturb_seed=42, perturb_amp=1e-5)
    print(
        f"  plan={res_p['max_planarity']:.2e} | lam_sv=({res_p['s_lam_min1']:.2e}, {res_p['s_lam_min2']:.3f}) | "
        f"grad_res={res_p['grad_res']:.2e} | B_asym={res_p['B_asym']:.2e} | M_closed_diff={res_p['M_closed_diff']:.2e} | "
        f"pow_tie={res_p['max_tie_err']:.2e}"
    )

    # Negative control 2: non-simple cubic tiling (4 cells per edge)
    print("\n=== Negative control 2: non-simple cubic tiling edge ===")
    cub = check_cubic_non_simple()
    print(f"  cells_per_edge={cub['cells_per_edge']}, normal_rank={cub['rank']}, edge_null_dim={cub['null_dim']} (expected > 1, non-unique)")

    out_summary = {
        "structures": results,
        "a15_shear": {"res": res_sh, "Q_theo": Q_theo.tolist(), "max_err": shear_err},
        "z_perturb": res_p,
        "cubic_non_simple": cub,
    }
    with open("verify_1c0f_summary.json", "w", encoding="utf-8") as f:
        json.dump(out_summary, f, ensure_ascii=False, indent=2)
    print("\nSaved verify_1c0f_summary.json")


if __name__ == "__main__":
    main()
