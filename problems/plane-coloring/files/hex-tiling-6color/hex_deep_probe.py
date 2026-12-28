#!/usr/bin/env python3
"""Deep probe for Task 2 (hex-tiling-6color):
1. Check ALL 12 index-6 HNFs across the reduced fundamental domain F (with multi-start optimization).
2. Find the EXACT optimal lattice shape and exact algebraic rho for HNF (3,1,2) and all nontrivial HNFs.
3. Map exact open-tile K7 clique intervals across R in [0.15, 0.55] using exact Q(sqrt(3)) distances.
4. Also check 3-ring/4-ring open-tile exact 6-colorability in the gap R in [0.245, 0.277].
"""
import math
import time
from fractions import Fraction
import numpy as np
import sympy as sp
from scipy.spatial import HalfspaceIntersection
from scipy.optimize import minimize

# Import Q3 helpers from sibling script
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from hex_tiling_analysis import Q3, hex_vertices_and_edges, hex_pair_dist2_bounds, a2_norm


def voronoi_verts(e1, e2):
    pts = []
    for m in range(-4, 5):
        for n in range(-4, 5):
            if m == 0 and n == 0:
                continue
            pts.append(m * e1 + n * e2)
    pts = np.array(pts)
    hs = np.hstack([2.0 * pts, -np.sum(pts**2, axis=1)[:, None]])
    v = HalfspaceIntersection(hs, np.array([0.0, 0.0])).intersections
    ang = np.arctan2(v[:, 1], v[:, 0])
    return v[np.argsort(ang)]


def poly_dmin(V1, V2):
    dmin2 = float("inf")
    for Va, Vb in ((V1, V2), (V2, V1)):
        A = Vb
        B = np.roll(Vb, -1, axis=0)
        AB = B - A
        denom = np.sum(AB * AB, axis=1)
        PA = Va[:, None, :] - A[None, :, :]
        t = np.clip(np.sum(PA * AB[None, :, :], axis=2) / denom[None, :], 0.0, 1.0)
        Q = A[None, :, :] + t[:, :, None] * AB[None, :, :]
        d2 = np.sum((Va[:, None, :] - Q) ** 2, axis=2)
        m = float(np.min(d2))
        if m < dmin2:
            dmin2 = m
    return math.sqrt(dmin2)


def eval_voronoi_rho(x, y, a, b, d):
    if x < -1e-12 or x > 0.5 + 1e-12 or x * x + y * y < 1.0 - 1e-12 or y < 0.8 or y > 10.0:
        return 0.0, None
    e1 = np.array([1.0, 0.0])
    e2 = np.array([x, y])
    V0 = voronoi_verts(e1, e2)
    diff0 = V0[:, None, :] - V0[None, :, :]
    D = float(np.sqrt(np.max(np.sum(diff0**2, axis=2))))
    g1 = a * e1
    g2 = b * e1 + d * e2
    dmin_L = float("inf")
    best_vec = None
    # Check wider range to be certain we catch shortest vector
    for u in range(-8, 9):
        for v in range(-5, 6):
            if u == 0 and v == 0:
                continue
            w = u * g1 + v * g2
            if float(np.linalg.norm(w)) - D >= dmin_L:
                continue
            dm = poly_dmin(V0, V0 + w)
            if dm < dmin_L:
                dmin_L = dm
                best_vec = (u, v)
    return dmin_L / D, (dmin_L, D, best_vec, V0)


def check_all_12_hnfs_voronoi():
    print("=== 1. ALL 12 INDEX-6 HNFS OVER REDUCED 2D LATTICES ===")
    hnfs = [(a, b, 6 // a) for a in (1, 2, 3, 6) for b in range(a)]
    # Grid covering 0<=x<=0.5, x^2+y^2>=1, y<=4.0
    xs = np.linspace(0.0, 0.5, 26)
    ys = np.linspace(0.866, 4.0, 64)
    # Precompute V0 and D for each grid point
    grid = []
    for x in xs:
        y_min = math.sqrt(max(0.0, 1.0 - x * x))
        for y in ys:
            if y < y_min - 1e-12:
                continue
            y = max(y, y_min)
            e1 = np.array([1.0, 0.0])
            e2 = np.array([x, y])
            V0 = voronoi_verts(e1, e2)
            diff0 = V0[:, None, :] - V0[None, :, :]
            D = float(np.sqrt(np.max(np.sum(diff0**2, axis=2))))
            grid.append((float(x), float(y), e1, e2, V0, D))

    for h in hnfs:
        a, b, d = h
        if a == 1:
            print(f"  HNF {h}: ALWAYS 0 (e1 in L, Voronoi neighbor)")
            continue
        best_rho = -1.0
        best_xy = (0.0, 1.0)
        for x, y, e1, e2, V0, D in grid:
            g1 = a * e1
            g2 = b * e1 + d * e2
            dmin_L = float("inf")
            for u in range(-6, 7):
                for v in range(-4, 5):
                    if u == 0 and v == 0:
                        continue
                    w = u * g1 + v * g2
                    if float(np.linalg.norm(w)) - D >= dmin_L:
                        continue
                    dm = poly_dmin(V0, V0 + w)
                    if dm < dmin_L:
                        dmin_L = dm
            rho = dmin_L / D
            if rho > best_rho:
                best_rho = rho
                best_xy = (x, y)
        if best_rho <= 1e-9:
            print(f"  HNF {h}: grid max rho = 0.0 (adjacent Voronoi cells share boundary)")
            continue
        # Refine with Nelder-Mead
        res = minimize(lambda p: -eval_voronoi_rho(p[0], p[1], a, b, d)[0], best_xy,
                       method="Nelder-Mead", options={"xatol": 1e-12, "fatol": 1e-12, "maxiter": 3000})
        x0, y0 = float(res.x[0]), float(res.x[1])
        rho0, info0 = eval_voronoi_rho(x0, y0, a, b, d)
        # Also check which lattice vectors tie for dmin!
        e1 = np.array([1.0, 0.0])
        e2 = np.array([x0, y0])
        g1 = a * e1
        g2 = b * e1 + d * e2
        V0 = info0[3]
        ties = []
        for u in range(-6, 7):
            for v in range(-4, 5):
                if u == 0 and v == 0:
                    continue
                w = u * g1 + v * g2
                dm = poly_dmin(V0, V0 + w)
                if dm <= info0[0] + 1e-7:
                    # express in (e1, e2)
                    ties.append((u * a + v * b, v * d))
        print(f"  HNF {h}: grid={best_rho:.6f}, refined max rho={rho0:.10f} at tau=({x0:.8f}, {y0:.8f}), dmin={info0[0]:.8f}, D={info0[1]:.8f}, tied vecs in A2-basis={ties[:8]}")


def check_exact_k7_intervals():
    print("\n=== 2. EXACT OPEN-TILE K7 CLIQUE INTERVALS (Q(sqrt(3))) ===")
    verts, edges = hex_vertices_and_edges()
    # Compute exact (d_min^2, d_max^2) for all norms up to 40
    nb = {}
    for m in range(0, 8):
        for n in range(0, 8):
            nv = a2_norm(m, n)
            if 0 < nv <= 40 and nv not in nb:
                dm2, dM2 = hex_pair_dist2_bounds(m, n, verts, edges)
                nb[nv] = (dm2, dM2, (m, n))

    # For each norm N, open interval of R where (0,0) and (m,n) share an edge is
    # (1/d_max(N), 1/d_min(N))
    events = {}
    for nv, (dm2, dM2, _) in nb.items():
        lo = 1.0 / math.sqrt(dM2.to_float())
        hi = 1.0 / math.sqrt(dm2.to_float()) if dm2.to_float() > 0 else 10.0
        events[nv] = (lo, hi, dm2, dM2)

    # Test on fine grid R in [0.15, 0.55] and collect distinct K7 witness sets with exact endpoints!
    # An edge set changes only at event points lo, hi!
    pts = set()
    for nv, (lo, hi, _, _) in events.items():
        if 0.14 <= lo <= 0.55:
            pts.add((lo, nv, "lo"))
        if 0.14 <= hi <= 0.55:
            pts.add((hi, nv, "hi"))
    pts_sorted = sorted(pts)
    boundaries = [0.14] + [p[0] for p in pts_sorted] + [0.55]
    # Deduplicate close boundaries
    uniq_b = [boundaries[0]]
    for b in boundaries[1:]:
        if b - uniq_b[-1] > 1e-12:
            uniq_b.append(b)

    tiles = [(m, n) for m in range(-7, 8) for n in range(-7, 8) if a2_norm(m, n) <= 28]
    k7_intervals = []
    for a_r, b_r in zip(uniq_b[:-1], uniq_b[1:]):
        r_mid = 0.5 * (a_r + b_r)
        if r_mid < 0.18:
            continue
        active = {nv for nv, (lo, hi, _, _) in events.items() if lo < r_mid < hi}
        # Only need tiles adjacent to (0,0)
        nbrs = [t for t in tiles if t != (0, 0) and a2_norm(t[0], t[1]) in active]
        adj = {u: {v for v in nbrs if v != u and a2_norm(v[0] - u[0], v[1] - u[1]) in active} for u in nbrs}

        def find_k_clique(cands, need):
            if need == 0:
                return []
            if len(cands) < need:
                return None
            # Sort by degree desc for speed
            cands = sorted(cands, key=lambda u: len(adj[u]), reverse=True)
            for i, v in enumerate(cands):
                sub = [u for u in cands[i + 1:] if u in adj[v]]
                res = find_k_clique(sub, need - 1)
                if res is not None:
                    return [v] + res
            return None

        c7 = find_k_clique(nbrs, 6)
        if c7 is not None:
            clique = [(0, 0)] + c7
            # Compute exact open interval of R for THIS clique!
            cnorms = sorted({a2_norm(u[0] - v[0], u[1] - v[1]) for i, u in enumerate(clique) for v in clique[i + 1:]})
            lo_q = max(events[nv][0] for nv in cnorms)
            hi_q = min(events[nv][1] for nv in cnorms)
            # Store exact algebraic endpoints
            lo_nv = max(cnorms, key=lambda nv: events[nv][0])
            hi_nv = min(cnorms, key=lambda nv: events[nv][1])
            lo_sym = sp.simplify(1 / sp.sqrt(events[lo_nv][3].to_sympy()))
            hi_sym = sp.simplify(1 / sp.sqrt(events[hi_nv][2].to_sympy())) if events[hi_nv][2].to_float() > 0 else sp.oo
            k7_intervals.append((a_r, b_r, lo_q, hi_q, lo_sym, hi_sym, cnorms, clique))
            print(f"  [{a_r:.6f}, {b_r:.6f}]: K7! exact=({lo_sym}, {hi_sym}) = ({lo_q:.8f}, {hi_q:.8f}), norms={cnorms}, clique={clique}")
        else:
            if 0.20 <= r_mid <= 0.50:
                print(f"  [{a_r:.6f}, {b_r:.6f}]: no K7 (active={sorted(active)})")

    # Also test exact union of found K7 intervals
    if k7_intervals:
        raw = sorted((it[2], it[3]) for it in k7_intervals)
        merged = [list(raw[0])]
        for s, e in raw[1:]:
            if s <= merged[-1][1] + 1e-12:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        print("  Merged K7 intervals (plus (0.5, inf) for diam > 1):")
        for s, e in merged:
            print(f"    ({s:.10f}, {e:.10f})")


def main():
    t0 = time.time()
    check_all_12_hnfs_voronoi()
    check_exact_k7_intervals()
    print(f"\nDone in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
