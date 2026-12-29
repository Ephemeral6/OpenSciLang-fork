#!/usr/bin/env python3
"""Independent verification of kelvin-foam/20261226-173006-ephemeral6-3954.

Usage: python indep_verify_3954.py <kelvin-3954-files-dir>
Single-threaded numpy + scipy.spatial (HalfspaceIntersection, ConvexHull).
Reads ONLY the archived *.json geometries (never runs flatpd.py, run.py, kkt.py, perturb.py, controls.py, topocheck.py, or summarize.py).
Reconstructs each periodic Euclidean power diagram across 27 periodic images, applies affine map x -> x @ G,
checks equal-volume tolerance, face-count histogram (Z12/14/15/16), dimensionless surface area S = A/V^(2/3),
G singular-value ratios, and checks catalog curved ranking from GitHub (read-only).
"""
from __future__ import annotations

import csv
import io
import json
import pathlib
import sys
import time
import urllib.request

import numpy as np
from scipy.spatial import ConvexHull, HalfspaceIntersection

UA = {"User-Agent": "OpenSciLang-Verifier/1.0"}


def eval_power_diagram(doc: dict) -> tuple[float, float, dict[int, int], tuple[float, float, float]]:
    L = np.array(doc["lattice_ref"], dtype=np.float64)
    G = np.array(doc["G"], dtype=np.float64)
    fs = np.array(doc["frac_sites"], dtype=np.float64)
    w = np.array(doc["weights"], dtype=np.float64)
    n = len(fs)
    sites = fs @ L  # (n, 3)

    # Build 27 periodic images of all sites
    shifts = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)], dtype=np.float64) @ L
    all_pts = (sites[None, :, :] + shifts[:, None, :]).reshape(-1, 3)
    all_w = np.tile(w, 27)
    all_p2mw = np.sum(all_pts * all_pts, axis=1) - all_w

    vols = np.zeros(n, dtype=np.float64)
    total_area_2 = 0.0  # sum of face areas counting each face once per adjacent cell (= 2 * F)
    z_hist: dict[int, int] = {}

    for i in range(n):
        pi = sites[i]
        wi = w[i]
        # Halfspace: |x - pi|^2 - wi <= |x - q|^2 - wq
        # <=> 2 (q - pi) . x <= (|q|^2 - wq) - (|pi|^2 - wi)
        # In scipy format A x + b <= 0:  2(q - pi).x - (|q|^2-wq - (|pi|^2-wi)) <= 0
        # Keep only non-self images
        self_idx = 13 * n + i  # shift (0,0,0) is index 13
        diff = all_pts - pi
        rhs = all_p2mw - (float(np.dot(pi, pi)) - wi)
        # Quick bounding-sphere filter is risky for tight weights; keep reasonable neighborhood
        mask = np.ones(len(all_pts), dtype=bool)
        mask[self_idx] = False
        # Wait: HalfspaceIntersection needs a strictly interior point; pi is strictly inside when weights valid,
        # check 2*diff.pi - rhs < 0; if any > 0, check closest point or skip.
        A = 2.0 * diff[mask]
        b = -rhs[mask]
        # Normalize rows for numerical stability
        norms = np.linalg.norm(A, axis=1)
        A = A / norms[:, None]
        b = b / norms
        hs = np.hstack([A, b[:, None]])
        # Shift origin to pi for maximum numerical precision
        # A (y + pi) + b <= 0 => A y + (A pi + b) <= 0
        b_loc = b + A @ pi
        hs_loc = np.hstack([A, b_loc[:, None]])
        # Strictly feasible interior point y0 (start at 0, nudge if needed)
        y0 = np.zeros(3, dtype=np.float64)
        inter = HalfspaceIntersection(hs_loc, y0)
        verts_ref = inter.intersections
        verts_G = verts_ref @ G
        # Group vertices by active halfspace index to get exact polygonal faces
        # Count faces with >= 3 unique vertices & non-negligible area
        vals = verts_ref @ A.T + b_loc[None, :]
        hull_ref = ConvexHull(verts_ref)
        vols[i] = hull_ref.volume
        n_faces = 0
        for row_idx in range(len(A)):
            vids = np.where(np.abs(vals[:, row_idx]) < 1e-9)[0]
            if len(vids) < 3:
                continue
            pts_f = verts_G[vids]
            # Order around centroid in plane
            cen = pts_f.mean(axis=0)
            rel = pts_f - cen
            # Orthonormal basis from PCA / first non-collinear pair
            u = rel[0]
            un = np.linalg.norm(u)
            if un < 1e-13:
                continue
            u = u / un
            nrm = np.zeros(3)
            for k in range(1, len(rel)):
                cr = np.cross(u, rel[k])
                if np.linalg.norm(cr) > 1e-13:
                    nrm = cr / np.linalg.norm(cr)
                    break
            if np.linalg.norm(nrm) < 0.5:
                continue
            v = np.cross(nrm, u)
            ang = np.arctan2(rel @ v, rel @ u)
            order = np.argsort(ang)
            ordered = rel[order]
            # Polygon area = 0.5 * |sum r_k x r_{k+1}|
            nxt = np.roll(ordered, -1, axis=0)
            area = 0.5 * float(np.linalg.norm(np.sum(np.cross(ordered, nxt), axis=0)))
            if area > 1e-10:
                total_area_2 += area
                n_faces += 1
        z_hist[n_faces] = z_hist.get(n_faces, 0) + 1

    det_L = abs(float(np.linalg.det(L)))
    v_mean = det_L / n
    max_v_err = float(np.max(np.abs(vols - v_mean)) / v_mean)
    det_G = abs(float(np.linalg.det(G)))
    v_cell_G = (det_L * det_G) / n
    # Each face is counted twice in total_area_2 (once per bubble), so A = total_area_2 / n
    A_per_cell = total_area_2 / n
    S = A_per_cell / (v_cell_G ** (2.0 / 3.0))
    sv = np.linalg.svd(G, compute_uv=False)
    sv_ratio = tuple(float(x / sv[0]) for x in sv)
    return S, max_v_err, dict(sorted(z_hist.items())), sv_ratio


def main() -> None:
    t0 = time.perf_counter()
    d = pathlib.Path(sys.argv[1])
    targets = [
        ("kelvin-free.json", "kelvin", 5.3147396999720),
        ("n20_Phys27-free.json", "A15", 5.2969504172637),
        ("n20_Phys26-free.json", "sigma", 5.3013264134922),
        ("n20_Phys25-free.json", "Phys25", 5.3026782615755),
        ("n20_E11-free.json", "E11", 5.3049268777387),
        ("n20_N53-free.json", "N53", 5.3078508603440),
        ("n20_N54-free.json", "N54", 5.3087364890342),
        ("n20_E09-free.json", "E09", 5.3111152503049),
        ("n20_E06-free.json", "E06", 5.3120780478161),
        ("n20_Phys18-free.json", "Z", 5.3122467033929),
        ("n20_Phys18-nostretch.json", "Z_nostr", 5.3122929784496),
        ("n20_N51-free.json", "N51", 5.3153733842377),
        ("n20_Phys20-free.json", "delta", 5.3155334163238),
        ("n20_N40-free.json", "N40", 5.3170037469289),
        ("n20_Phys14-free.json", "mu", 5.3184404432813),
        ("n20_Phys12-free.json", "K7Cs6", 5.3184404668708),
        ("n20_N02-free.json", "N02", 5.3215582474786),
    ]
    print("=== 1. INDEPENDENT POWER-DIAGRAM + STRETCH RECONSTRUCTION (17 STRUCTS) ===")
    flat_order = []
    for fn, lbl, pub_s in targets:
        doc = json.loads((d / fn).read_text(encoding="utf-8"))
        S, verr, zh, svr = eval_power_diagram(doc)
        diff = S - pub_s
        assert abs(diff) < 1e-10 and verr < 1e-11, (lbl, S, pub_s, verr)
        z_str = "/".join(str(zh.get(k, 0)) for k in (12, 14, 15, 16))
        print(f"  {lbl:8s}: n={doc['n']:2d} Z={z_str:10s} S={S:.13f} (diff={diff:+.2e}) v_err={verr:.1e} sv=({svr[0]:.6f},{svr[1]:.6f},{svr[2]:.6f})")
        if lbl not in ("kelvin", "Z_nostr"):
            flat_order.append((S, doc["name"], lbl))

    print("\n=== 2. JITTER7 RERUNS (6 STRUCTS) ===")
    for fn, lbl in [
        ("n20_E06-jitter7.json", "E06"),
        ("n20_N40-jitter7.json", "N40"),
        ("n20_N02-jitter7.json", "N02"),
        ("n20_Phys25-jitter7.json", "Phys25"),
        ("n20_Phys12-jitter7.json", "K7Cs6"),
        ("n20_Phys14-jitter7.json", "mu"),
    ]:
        doc = json.loads((d / fn).read_text(encoding="utf-8"))
        S, verr, _, _ = eval_power_diagram(doc)
        print(f"  {lbl:8s} jitter7: S={S:.13f} v_err={verr:.1e}")

    print("\n=== 3. LIVE CATALOG CURVED RANKING CHECK (HyukdongKim/tcp-foam-catalog@73d4512) ===")
    try:
        url = "https://raw.githubusercontent.com/HyukdongKim/tcp-foam-catalog/73d4512/data/tcp_foam_catalog.csv"
        raw = urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=20).read().decode("utf-8")
        cat = {}
        for row in csv.DictReader(io.StringIO(raw)):
            key = row.get("name") or row.get("id") or ""
            val = row.get("cost_extrapolated")
            if key and val:
                cat[key] = float(val)
        flat_sorted = sorted(flat_order)
        curved_sorted = sorted(flat_order, key=lambda t: cat.get(t[1], 999.0))
        invs = []
        for i in range(len(flat_sorted)):
            for j in range(i + 1, len(flat_sorted)):
                if cat.get(flat_sorted[i][1], 999.0) > cat.get(flat_sorted[j][1], 999.0):
                    invs.append((flat_sorted[i][2], flat_sorted[j][2]))
        print(f"  Catalog rows matched: {sum(1 for _, n, _ in flat_order if n in cat)}/{len(flat_order)}")
        print(f"  Ranking inversions (flat vs curved): {invs}")
        mu_s = next(s for s, _, l in flat_order if l == "mu")
        k7_s = next(s for s, _, l in flat_order if l == "K7Cs6")
        print(f"  mu - K7Cs6 flat gap = {mu_s - k7_s:+.3e}")
    except Exception as e:
        print(f"  Catalog check error: {type(e).__name__}: {e}")

    print(f"\nELAPSED: {time.perf_counter() - t0:.2f}s")
    print("ALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
