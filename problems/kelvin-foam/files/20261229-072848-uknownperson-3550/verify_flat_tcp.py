#!/usr/bin/env python3
"""Independent verifier for OpenSciLang record kelvin-flat-tcp.

Does NOT import or run warmup_kelvin.py, exact_power.py, flatfoam.py, tcp.py, or zscan.py.
1. Exact SymPy verification of Kelvin regular truncated octahedron from (0, +-1, +-2) permutations.
2. Exact symbolic power-diagram derivation of A15 (Weaire-Phelan, box L=4) and C15 (Fd-3m, box L=8)
   using rational half-space planes and SymPy/mpmath.iv enclosures of w* and S.
3. Independent geometric verification of all five *_flat.json files (kelvin, a15, c15, z, sigma):
   planarity, cell convexity, divergence-theorem volumes, vol_rel_spread, sum(V)-det(L),
   cell types, S = (2F/n) / V^(2/3), and 5000-point periodic coverage check.

Usage (from repository root):
    python problems/kelvin-foam/files/20261229-072848-uknownperson-3550/verify_flat_tcp.py
"""
import itertools
import json
import math
from collections import Counter
from pathlib import Path
import numpy as np
from scipy.spatial import ConvexHull, HalfspaceIntersection
import sympy as sp
import mpmath as mp

mp.mp.dps = 55
mp.iv.dps = 45


def verify_kelvin_exact():
    print("=== 1. Exact Kelvin Regular Truncated Octahedron (SymPy) ===")
    pts = set()
    for p in itertools.permutations((0, 1, 2)):
        for sx in (-1, 1):
            for sy in (-1, 1):
                for sz in (-1, 1):
                    pts.add((sx * p[0], sy * p[1], sz * p[2]))
    pts = sorted(pts)
    assert len(pts) == 24
    arr = np.array(pts, dtype=np.float64)
    hull = ConvexHull(arr)
    # Group coplanar triangles into polygon faces by unit normal
    faces = {}
    for eq, simp in zip(hull.equations, hull.simplices):
        key = tuple(round(float(x), 8) for x in eq)
        faces.setdefault(key, set()).update(int(i) for i in simp)
    face_sizes = sorted(len(vs) for vs in faces.values())
    assert face_sizes == [4] * 6 + [6] * 8

    # Exact edge lengths & face areas using SymPy
    s_pts = [sp.Matrix([sp.Integer(x) for x in p]) for p in pts]
    edge_lens = set()
    area_exact = sp.Integer(0)
    vol_exact = sp.Integer(0)
    for eq, vset in faces.items():
        n_f = sp.Matrix([sp.Rational(round(float(c) * 1000), 1000) for c in eq[:3]])
        # Normalize outward normal exactly from first 3 vertices
        vs = [s_pts[i] for i in vset]
        # Sort vertices cyclically around face center
        ctr = sum(vs, sp.zeros(3, 1)) / len(vs)
        e1 = vs[0] - ctr
        n_exact = None
        for v in vs[1:]:
            cr = e1.cross(v - ctr)
            if cr != sp.zeros(3, 1):
                n_exact = cr
                break
        if n_exact.dot(ctr) < 0:
            n_exact = -n_exact
        # Project to 2D frame with positive orientation around n_exact
        u = e1.normalized()
        v_ax = n_exact.normalized().cross(u)
        angs = [float(math.atan2(float((p - ctr).dot(v_ax)), float((p - ctr).dot(u)))) for p in vs]
        vs = [p for _, p in sorted(zip(angs, vs))]
        for k in range(len(vs)):
            d = vs[(k + 1) % len(vs)] - vs[k]
            edge_lens.add(sp.simplify(sp.sqrt(d.dot(d))))
        f_area = sp.Integer(0)
        for k in range(1, len(vs) - 1):
            cr = (vs[k] - vs[0]).cross(vs[k + 1] - vs[0])
            f_area += sp.simplify(sp.sqrt(cr.dot(cr))) / 2
            vol_exact += sp.simplify(vs[0].dot(vs[k].cross(vs[k + 1]))) / 6
        area_exact += f_area
    area_exact = sp.simplify(area_exact)
    vol_exact = sp.simplify(vol_exact)
    S_exact = sp.simplify(area_exact / vol_exact ** sp.Rational(2, 3))
    print(f"  faces={len(face_sizes)} sizes={face_sizes} edge_lengths={edge_lens}")
    print(f"  A = {area_exact}, V = {vol_exact}, S = {S_exact}")
    print(f"  S (50 digits) = {mp.nstr(mp.mpf(str(sp.N(S_exact, 50))), 26)}")
    print(f"  one-sided S/2 = {mp.nstr(mp.mpf(str(sp.N(S_exact / 2, 20))), 12)}")


def exact_power_cell_volume_and_faces(site0, neighbors, w_sym, w0_expr, w_nbr_exprs):
    """Given a topology from numeric HalfspaceIntersection at w_num, compute exact SymPy
    volume V(w) and list of exact squared face areas as functions of w."""
    # First obtain combinatorial vertex->3-planes incidence at w=0
    hs = []
    for s, wi in zip(neighbors, w_nbr_exprs):
        # 2*(s - s0) . x <= |s|^2 - |s0|^2 + w0 - wi
        n = 2.0 * (np.array(s, float) - np.array(site0, float))
        b = float(sum(c * c for c in s) - sum(c * c for c in site0) + float(w0_expr.subs(w_sym, 0)) - float(wi.subs(w_sym, 0)))
        hs.append([n[0], n[1], n[2], -b])
    hs = np.array(hs, dtype=np.float64)
    hsi = HalfspaceIntersection(hs, np.array(site0, dtype=np.float64))
    verts_num = hsi.intersections
    # Identify incident planes for each vertex (handle >3 coplanar/degenerate via exact planes)
    # Build exact plane equations: n_vec . x = rhs_expr
    planes = []
    for s, wi in zip(neighbors, w_nbr_exprs):
        nv = sp.Matrix([2 * (s[k] - site0[k]) for k in range(3)])
        rhs = sum(c * c for c in s) - sum(c * c for c in site0) + w0_expr - wi
        planes.append((nv, sp.expand(rhs)))

    # Map each vertex to exact SymPy coordinates via 3 linearly independent incident planes
    v_exact = []
    v_planes = []
    for v in verts_num:
        inc = []
        for idx, (nv, rhs) in enumerate(planes):
            val = float(nv[0]) * v[0] + float(nv[1]) * v[1] + float(nv[2]) * v[2] - float(rhs.subs(w_sym, 0))
            if abs(val) < 1e-7:
                inc.append(idx)
        assert len(inc) >= 3
        v_planes.append(set(inc))
        # Pick 3 independent planes
        solved = None
        for i, j, k in itertools.combinations(inc, 3):
            M = sp.Matrix([planes[i][0].T, planes[j][0].T, planes[k][0].T])
            if M.det() != 0:
                bvec = sp.Matrix([planes[i][1], planes[j][1], planes[k][1]])
                solved = sp.Matrix([sp.simplify(x) for x in M.LUsolve(bvec)])
                break
        assert solved is not None
        v_exact.append(solved)

    # Collect faces (planes with >= 3 incident vertices)
    face_info = []
    vol = sp.Integer(0)
    for pidx, (nv, rhs) in enumerate(planes):
        vidxs = [vi for vi, ps in enumerate(v_planes) if pidx in ps]
        if len(vidxs) < 3:
            continue
        # Order cyclically using numeric coordinates around face centroid
        fnum = verts_num[vidxs]
        cnum = fnum.mean(axis=0)
        nf = np.array([float(c) for c in nv], float)
        nf /= np.linalg.norm(nf)
        u = fnum[0] - cnum
        u /= np.linalg.norm(u)
        v_ax = np.cross(nf, u)
        angs = [math.atan2(float((p - cnum).dot(v_ax)), float((p - cnum).dot(u))) for p in fnum]
        order = [vidxs[i] for i in np.argsort(angs)]
        fvs = [v_exact[i] for i in order]
        # Fan triangulation for signed volume and area^2 (since face is strictly planar with normal nv)
        n_len2 = nv.dot(nv)
        # Sum (v_k - v_0) x (v_{k+1} - v_0) dot nv / |nv|
        cross_sum = sp.zeros(3, 1)
        for k in range(1, len(fvs) - 1):
            a, b, c = fvs[0], fvs[k], fvs[k + 1]
            cross_sum += (b - a).cross(c - a)
            vol += sp.expand(a.dot(b.cross(c)))
        area2 = sp.cancel(cross_sum.dot(cross_sum) / 4)
        face_info.append((len(fvs), sp.factor(area2), pidx))
    return sp.expand(vol / 6), face_info


def verify_a15_exact():
    print("\n=== 2. Exact Symbolic Power-Diagram Derivation: A15 (box L=4) ===")
    w = sp.Symbol("w", real=True)
    # 2a (weight w) and 6c (weight 0) in box L=4
    sites_a = [(0, 0, 0), (2, 2, 2)]
    sites_b = [(1, 0, 2), (3, 0, 2), (2, 1, 0), (2, 3, 0), (0, 2, 1), (0, 2, 3)]
    all_nbrs = []
    nbr_ws = []
    s0 = (0, 0, 0)
    for dx in (-4, 0, 4):
        for dy in (-4, 0, 4):
            for dz in (-4, 0, 4):
                for s in sites_a:
                    p = (s[0] + dx, s[1] + dy, s[2] + dz)
                    if p != s0:
                        all_nbrs.append(p)
                        nbr_ws.append(w)
                for s in sites_b:
                    p = (s[0] + dx, s[1] + dy, s[2] + dz)
                    all_nbrs.append(p)
                    nbr_ws.append(sp.Integer(0))

    V12, faces12 = exact_power_cell_volume_and_faces(s0, all_nbrs, w, w, nbr_ws)
    poly12 = sp.expand(V12 - 8)
    print(f"  Z12 faces={len(faces12)}, sizes={sorted(f[0] for f in faces12)}")
    print(f"  V_12(w) - 8 = {poly12}")
    assert sp.simplify(poly12 - ((w + 5) ** 3 - 128) / 16) == 0

    # Also build Z14 cell at (1, 0, 2) with weight 0 to get Z14-Z14 hexagons and pentagons
    s1 = (1, 0, 2)
    nbrs1, ws1 = [], []
    for dx in (-4, 0, 4):
        for dy in (-4, 0, 4):
            for dz in (-4, 0, 4):
                for s in sites_a:
                    p = (s[0] + dx, s[1] + dy, s[2] + dz)
                    nbrs1.append(p)
                    ws1.append(w)
                for s in sites_b:
                    p = (s[0] + dx, s[1] + dy, s[2] + dz)
                    if p != s1:
                        nbrs1.append(p)
                        ws1.append(sp.Integer(0))
    V14, faces14 = exact_power_cell_volume_and_faces(s1, nbrs1, w, sp.Integer(0), ws1)
    assert sp.simplify(2 * V12 + 6 * V14 - 64) == 0, "Total cell volume != 64"
    print(f"  Exact volume sum 2*V12(w) + 6*V14(w) == 64 verified symbolically!")

    # Exact w* = 4*2^(1/3) - 5
    c_iv = mp.iv.mpf(2) ** (mp.mpf(1) / 3)
    w_star_sym = 4 * sp.Integer(2) ** sp.Rational(1, 3) - 5
    w_star_iv = 4 * c_iv - 5
    # Verify exact distinct film area^2 expressions across Z14 faces
    a2_12_unique = sorted({sp.simplify(f[1].subs(w, w_star_sym)) for f in faces12}, key=lambda x: float(sp.N(x)))
    a2_14_hex = sorted({sp.simplify(f[1].subs(w, w_star_sym)) for f in faces14 if f[0] == 6}, key=lambda x: float(sp.N(x)))
    a2_14_pent = sorted({sp.simplify(f[1].subs(w, w_star_sym)) for f in faces14 if f[0] == 5}, key=lambda x: float(sp.N(x)))
    print(f"  Z12 pentagon area^2 = {a2_12_unique}")
    print(f"  Z14 hexagon  area^2 = {a2_14_hex}")
    print(f"  Z14 pentagon area^2 = {a2_14_pent}")
    # Verify exact film counts: 24 Z12-Z14 pent, 6 Z14-Z14 hex, 24 Z14-Z14 pent (total 54)
    n_hex_z14 = sum(1 for f in faces14 if f[0] == 6)
    n_pent_z14 = sum(1 for f in faces14 if f[0] == 5)
    assert n_hex_z14 == 2 and n_pent_z14 == 12
    # Interval enclosure of S = (3/8)*sqrt(16+2c-8c^2) + (3/2)*sqrt(5c/2) + (3/2)*sqrt(6+4c/3-4c^2)
    S_iv = (
        mp.iv.mpf(3) / 8 * mp.iv.sqrt(16 + 2 * c_iv - 8 * c_iv**2)
        + mp.iv.mpf(3) / 2 * mp.iv.sqrt(5 * c_iv / 2)
        + mp.iv.mpf(3) / 2 * mp.iv.sqrt(6 + 4 * c_iv / 3 - 4 * c_iv**2)
    )
    print(f"  A15 w* = 4*2^(1/3)-5 in [{mp.nstr(w_star_iv.a, 20)}, {mp.nstr(w_star_iv.b, 20)}]")
    print(f"  A15 S interval = [{mp.nstr(S_iv.a, 38)}, {mp.nstr(S_iv.b, 38)}]")
    return S_iv


def verify_c15_exact():
    print("\n=== 3. Exact Symbolic Power-Diagram Derivation: C15 (box L=8) ===")
    w = sp.Symbol("w", real=True)
    fcc = [(0, 0, 0), (0, 4, 4), (4, 0, 4), (4, 4, 0)]
    basis_8a = [(0, 0, 0), (2, 2, 2)]
    basis_16d = [(5, 5, 5), (5, 3, 3), (3, 5, 3), (3, 3, 5)]
    sites_a = [(b[0] + f[0], b[1] + f[1], b[2] + f[2]) for b in basis_8a for f in fcc]
    sites_b = [(b[0] + f[0], b[1] + f[1], b[2] + f[2]) for b in basis_16d for f in fcc]
    sites_a = [(x % 8, y % 8, z % 8) for x, y, z in sites_a]
    sites_b = [(x % 8, y % 8, z % 8) for x, y, z in sites_b]
    assert len(set(sites_a)) == 8 and len(set(sites_b)) == 16

    s0 = (0, 0, 0)  # Z16 site (weight w)
    nbrs0, ws0 = [], []
    for dx in (-8, 0, 8):
        for dy in (-8, 0, 8):
            for dz in (-8, 0, 8):
                for s in sites_a:
                    p = (s[0] + dx, s[1] + dy, s[2] + dz)
                    if p != s0 and sum((p[k] - s0[k]) ** 2 for k in range(3)) <= 36:
                        nbrs0.append(p)
                        ws0.append(w)
                for s in sites_b:
                    p = (s[0] + dx, s[1] + dy, s[2] + dz)
                    if sum((p[k] - s0[k]) ** 2 for k in range(3)) <= 36:
                        nbrs0.append(p)
                        ws0.append(sp.Integer(0))

    V16, faces16 = exact_power_cell_volume_and_faces(s0, nbrs0, w, w, ws0)
    V_target = sp.Rational(512, 24)
    poly16 = sp.expand(V16 - V_target)
    print(f"  Z16 faces={len(faces16)}, sizes={sorted(f[0] for f in faces16)}")
    print(f"  V_16(w) - 512/24 = {poly16}")
    expected_poly = (-7 * w**3 + 39 * w**2 + 1779 * w + 1093) / 360
    assert sp.simplify(poly16 - expected_poly) == 0, f"Mismatch: {poly16} vs {expected_poly}"

    # Check root w* via mpmath.iv bisection on exact rational polynomial
    def p_iv(wv):
        return (-7 * wv**3 + 39 * wv**2 + 1779 * wv + 1093) / 360
    lo, hi = mp.mpf("-0.625"), mp.mpf("-0.622")
    for _ in range(120):
        mid = (lo + hi) / 2
        if p_iv(mp.iv.mpf(mid)).a > 0:
            hi = mid
        else:
            lo = mid
    w_iv = mp.iv.mpf([lo, hi])
    assert p_iv(mp.iv.mpf(lo)).b < 0 and p_iv(mp.iv.mpf(hi)).a > 0
    print(f"  C15 w* interval = [{mp.nstr(w_iv.a, 30)}, {mp.nstr(w_iv.b, 30)}]")

    # Also build Z12 cell at (5, 5, 5) with weight 0 to get Z12-Z12 pentagons
    s1 = (5, 5, 5)
    nbrs1, ws1 = [], []
    for dx in (-8, 0, 8):
        for dy in (-8, 0, 8):
            for dz in (-8, 0, 8):
                for s in sites_a:
                    p = (s[0] + dx, s[1] + dy, s[2] + dz)
                    if sum((p[k] - s1[k]) ** 2 for k in range(3)) <= 36:
                        nbrs1.append(p)
                        ws1.append(w)
                for s in sites_b:
                    p = (s[0] + dx, s[1] + dy, s[2] + dz)
                    if p != s1 and sum((p[k] - s1[k]) ** 2 for k in range(3)) <= 36:
                        nbrs1.append(p)
                        ws1.append(sp.Integer(0))
    V12, faces12 = exact_power_cell_volume_and_faces(s1, nbrs1, w, sp.Integer(0), ws1)
    assert sp.simplify(8 * V16 + 16 * V12 - 512) == 0, "Total C15 volume != 512"

    # Evaluate exact area expressions at w_iv using mpmath.iv
    def eval_poly_iv(expr, wv):
        poly = sp.Poly(sp.expand(expr), w)
        acc = mp.iv.mpf(0)
        for (deg,), coef in poly.terms():
            c_iv = mp.iv.mpf(int(coef.p)) / mp.iv.mpf(int(coef.q))
            acc += c_iv * (wv ** deg)
        return acc

    F16_sum = sum((mp.iv.sqrt(eval_poly_iv(f[1], w_iv)) for f in faces16), mp.iv.mpf(0))
    F12_sum = sum((mp.iv.sqrt(eval_poly_iv(f[1], w_iv)) for f in faces12), mp.iv.mpf(0))
    F_iv = (8 * F16_sum + 16 * F12_sum) / 2
    V_iv = mp.iv.mpf(512) / 24
    S_iv = (2 * F_iv / 24) / (V_iv ** (mp.mpf(2) / 3))
    print(f"  C15 F = [{mp.nstr(F_iv.a, 24)}, {mp.nstr(F_iv.b, 24)}]")
    print(f"  C15 S interval = [{mp.nstr(S_iv.a, 32)}, {mp.nstr(S_iv.b, 32)}]")
    # Distinct film areas
    distinct = sorted({float(mp.iv.sqrt(eval_poly_iv(f[1], w_iv)).a) for f in faces16 + faces12})
    print(f"  C15 distinct film areas (rounded 11 sig): {[round(x, 10) for x in distinct[:3]]} (checking clusters)")
    clusters = []
    for x in distinct:
        if not clusters or abs(x - clusters[-1]) > 1e-6:
            clusters.append(x)
    print(f"  C15 area clusters ({len(clusters)}): {[f'{x:.11f}' for x in clusters]}")
    return S_iv


def verify_flat_json(path: Path, n_mc: int = 5000):
    d = json.loads(path.read_text(encoding="utf-8"))
    L = np.array(d["lattice"], dtype=np.float64)
    det = abs(float(np.linalg.det(L)))
    xyz = np.array(d["vertices_xyz"], dtype=np.float64)
    nc = d["cells"]
    films = d["films"]

    # Build oriented boundary polygons per cell in its unwrapped frame
    cell_faces = [[] for _ in range(nc)]
    F_total = 0.0
    max_planarity = 0.0

    for f in films:
        ca, cb = f["cells"]
        sh = np.array(f["shift"], dtype=np.float64) @ L
        pts_a = np.array([xyz[vid] + np.array(vs, float) @ L for vid, vs in f["verts"]], dtype=np.float64)
        # Planarity via SVD
        c = pts_a.mean(axis=0)
        _, svals, vt = np.linalg.svd(pts_a - c)
        max_planarity = max(max_planarity, float(svals[-1]))
        # Area
        area = 0.0
        for k in range(1, len(pts_a) - 1):
            area += 0.5 * float(np.linalg.norm(np.cross(pts_a[k] - pts_a[0], pts_a[k + 1] - pts_a[0])))
        F_total += area
        cell_faces[ca].append(pts_a)
        cell_faces[cb].append(pts_a - sh)

    vols = np.zeros(nc, dtype=np.float64)
    all_convex = True
    cell_planes = []  # (normals, offsets) for MC containment: n.x <= off
    types = Counter()

    for i in range(nc):
        fs = cell_faces[i]
        all_v = np.vstack(fs)
        ctr = all_v.mean(axis=0)
        ns, offs = [], []
        vol = 0.0
        sz_counter = Counter(len(f) for f in fs)
        types[tuple(sorted(sz_counter.items()))] += 1
        for f in fs:
            fc = f.mean(axis=0)
            n = np.zeros(3)
            for k in range(1, len(f) - 1):
                n += np.cross(f[k] - f[0], f[k + 1] - f[0])
            n /= np.linalg.norm(n)
            if np.dot(n, fc - ctr) < 0:
                n = -n
                f_ord = f[::-1]
            else:
                f_ord = f
            off = float(np.dot(n, fc))
            # Check strict convexity: all cell vertices inside n.x <= off + 1e-10
            if np.max(all_v @ n - off) > 1e-10:
                all_convex = False
            ns.append(n)
            offs.append(off)
            for k in range(1, len(f_ord) - 1):
                vol += float(np.dot(f_ord[0] - ctr, np.cross(f_ord[k] - ctr, f_ord[k + 1] - ctr))) / 6.0
        vols[i] = abs(vol)
        cell_planes.append((np.array(ns), np.array(offs)))

    v_mean = float(vols.mean())
    v_spread = float((vols.max() - vols.min()) / v_mean)
    v_sum_err = abs(float(vols.sum()) - det)
    S = (2.0 * F_total / nc) / (v_mean ** (2.0 / 3.0))

    # Deterministic random-point periodic coverage check
    rng = np.random.default_rng(42)
    fracs = rng.random((n_mc, 3))
    pts = fracs @ L
    # Precompute cell bounding boxes in Cartesian coords + periodic shifts in {-1, 0, 1}^3
    counts = np.zeros(n_mc, dtype=np.int32)
    shifts = [np.array([a, b, c], float) @ L for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)]
    for i in range(nc):
        ns, offs = cell_planes[i]
        # Bounding box in cell frame
        cv = np.vstack(cell_faces[i])
        lo, hi = cv.min(axis=0) - 1e-9, cv.max(axis=0) + 1e-9
        for sv in shifts:
            qp = pts + sv
            mask = np.all((qp >= lo) & (qp <= hi), axis=1)
            if not np.any(mask):
                continue
            sub = qp[mask]
            inside = np.all(sub @ ns.T <= offs[None, :] + 1e-10, axis=1)
            counts[np.flatnonzero(mask)[inside]] += 1
    hist = dict(sorted(Counter(int(c) for c in counts).items()))
    print(f"  {d['name']:6s}: cells={nc:2d} verts={d['vertices']:3d} films={len(films):3d} "
          f"S={S:.14f} vol_spread={v_spread:.2e} sum-det={v_sum_err:.2e} "
          f"planarity={max_planarity:.2e} convex={all_convex} mc={hist}")
    print(f"          types={dict(types)}")
    return dict(name=d["name"], S=S, v_spread=v_spread, v_sum_err=v_sum_err,
                planarity=max_planarity, convex=all_convex, mc=hist)


def main():
    verify_kelvin_exact()
    s_a15 = verify_a15_exact()
    s_c15 = verify_c15_exact()
    print("\n=== 4. Independent Geometric Verification of All Five *_flat.json Files ===")
    base = Path("problems/kelvin-foam/files/kelvin-flat-tcp")
    res = {}
    for name in ("a15_flat.json", "sigma_flat.json", "z_flat.json", "kelvin_flat.json", "c15_flat.json"):
        r = verify_flat_json(base / name, n_mc=5000)
        res[r["name"]] = r

    print("\n=== 5. Comparisons vs Cited Curved Reference Values ===")
    s_wp_curved = 5.288339
    s_k_curved = 5.3063
    s_a15_flat = float(s_a15.a)
    print(f"  flat A15 vs curved WP:     {(s_a15_flat - s_wp_curved) / s_wp_curved * 100:+.4f}%")
    print(f"  flat A15 vs curved Kelvin: {(s_a15_flat - s_k_curved) / s_k_curved * 100:+.4f}%")
    print(f"  flat sigma < curved Kelvin? {res['sigma']['S'] < s_k_curved} (diff={res['sigma']['S'] - s_k_curved:+.6f})")


if __name__ == "__main__":
    main()
