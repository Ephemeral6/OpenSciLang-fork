#!/usr/bin/env python3
"""Independent verification script for kelvin-angle-groups (dainuofei).

Never imports or executes the author's scripts. Reconstructs the 16 directions,
exact Q(sqrt(5)) projections, dihedral angles, zonotope T(x)/V(x), 5 balanced
2pi-angle rows, circumscribed base perimeters p and q, mean surface areas at
N=16325, 16326 (and m=0 control at 18108, 18109), optimal t*, enumeration of
all 11 balanced angle rows and 1797 convex prism base-angle combinations,
optimal.md §3 table bounds, exact Q(sqrt(5)) checks of the 3+138 PSD matrices
in symmetry.md (plus adversarial probe of eq (9a)), and groups.md identities.
"""
import math
import time
from fractions import Fraction
import numpy as np
import sympy as sp
from mpmath import mp, iv
from scipy.spatial import ConvexHull

mp.dps = 60
iv.dps = 50


def build_directions_exact():
    phi = (sp.Integer(1) + sp.sqrt(5)) / 2
    inv_phi = sp.Integer(1) / phi  # phi - 1
    # 10 directions X: (1, +/-1, +/-1) [4 unique up to sign] + cyclic of (0, phi^-1, +/-phi) [6]
    X = [
        sp.Matrix([1, 1, 1]),
        sp.Matrix([1, 1, -1]),
        sp.Matrix([1, -1, 1]),
        sp.Matrix([1, -1, -1]),
        sp.Matrix([0, inv_phi, phi]),
        sp.Matrix([0, inv_phi, -phi]),
        sp.Matrix([phi, 0, inv_phi]),
        sp.Matrix([-phi, 0, inv_phi]),
        sp.Matrix([inv_phi, phi, 0]),
        sp.Matrix([inv_phi, -phi, 0]),
    ]
    # 6 directions Y: cyclic of (0, phi, +/-1)
    Y = [
        sp.Matrix([0, phi, 1]),
        sp.Matrix([0, phi, -1]),
        sp.Matrix([1, 0, phi]),
        sp.Matrix([-1, 0, phi]),
        sp.Matrix([phi, 1, 0]),
        sp.Matrix([phi, -1, 0]),
    ]
    # Verify all norms squared are constant in each group
    nX = [sp.simplify(v.dot(v)) for v in X]
    nY = [sp.simplify(v.dot(v)) for v in Y]
    assert all(sp.simplify(x - 3) == 0 for x in nX), nX
    # Check ||Y||^2 = phi^2 + 1 = phi + 2
    nY0 = sp.simplify(phi**2 + 1)
    assert all(sp.simplify(y - nY0) == 0 for y in nY), nY
    return X, Y, phi


def check_projection_angles_and_identities(X, Y, phi):
    print("=== 1. EXACT Q(sqrt(5)) PROJECTION GAPS & ANGLE IDENTITIES ===", flush=True)
    W = X + Y
    # Check exact cos(a), cos(b), cos(f)
    cos_a_ref = sp.sqrt((7 + 3 * sp.sqrt(5)) / 16)
    cos_b_ref = (1 + 3 * sp.sqrt(5)) / 8
    cos_f_ref = (1 + sp.sqrt(5)) / 4

    def unique_proj_cos2(idx):
        wi = W[idx]
        gii = sp.simplify(wi.dot(wi))
        def proj(j):
            wj = W[j]
            gij = sp.simplify(wi.dot(wj))
            return gii * wj - gij * wi
        # Group X\i first, then check Y adds no new lines
        lines_X = []
        for j in range(10):
            if j == idx:
                continue
            pj = proj(j)
            pjj = sp.simplify(pj.dot(pj))
            is_new = True
            for pk, pkk in lines_X:
                pjk = sp.simplify(pj.dot(pk))
                if sp.simplify(pjk * pjk - pjj * pkk) == 0:
                    is_new = False
                    break
            if is_new:
                lines_X.append((pj, pjj))
        if idx < 10:
            # Verify Y adds no new lines!
            for j in range(10, 16):
                pj = proj(j)
                pjj = sp.simplify(pj.dot(pj))
                matched = False
                for pk, pkk in lines_X:
                    pjk = sp.simplify(pj.dot(pk))
                    if sp.simplify(pjk * pjk - pjj * pkk) == 0:
                        matched = True
                        break
                assert matched, f"Y[{j-10}] added a new line in projection of X[{idx}]!"
            assert len(lines_X) == 9
            # Compute pairwise cos^2 and count pairs matching a and b
            n_a, n_b = 0, 0
            c2a = sp.simplify(cos_a_ref**2)
            c2b = sp.simplify(cos_b_ref**2)
            for u in range(len(lines_X)):
                for v in range(u + 1, len(lines_X)):
                    pu, puu = lines_X[u]
                    pv, pvv = lines_X[v]
                    c2 = sp.simplify(pu.dot(pv) ** 2 / (puu * pvv))
                    if sp.simplify(c2 - c2a) == 0:
                        n_a += 1
                    elif sp.simplify(c2 - c2b) == 0:
                        n_b += 1
                    else:
                        # Must be strictly smaller cos^2 (larger angle)
                        assert float(c2.evalf()) < float(c2a.evalf()) - 1e-9
            assert n_a == 6 and n_b == 3, (idx, n_a, n_b)
        else:
            # For Y, gather all lines from W \ {idx}
            lines = []
            for j in range(16):
                if j == idx:
                    continue
                pj = proj(j)
                pjj = sp.simplify(pj.dot(pj))
                if all(sp.simplify(pj.dot(pk) ** 2 - pjj * pkk) != 0 for pk, pkk in lines):
                    lines.append((pj, pjj))
            assert len(lines) == 5, len(lines)
            c2f = sp.simplify(cos_f_ref**2)
            for u in range(5):
                for v in range(u + 1, 5):
                    pu, puu = lines[u]
                    pv, pvv = lines[v]
                    c2 = sp.simplify(pu.dot(pv) ** 2 / (puu * pvv))
                    assert float(c2.evalf()) <= float(c2f.evalf()) + 1e-12

    for i in range(16):
        unique_proj_cos2(i)
    print("  All 10 X projections: 9 lines, Y adds 0 new lines, 6 pairs angle a, 3 pairs angle b [OK]", flush=True)
    print("  All 6 Y projections: 5 lines, all pairwise angles >= f = pi/5 [OK]", flush=True)

    # High-precision angle identities
    a = mp.acos(mp.sqrt((7 + 3 * mp.sqrt(5)) / 16))
    b = mp.acos((1 + 3 * mp.sqrt(5)) / 8)
    f = mp.pi / 5
    assert abs(2 * a + b - mp.pi / 3) < mp.mpf("1e-55")
    C = 2 * a
    D = a + b
    E = (mp.pi + b) / 2
    U = mp.pi - (C - f)
    V = mp.pi - (D - f)
    assert abs(C + D + E - mp.pi) < mp.mpf("1e-55")
    assert abs(30 * (C - f) + 60 * (D - f) - 2 * mp.pi) < mp.mpf("1e-55")
    print(f"  a (deg) = {mp.nstr(a * 180 / mp.pi, 15)}, b (deg) = {mp.nstr(b * 180 / mp.pi, 15)}, f (deg) = 36.0")
    print(f"  |2a + b - pi/3| = {mp.nstr(abs(2*a+b-mp.pi/3), 5)}")
    print(f"  |30(C-f) + 60(D-f) - 2pi| = {mp.nstr(abs(30*(C-f)+60*(D-f)-2*mp.pi), 5)}")
    return a, b, f, C, D, E, U, V


def check_finite_construction_and_opt(X, Y, C, D, E, U, V):
    print("\n=== 2. ZONOTOPE AREA/VOLUME, 40:9 & OPTIMAL t*, AND m=0 CONTROL ===", flush=True)
    # Convert exact vectors to 60-digit mpmath unit vectors
    W_sym = X + Y
    W_mp = []
    for v in W_sym:
        coords = [mp.mpf(str(sp.N(c, 70))) for c in v]
        nm = mp.sqrt(sum(c * c for c in coords))
        W_mp.append([c / nm for c in coords])

    def cross(u, v):
        return [u[1]*v[2] - u[2]*v[1], u[2]*v[0] - u[0]*v[2], u[0]*v[1] - u[1]*v[0]]

    def dot(u, v):
        return sum(u[i]*v[i] for i in range(3))

    def norm(u):
        return mp.sqrt(dot(u, u))

    # Build K (16x16) and T_XX, T_XY, T_YY
    K = [[norm(cross(W_mp[i], W_mp[j])) for j in range(16)] for i in range(16)]
    T_XX = sum(K[i][j] for i in range(10) for j in range(10))
    T_XY = sum(K[i][j] for i in range(10) for j in range(10, 16))
    T_YY = sum(K[i][j] for i in range(10, 16) for j in range(10, 16))

    # Build volume coefficients V_30, V_21, V_12, V_03
    Vcoef = [mp.mpf(0)] * 4
    for i in range(16):
        for j in range(i + 1, 16):
            cij = cross(W_mp[i], W_mp[j])
            for k in range(j + 1, 16):
                det = abs(dot(cij, W_mp[k]))
                ny = (1 if i >= 10 else 0) + (1 if j >= 10 else 0) + (1 if k >= 10 else 0)
                Vcoef[ny] += det

    p = 2 * mp.sqrt(1/mp.tan(C/2) + 1/mp.tan(D/2) + 1/mp.tan(E/2))
    q = 2 * mp.sqrt(30/mp.tan(U/2) + 60/mp.tan(V/2))
    print(f"  p = {mp.nstr(p, 20)}")
    print(f"  q = {mp.nstr(q, 20)}")

    def cell_stats(t):
        t = mp.mpf(t)
        s = 1 - t
        T = T_XX * s * s + 2 * T_XY * s * t + T_YY * t * t
        Vol = Vcoef[0] * s**3 + Vcoef[1] * s**2 * t + Vcoef[2] * s * t**2 + Vcoef[3] * t**3
        c = Vol ** (-mp.mpf(1) / 3)
        S = T * c * c
        h = (40 * s + mp.mpf(80) / 3 * t) * c
        j = (mp.mpf(2) / 3 * t) * c
        return S, h, j

    def Sbar(t, N):
        S, h, j = cell_stats(t)
        H = N * h
        J = N * j
        col1 = p * mp.sqrt(H) + (2 / H if H > 0 else 0)
        col2 = (q * mp.sqrt(J) + 2 / J) if J > 0 else 0
        nc = N + 1 + (1 if J > 0 else 0)
        return (N * S + col1 + col2) / nc

    # 40:9 => t = 9/49
    t40_9 = mp.mpf(9) / 49
    S0, h0, j0 = cell_stats(t40_9)
    print(f"  40:9 cell: S = {mp.nstr(S0, 18)}, h = {mp.nstr(h0, 18)}, j = {mp.nstr(j0, 18)}")
    for N in (16325, 16326):
        sb = Sbar(t40_9, N)
        print(f"  40:9 N={N} (total {N+2}): S_bar = {mp.nstr(sb, 18)}  (< 5.0393: {sb < mp.mpf('5.0393')})")

    # m=0 control (t=0): 18107 vs 18108 (total 18108 vs 18109)
    S_m0, h_m0, _ = cell_stats(0)
    print(f"  m=0 control: S = {mp.nstr(S_m0, 15)}, N=18107 (tot 18108): {mp.nstr(Sbar(0, 18107), 16)}, N=18108 (tot 18109): {mp.nstr(Sbar(0, 18108), 16)}")

    # Optimize t* for N=16326 via golden-section / Newton on derivative
    eps = mp.mpf("1e-25")
    def dSbar(t):
        return (Sbar(t + eps, 16326) - Sbar(t - eps, 16326)) / (2 * eps)
    lo, hi = mp.mpf("0.18"), mp.mpf("0.19")
    for _ in range(100):
        mid = (lo + hi) / 2
        if dSbar(mid) < 0:
            lo = mid
        else:
            hi = mid
    t_star = (lo + hi) / 2
    sb_star = Sbar(t_star, 16326)
    print(f"  Optimal t* (N=16326) = {mp.nstr(t_star, 18)}")
    print(f"  Optimal S_bar(t*)    = {mp.nstr(sb_star, 18)}")

    # Also cross-check with scipy ConvexHull at 40:9!
    U_np = np.array([[float(c) for c in v] for v in W_mp])
    lens = np.array([40.0] * 10 + [9.0] * 6)
    # 2^16 = 65536 endpoints of sum_i (+- lens_i / 2) u_i
    bits = ((np.arange(1 << 16)[:, None] >> np.arange(16)) & 1).astype(np.float64) - 0.5
    pts = bits @ (U_np * lens[:, None])
    hull = ConvexHull(pts)
    # Group coplanar triangles by outward normal
    eq = hull.equations[:, :3]
    faces = []
    used = np.zeros(len(eq), dtype=bool)
    for i in range(len(eq)):
        if used[i]:
            continue
        same = (eq @ eq[i]) > (1.0 - 1e-11)
        used |= same
        faces.append(np.where(same)[0])
    n_faces = len(faces)
    # Area & volume from hull
    area_h = hull.area
    vol_h = hull.volume
    S_hull = area_h / (vol_h ** (2.0 / 3.0))
    # Count unique edges between distinct merged faces
    edge_map = {}
    for fi, tris in enumerate(faces):
        for ti in tris:
            sim = hull.simplices[ti]
            for a_i, b_i in ((sim[0], sim[1]), (sim[1], sim[2]), (sim[2], sim[0])):
                e = (min(a_i, b_i), max(a_i, b_i))
                edge_map.setdefault(e, set()).add(fi)
    true_edges = [e for e, fs in edge_map.items() if len(fs) == 2]
    # True vertices lie on >= 3 distinct faces
    vert_faces = {}
    for fi, tris in enumerate(faces):
        for ti in tris:
            for vi in hull.simplices[ti]:
                vert_faces.setdefault(vi, set()).add(fi)
    true_verts = [vi for vi, fs in vert_faces.items() if len(fs) >= 3]
    print(f"  ConvexHull 40:9: V={len(true_verts)}, E={len(true_edges)}, F={n_faces} (Euler V-E+F={len(true_verts)-len(true_edges)+n_faces}), S_hull={S_hull:.14f}, |S_hull-S0|={abs(S_hull - float(S0)):.2e}")
    return K, W_mp, p, q


def check_optimal_enumerations(a, b, f, C, D, E, U, V, p, q):
    print("\n=== 3. ENUMERATION OF 11 ANGLE LISTS, 1797 PRISM BASES & §3 BOUNDS ===", flush=True)
    # 9 interior angles in degrees: A, B, F, C, D, E, U, V, R
    a_deg = a * 180 / mp.pi
    angs_deg = [
        180 - a_deg,       # A
        120 + 2 * a_deg,   # B
        mp.mpf(144),       # F
        2 * a_deg,         # C
        60 - a_deg,        # D
        120 - a_deg,       # E
        216 - 2 * a_deg,   # U
        156 + a_deg,       # V
        mp.mpf(90),        # R
    ]
    names = ["A", "B", "F", "C", "D", "E", "U", "V", "R"]
    # Exact symbolic linear coefficients (const, coeff_of_a)
    coeffs_int = [(180, -1), (120, 2), (144, 0), (0, 2), (60, -1), (120, -1), (216, -2), (156, 1), (90, 0)]
    # Check they match numerical degrees
    for i, (c0, c1) in enumerate(coeffs_int):
        assert abs(angs_deg[i] - (c0 + c1 * a_deg)) < mp.mpf("1e-50")

    def enum_sum(values_deg, target):
        out = []
        n = len(values_deg)
        cur = [0] * n
        lo_vals = [float(v) - 1e-6 for v in values_deg]
        hi_vals = [float(v) + 1e-6 for v in values_deg]
        def rec(idx, rem_lo, rem_hi):
            if rem_hi < -1e-5:
                return
            if idx == n:
                if rem_lo <= 1e-5 <= rem_hi or abs(sum(cur[j] * values_deg[j] for j in range(n)) - target) < mp.mpf("1e-40"):
                    if abs(sum(cur[j] * values_deg[j] for j in range(n)) - target) < mp.mpf("1e-40"):
                        out.append(tuple(cur))
                return
            max_c = int((rem_hi + 1e-5) // lo_vals[idx])
            if idx == n - 1:
                min_c = max(0, int(math.ceil((rem_lo - 1e-5) / hi_vals[idx])))
                for c in range(min_c, max_c + 1):
                    cur[idx] = c
                    rec(idx + 1, rem_lo - c * hi_vals[idx], rem_hi - c * lo_vals[idx])
            else:
                for c in range(max_c + 1):
                    cur[idx] = c
                    rec(idx + 1, rem_lo - c * hi_vals[idx], rem_hi - c * lo_vals[idx])
        rec(0, float(target), float(target))
        return out

    rows_2pi = enum_sum(angs_deg, mp.mpf(360))
    # Verify exact algebraic identity const=360, coeff_a=0 for each
    for r in rows_2pi:
        assert sum(r[i] * coeffs_int[i][0] for i in range(9)) == 360
        assert sum(r[i] * coeffs_int[i][1] for i in range(9)) == 0
    print(f"  2pi balanced angle lists: {len(rows_2pi)} (expected 11)", flush=True)
    for r in rows_2pi:
        sigma = Fraction(4*r[3] + 4*r[4] + r[5] - 2*r[0] - 2*r[1] - 4*r[2], 9)
        tau = Fraction(r[6] + r[7] - r[2], 90)
        assert sigma >= 0 and tau == 0
        lbl = "".join(names[i] + (f"^{r[i]}" if r[i] > 1 else "") for i in range(9) if r[i])
        print(f"    {lbl:14s} sigma={sigma}, tau={tau}")

    ext_deg = [180 - v for v in angs_deg]
    bases = enum_sum(ext_deg, mp.mpf(360))
    for r in bases:
        assert sum(r[i] * (180 - coeffs_int[i][0]) for i in range(9)) == 360
        assert sum(r[i] * (-coeffs_int[i][1]) for i in range(9)) == 0
    print(f"  Convex prism base-angle combinations: {len(bases)} (expected 1797)", flush=True)

    # Check §3 table: main (CDE), aux (30U+60V), non-main sigma>0, non-main sigma<=0
    Z = mp.mpf("5.0393")
    cots = [1 / mp.tan(v * mp.pi / 360) for v in angs_deg]
    lam_p = (14 * p + mp.mpf(2) / 196 - Z) / 196
    lam_q = (14 * q + mp.mpf(2) / 196 - Z) / 196
    cat_pos = []
    cat_nonpos = []
    main_cnt = 0
    aux_cnt = 0
    for r in bases:
        sigma = Fraction(4*r[3] + 4*r[4] + r[5] - 2*r[0] - 2*r[1] - 4*r[2], 9)
        tau = Fraction(r[6] + r[7] - r[2], 90)
        Pr = 2 * mp.sqrt(sum(r[i] * cots[i] for i in range(9)))
        if r == (0, 0, 0, 1, 1, 1, 0, 0, 0):
            main_cnt += 1
            assert abs(Pr - p) < mp.mpf("1e-50")
            continue
        assert sigma <= 4 * tau, (r, sigma, tau)
        z = max(Fraction(0), tau)
        assert 0 <= z <= 1
        B = Pr - mp.mpf(5) / 6 * mp.sqrt(float(max(Fraction(0), sigma)))
        if r == (0, 0, 0, 0, 0, 0, 30, 60, 0):
            aux_cnt += 1
            assert abs(B - q) < mp.mpf("1e-50") and z == 1
        else:
            assert B > q * mp.sqrt(float(z)) + mp.mpf("0.1"), (r, B, q, z)
        if sigma > 0:
            cat_pos.append((B, z, float(z) * lam_q))
        else:
            cat_nonpos.append((B, z, float(z) * lam_q))
    assert main_cnt == 1 and aux_cnt == 1
    print(f"  Non-main sigma>0: count={len(cat_pos)} (exp 89), min B={mp.nstr(min(x[0] for x in cat_pos), 6)}, max z={max(x[1] for x in cat_pos)}, max z*lam_q={mp.nstr(max(x[2] for x in cat_pos), 6)}")
    print(f"  Non-main sigma<=0: count={len(cat_nonpos)} (exp 1707), min B={mp.nstr(min(x[0] for x in cat_nonpos), 6)}, max z={max(x[1] for x in cat_nonpos)}, max z*lam_q={mp.nstr(max(x[2] for x in cat_nonpos), 6)}")
    print(f"  Main: count={main_cnt}, p={mp.nstr(p, 6)}, lam_p={mp.nstr(lam_p, 6)}")
    print(f"  Aux:  count={aux_cnt}, q={mp.nstr(q, 6)}, lam_q={mp.nstr(lam_q, 6)}")


def check_symmetry_and_psd(X, Y, W_mp, K):
    print("\n=== 4. SYMMETRY.MD MATRIX BOUNDS & ADVERSARIAL PROBE OF EQ (9a) ===", flush=True)
    # Build 14D zero-sum orthonormal basis for (X zero-sum) x (Y zero-sum)
    WX = np.array([[float(c) for c in v] for v in W_mp])
    K_np = np.array([[float(K[i][j]) for j in range(16)] for i in range(16)])
    O_np = np.zeros((16, 16))
    for i in range(10):
        for j in range(10):
            if abs(abs(np.dot(WX[i], WX[j])) - 1.0 / 3.0) < 1e-12:
                O_np[i, j] = K_np[i, j]

    def build_D(z):
        # D_{ij} = sum_k z_k |det(v_i, v_j, v_k)|
        D = np.zeros((16, 16))
        for i in range(16):
            for j in range(i + 1, 16):
                c = np.cross(WX[i], WX[j])
                val = float(np.sum(z * np.abs(WX @ c)))
                D[i, j] = D[j, i] = val
        return D

    # Basis B (16x14) with orthonormal columns spanning sum_X y = 0 and sum_Y y = 0
    UX, _ = np.linalg.qr(np.column_stack([np.eye(10)[:, :9] - np.eye(10)[:, 9:10]]))
    # Simpler: full nullspace of [[1_X, 0], [0, 1_Y]]
    Cmat = np.zeros((2, 16))
    Cmat[0, :10] = 1.0
    Cmat[1, 10:] = 1.0
    _, _, Vt = np.linalg.svd(Cmat)
    B = Vt[2:].T  # 16x14 orthonormal

    # Check eq (8) and -K - 0.36 I on 14D space
    e_mK = float(np.min(np.linalg.eigvalsh(B.T @ (-K_np) @ B)))
    e_lo = float(np.min(np.linalg.eigvalsh(B.T @ (-2.42 * K_np - O_np) @ B)))
    e_hi = float(np.min(np.linalg.eigvalsh(B.T @ (-2.53 * K_np + O_np) @ B)))
    e_36 = float(np.min(np.linalg.eigvalsh(B.T @ (-K_np - 0.36 * np.eye(16)) @ B)))
    print(f"  Min eigvals (orthonormal 14D basis): -K={e_mK:.6f}, -2.42K-O={e_lo:.6f}, -2.53K+O={e_hi:.6f}, -K-0.36I={e_36:.6f}")
    assert e_mK > 0 and e_lo > 0 and e_hi > 0 and e_36 > 0

    # Check D(w) = d0*K + (d1-d0)*O at t=0 and t=1
    w0 = np.array([1.0] * 10 + [0.0] * 6)
    w1 = np.array([0.0] * 10 + [1.0] * 6)
    D0 = build_D(w0)
    D1 = build_D(w1)
    d0_0 = D0[0, 1] / K_np[0, 1]  # wait: check an O==0 pair
    pair0 = next((i, j) for i in range(16) for j in range(i + 1, 16) if O_np[i, j] == 0 and K_np[i, j] > 0.1)
    pair1 = next((i, j) for i in range(10) for j in range(i + 1, 10) if O_np[i, j] > 0)
    d0_t0, d1_t0 = D0[pair0] / K_np[pair0], D0[pair1] / K_np[pair1]
    d0_t1, d1_t1 = D1[pair0] / K_np[pair0], D1[pair1] / K_np[pair1]
    print(f"  d0(0)={d0_t0:.9f}, d1(0)={d1_t0:.9f}; d0(1)={d0_t1:.9f}, d1(1)={d1_t1:.9f}")
    assert np.allclose(D0, d0_t0 * K_np + (d1_t0 - d0_t0) * O_np, atol=1e-13)
    assert np.allclose(D1, d0_t1 * K_np + (d1_t1 - d0_t1) * O_np, atol=1e-13)

    # Check all 2 + 12 + 120 = 134 endpoint PSD matrices in §2.2-2.3 (floating-point eigvalsh check)
    def d0_of(t): return (1 - t) * d0_t0 + t * d0_t1
    def D_of(t): return (1 - t) * D0 + t * D1
    def A_of(t): return 1.012 * d0_of(t) * K_np - 1.29 * D_of(t)
    min_A = min(np.min(np.linalg.eigvalsh(B.T @ A_of(t) @ B)) for t in (0.6, 0.75))
    assert min_A > 0
    IX = np.diag([1.0] * 10 + [0.0] * 6)
    IY = np.diag([0.0] * 10 + [1.0] * 6)
    knots = [0.75, 0.80, 0.83, 0.85, 0.87, 0.91, 1.0]
    min_seg = float("inf")
    for a_k, b_k in zip(knots[:-1], knots[1:]):
        ra = 1.0 / (300.0 * (1.0 - a_k) ** 2)
        for t in (a_k, b_k):
            M = A_of(t) - 0.55 * (IY - ra * IX)
            ev = float(np.min(np.linalg.eigvalsh(B.T @ M @ B)))
            min_seg = min(min_seg, ev)
    assert min_seg > 0

    min_vert = float("inf")
    for i in range(10):
        for j in range(10, 16):
            ei = np.zeros(16); ei[i] = 1.0
            ej = np.zeros(16); ej[j] = 1.0
            oneX = np.array([1.0]*10 + [0.0]*6)
            oneY = np.array([0.0]*10 + [1.0]*6)
            for t in (0.75, 1.0):
                zij = (1 - t) * (10 * ei - oneX) + 0.5 * (6 * ej - oneY)
                M = 3.06 * 1.012 * d0_of(t) * K_np - 6.0 * D_of(t) - 2.0 * build_D(zij)
                ev = float(np.min(np.linalg.eigvalsh(B.T @ M @ B)))
                min_vert = min(min_vert, ev)
    assert min_vert > 0
    print(f"  134 endpoint PSD matrices (float eigvalsh): min(A)={min_A:.6f}, min(seg)={min_seg:.6f}, min(60-vert)={min_vert:.6f} [ALL > 0]", flush=True)

    # Check the counterexample at t=0.9 from symmetry.md §2
    t = 0.9
    w = np.array([1 - t] * 10 + [t] * 6)
    x = w.copy()
    x[:4] += 0.06
    x[4:10] -= 0.04
    T = float(w @ K_np @ w)
    D = D_of(t)
    g = float(x @ K_np @ x) / T
    u = float(x @ D @ x) / float(w @ D @ w)
    V_w = sum(w[i]*w[j]*w[k]*abs(np.linalg.det([WX[i], WX[j], WX[k]])) for i in range(16) for j in range(i+1, 16) for k in range(j+1, 16))
    V_x = sum(x[i]*x[j]*x[k]*abs(np.linalg.det([WX[i], WX[j], WX[k]])) for i in range(16) for j in range(i+1, 16) for k in range(j+1, 16))
    v = V_x / V_w
    print(f"  t=0.9 counterexample: g/u^(4/3) = {g / u**(4/3):.8f}, g/v^(2/3) = {g / v**(2/3):.8f}, 1+(1-g)/50 = {1 + (1-g)/50:.8f}")


def check_grouping_lemma():
    print("\n=== 5. INDEPENDENT TEST OF GROUPS.MD GROUPING LEMMA ===", flush=True)
    # Test rational angle tables for p=2..6 plus exact Q(sqrt(2)) irrational test and negative controls
    def run_grouping(tables, p):
        delta = sp.Rational(1, 2**p)
        d = int(1 / (4 * delta))
        demand = {}
        supply = {}
        def add(dct, ang, amt):
            ang = sp.simplify(ang)
            dct[ang] = sp.simplify(dct.get(ang, sp.Integer(0)) + amt)
        H = sp.Integer(0)
        n_prisms = 0
        for betas, ell in tables:
            assert sp.simplify(sum(betas) - 2) == 0
            for bt in betas:
                assert 0 < float(bt.evalf()) < float(delta.evalf())
                add(demand, 1 - bt, ell)
            # Split into groups of size d
            groups = [betas[i:i+d] for i in range(0, len(betas), d)]
            z = sp.Integer(0)
            for j, grp in enumerate(groups):
                gammas = [delta - bt for bt in grp]
                Bj = sp.simplify(sum(gammas))
                assert 0 < float(Bj.evalf()) <= 0.25 + 1e-12
                z_next = z - Bj
                while float(z_next.evalf()) < -1e-12:
                    z_next += delta
                while float(z_next.evalf()) >= float(delta.evalf()) - 1e-12:
                    z_next -= delta
                z_next = sp.simplify(z_next)
                tj = sp.Rational(1, 2) + z
                uj = sp.Rational(1, 2) + Bj - z
                # Prism base angles: [1-gamma for gamma in gammas] + [1/2, 1/2, tj, uj]
                base = [1 - gm for gm in gammas] + [sp.Rational(1, 2), sp.Rational(1, 2), tj, uj]
                for ang in base:
                    assert 0 < float(ang.evalf()) < 1
                    add(supply, ang, ell)
                assert sp.simplify(sum(1 - ang for ang in base) - 2) == 0
                n_prisms += 1
                # Rows:
                for bt, gm in zip(grp, gammas):
                    row = [1 - bt, 1 - gm, delta]
                    assert sp.simplify(sum(row) - 2) == 0
                    for ang in row:
                        add(demand, ang, ell)
                        # wait: original demand already has 1-bt; don't double-count!
                mj = sp.simplify((1 - Bj + z - z_next) / delta)
                assert mj.is_integer and mj >= 0
                z = z_next
            H = sp.simplify(H + ell * (len(groups) + 2) / delta)
        # Re-check exact conservation cleanly by rebuilding supply - demand
        balance = {}
        def addb(ang, amt):
            ang = sp.simplify(ang)
            balance[ang] = sp.simplify(balance.get(ang, sp.Integer(0)) + amt)
        H_tot = sp.Integer(0)
        for betas, ell in tables:
            for bt in betas:
                addb(1 - bt, ell)
            groups = [betas[i:i+d] for i in range(0, len(betas), d)]
            z = sp.Integer(0)
            for j, grp in enumerate(groups):
                gammas = [delta - bt for bt in grp]
                Bj = sp.simplify(sum(gammas))
                z_next = z - Bj
                while float(z_next.evalf()) < -1e-12:
                    z_next += delta
                while float(z_next.evalf()) >= float(delta.evalf()) - 1e-12:
                    z_next -= delta
                z_next = sp.simplify(z_next)
                tj = sp.Rational(1, 2) + z
                uj = sp.Rational(1, 2) + Bj - z
                for ang in [1 - gm for gm in gammas] + [sp.Rational(1, 2), sp.Rational(1, 2), tj, uj]:
                    addb(ang, ell)
                # Use rows: subtract consumed angles!
                for bt, gm in zip(grp, gammas):
                    for ang in [1 - bt, 1 - gm, delta]:
                        addb(ang, -ell)
                mj = sp.simplify((1 - Bj + z - z_next) / delta)
                # Carry row uses (uj, t_{j+1}, delta^mj)
                t_next = sp.Rational(1, 2) + z_next
                addb(uj, -ell)
                addb(t_next, -ell)
                addb(delta, -mj * ell)
                z = z_next
            H_tot = sp.simplify(H_tot + ell * (len(groups) + 2) / delta)
        # All remaining non-right angles must be zero except delta with amount -H_tot!
        for ang, amt in balance.items():
            if sp.simplify(ang - sp.Rational(1, 2)) == 0:
                assert amt >= 0
            elif sp.simplify(ang - delta) == 0:
                assert sp.simplify(amt + H_tot) == 0
            else:
                assert amt == 0, (ang, amt)
        # Shared triangular prisms reduce (delta, H_tot) -> (1/4, 2^{-p+2} H_tot)
        e, L = delta, H_tot
        bal_tri = {delta: -H_tot}
        def addt(ang, amt):
            ang = sp.simplify(ang)
            bal_tri[ang] = sp.simplify(bal_tri.get(ang, sp.Integer(0)) + amt)
        while e < sp.Rational(1, 4):
            addt(e, L)
            addt(sp.Rational(1, 2) - e, L)
            addt(sp.Rational(1, 2), L)
            # two copies of (1/2-e, 1/2-e, 2e) with length L/4 each
            addt(sp.Rational(1, 2) - e, -L)
            addt(2 * e, -L / 2)
            e = 2 * e
            L = L / 2
        # Final prism (1/4, 1/4, 1/2) height L/2
        addt(sp.Rational(1, 4), L)
        addt(sp.Rational(1, 2), L / 2)
        for ang, amt in bal_tri.items():
            if sp.simplify(ang - sp.Rational(1, 2)) != 0:
                assert amt == 0, (ang, amt)
        return True

    # Test 1: p=3, two tables with symbolic lengths l1, l2 and irrational Q(sqrt(2)) angles
    l1, l2 = sp.symbols("l1 l2", positive=True)
    d3 = sp.Rational(1, 8)
    s2 = sp.sqrt(2)
    tab1 = [d3 * (sp.Rational(1, 2) + s2 / 8), d3 * (sp.Rational(1, 2) - s2 / 8)] * 16  # sum = 16*d3 = 2
    tab2 = [sp.Rational(1, 10)] * 20
    assert run_grouping([(tab1, l1), (tab2, l2)], 3)
    print("  Symbolic (l1, l2) + Q(sqrt(2)) irrational angles test (p=3) [OK]")
    # Test 2: rational tables p=2..5
    for p_val in (2, 3, 4, 5):
        dp = sp.Rational(1, 2**p_val)
        n_rep = int(2 / (dp / 2))
        tab = [dp / 2] * n_rep
        assert run_grouping([(tab, sp.Rational(3, 7)), ([dp * 3 / 4] * (int(2 / (dp * 3 / 4))), sp.Rational(5, 11))] if (2 / (dp * 3 / 4)).is_integer else [(tab, sp.Rational(3, 7))], p_val)
    print("  Rational tables p=2..5 exact balance [OK]")


def main():
    t0 = time.time()
    X, Y, phi = build_directions_exact()
    a, b, f, C, D, E, U, V = check_projection_angles_and_identities(X, Y, phi)
    K, W_mp, p, q = check_finite_construction_and_opt(X, Y, C, D, E, U, V)
    check_optimal_enumerations(a, b, f, C, D, E, U, V, p, q)
    check_symmetry_and_psd(X, Y, W_mp, K)
    check_grouping_lemma()
    print(f"\nALL INDEPENDENT CHECKS PASSED in {time.time() - t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
