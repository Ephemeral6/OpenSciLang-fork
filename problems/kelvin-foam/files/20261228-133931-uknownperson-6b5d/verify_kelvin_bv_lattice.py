#!/usr/bin/env python3
"""Independent verification of finite, combinatorial, algebraic, and interval-arithmetic
claims in OpenSciLang record kelvin-foam/kelvin-bv-lattice.

Does NOT import or run any author scripts. Uses Python stdlib only (single-threaded).
"""
from __future__ import annotations

import collections
from fractions import Fraction
import itertools
import json
import math
from pathlib import Path
import sys

# --- Exact integer-sqrt interval helpers (step 1e-12) ---
SCALE = 10**12


def sqrt_lo(q: Fraction) -> Fraction:
    assert q >= 0
    num = q.numerator * SCALE * SCALE
    den = q.denominator
    val = num // den
    return Fraction(math.isqrt(val), SCALE)


def sqrt_hi(q: Fraction) -> Fraction:
    assert q >= 0
    num = q.numerator * SCALE * SCALE
    den = q.denominator
    val = (num + den - 1) // den
    r = math.isqrt(val)
    if r * r < val:
        r += 1
    return Fraction(r, SCALE)


def iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def iv_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def iv_mul(a, b):
    ps = [a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]]
    return (min(ps), max(ps))


def iv_div(a, b):
    assert b[0] > 0 or b[1] < 0
    inv = (Fraction(1, 1) / b[1], Fraction(1, 1) / b[0])
    return iv_mul(a, inv)


# --- 1. Fundamental sites & lifted contact graph (quarter-units, cell period 8) ---
SITES = [
    (0, 0, 0),  # 0
    (4, 4, 4),  # 1
    (2, 0, 4),  # 2
    (6, 0, 4),  # 3
    (4, 2, 0),  # 4
    (4, 6, 0),  # 5
    (0, 4, 2),  # 6
    (0, 4, 6),  # 7
]


def sqdist(p, q):
    return sum((a - b) ** 2 for a, b in zip(p, q))


def canon_group(pts):
    """Canonicalize a finite set of lifted sites (in quarter-units) up to cell shift 8*Z^3."""
    p0 = pts[0]
    shifted = [(p[0] - p0[0], p[1] - p0[1], p[2] - p0[2]) for p in pts]
    # Normalize by choosing the lex-smallest cell shift of each element as anchor
    best = None
    for anchor in pts:
        # shift anchor into fundamental cell
        ax = anchor[0] // 8 * 8
        ay = anchor[1] // 8 * 8
        az = anchor[2] // 8 * 8
        cand = tuple(sorted((p[0] - ax, p[1] - ay, p[2] - az) for p in pts))
        if best is None or cand < best:
            best = cand
    return best


def site_index_and_shift(p):
    """Return (site_id, cell_shift_tuple) for lifted site p in quarter-units."""
    s = (p[0] % 8, p[1] % 8, p[2] % 8)
    idx = SITES.index(s)
    l = ((p[0] - s[0]) // 8, (p[1] - s[1]) // 8, (p[2] - s[2]) // 8)
    return idx, l


def build_lifted_cliques():
    """Find all cliques of size 2, 3, 4, 5 with pairwise sqdist <= 24."""
    adj = {}
    for i, base in enumerate(SITES):
        nbrs = set()
        for dx, dy, dz in itertools.product((-1, 0, 1), repeat=3):
            for j, sj in enumerate(SITES):
                q = (sj[0] + 8 * dx, sj[1] + 8 * dy, sj[2] + 8 * dz)
                if q != base and sqdist(base, q) <= 24:
                    nbrs.add(q)
        adj[base] = nbrs

    cliques = {2: set(), 3: set(), 4: set(), 5: set()}
    for i, base in enumerate(SITES):
        nbrs = sorted(adj[base])
        # Size 2
        for q in nbrs:
            cliques[2].add(canon_group([base, q]))
        # Size 3
        for a_idx in range(len(nbrs)):
            q1 = nbrs[a_idx]
            for b_idx in range(a_idx + 1, len(nbrs)):
                q2 = nbrs[b_idx]
                if sqdist(q1, q2) <= 24:
                    cliques[3].add(canon_group([base, q1, q2]))
                    # Size 4
                    for c_idx in range(b_idx + 1, len(nbrs)):
                        q3 = nbrs[c_idx]
                        if sqdist(q1, q3) <= 24 and sqdist(q2, q3) <= 24:
                            cliques[4].add(canon_group([base, q1, q2, q3]))
                            # Size 5
                            for d_idx in range(c_idx + 1, len(nbrs)):
                                q4 = nbrs[d_idx]
                                if (
                                    sqdist(q1, q4) <= 24
                                    and sqdist(q2, q4) <= 24
                                    and sqdist(q3, q4) <= 24
                                ):
                                    cliques[5].add(canon_group([base, q1, q2, q3, q4]))
    return cliques


def verify_five_cycles():
    """Verify F1=(000,204) and F2=(204,042) common-neighbor 5-cycles."""
    cases = [
        ("F1", (0, 0, 0), (2, 0, 4), [(0, 4, 2), (4, 2, 0), (4, -2, 0), (0, -4, 2), (-2, 0, 4)]),
        ("F2", (2, 0, 4), (0, 4, 2), [(-2, 0, 4), (0, 0, 0), (4, 2, 0), (4, 4, 4), (0, 4, 6)]),
    ]
    for name, p, q, expected in cases:
        common = []
        for dx, dy, dz in itertools.product((-1, 0, 1), repeat=3):
            for s in SITES:
                r = (s[0] + 8 * dx, s[1] + 8 * dy, s[2] + 8 * dz)
                if r != p and r != q and sqdist(r, p) <= 24 and sqdist(r, q) <= 24:
                    common.append(r)
        assert set(common) == set(expected), f"{name} mismatch: {common}"
        # Check exact 5-cycle adjacency
        n = len(expected)
        for i in range(n):
            for j in range(i + 1, n):
                is_adj = sqdist(expected[i], expected[j]) <= 24
                want_adj = (j == i + 1) or (i == 0 and j == n - 1)
                assert is_adj == want_adj, f"{name} edge ({i},{j}) wrong"
    return True


def verify_shift_patterns(cliques):
    """Verify each base-index subset appears at most twice, with pure unit-axis shift."""
    shift_counts = {}
    for k in (2, 3, 4):
        by_base = collections.defaultdict(list)
        for grp in cliques[k]:
            pairs = [site_index_and_shift(p) for p in grp]
            base_ids = tuple(sorted(idx for idx, _ in pairs))
            assert len(set(base_ids)) == k, "duplicate base id in clique"
            by_base[base_ids].append(dict(pairs))
        axis_hist = [0, 0, 0]
        for base_ids, objs in by_base.items():
            assert len(objs) in (1, 2), f"unexpected mult {len(objs)}"
            if len(objs) == 2:
                o1, o2 = objs
                i0 = base_ids[0]
                diffs = set()
                for i in base_ids:
                    v = tuple((o1[i][d] - o1[i0][d]) - (o2[i][d] - o2[i0][d]) for d in range(3))
                    if v != (0, 0, 0):
                        # normalize sign
                        for c in v:
                            if c != 0:
                                if c < 0:
                                    v = tuple(-x for x in v)
                                break
                        diffs.add(v)
                assert len(diffs) == 1, f"multiple diff vectors: {diffs}"
                dv = next(iter(diffs))
                assert dv in {(1, 0, 0), (0, 1, 0), (0, 0, 1)}, f"non-axis diff: {dv}"
                axis_hist[dv.index(1)] += 1
        shift_counts[k] = tuple(axis_hist)

    # Extra-label repeats along arms (size-3 cliques extended by two size-4 cliques)
    arms_by_key = collections.defaultdict(list)
    for quad in cliques[4]:
        for omit in range(4):
            tri = [quad[t] for t in range(4) if t != omit]
            ext = quad[omit]
            # canonicalize tri and apply same translation to ext
            t0 = tri[0]
            best = None
            for idx_a, anchor in enumerate(tri):
                ax, ay, az = anchor[0] // 8 * 8, anchor[1] // 8 * 8, anchor[2] // 8 * 8
                t_norm = tuple(sorted((p[0] - ax, p[1] - ay, p[2] - az) for p in tri))
                e_norm = (ext[0] - ax, ext[1] - ay, ext[2] - az)
                if best is None or t_norm < best[0]:
                    best = (t_norm, e_norm)
            arms_by_key[best[0]].append(best[1])
    assert len(arms_by_key) == 92
    extra_hist = [0, 0, 0]
    for tri, exts in arms_by_key.items():
        assert len(exts) == 2
        i1, l1 = site_index_and_shift(exts[0])
        i2, l2 = site_index_and_shift(exts[1])
        if i1 == i2:
            dv = tuple(l1[d] - l2[d] for d in range(3))
            for c in dv:
                if c != 0:
                    if c < 0:
                        dv = tuple(-x for x in dv)
                    break
            assert dv in {(1, 0, 0), (0, 1, 0), (0, 0, 1)}
            extra_hist[dv.index(1)] += 1
    return shift_counts, tuple(extra_hist)


# --- 2. HNF sublattices, quotient contacts, exact Green's diagonal g ---
def hnf_sublattices(max_n=8):
    res = []
    for n in range(1, max_n + 1):
        for a in range(1, n + 1):
            if n % a != 0:
                continue
            rem = n // a
            for d in range(1, rem + 1):
                if rem % d != 0:
                    continue
                f = rem // d
                for b in range(d):
                    for c in range(f):
                        for e in range(f):
                            res.append((a, b, c, d, e, f))
    return res


def in_sublattice(v, hnf):
    a, b, c, d, e, f = hnf
    x, y, z = v
    # Row Hermite basis: r0=(a,b,c), r1=(0,d,e), r2=(0,0,f)
    if x % a != 0:
        return False
    q0 = x // a
    y1 = y - q0 * b
    z1 = z - q0 * c
    if y1 % d != 0:
        return False
    q1 = y1 // d
    z2 = z1 - q1 * e
    return z2 % f == 0


def cell_rep(v, hnf):
    """Canonical coset representative in Z^3 / L using row HNF."""
    a, b, c, d, e, f = hnf
    x, y, z = v
    q0 = x // a
    x -= q0 * a
    y -= q0 * b
    z -= q0 * c
    q1 = y // d
    y -= q1 * d
    z -= q1 * e
    q2 = z // f
    z -= q2 * f
    return (x, y, z)


def quotient_stats(hnf, cliques, drop_shifts=False):
    a, b, c, d, e, f = hnf
    N = a * d * f
    cells = list(itertools.product(range(a), range(d), range(f)))
    assert len(cells) == N

    def label_of(site_pt, cell_shift):
        sid, l = site_index_and_shift(site_pt)
        if drop_shifts:
            return (sid, cell_shift)
        tot = (cell_shift[0] + l[0], cell_shift[1] + l[1], cell_shift[2] + l[2])
        return (sid, cell_rep(tot, hnf))

    mults = {}
    for k in (2, 3, 4):
        seen = collections.Counter()
        for grp in cliques[k]:
            for cs in cells:
                lab = frozenset(label_of(p, cs) for p in grp)
                seen[lab] += 1
        mults[k] = seen
    return N, mults


def solve_linear_fraction(mat, rhs):
    n = len(rhs)
    A = [row[:] + [rhs[i]] for i, row in enumerate(mat)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if A[r][col] != 0:
                piv = r
                break
        assert piv is not None
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        for j in range(col, n + 1):
            A[col][j] /= pv
        for r in range(n):
            if r != col and A[r][col] != 0:
                fac = A[r][col]
                for j in range(col, n + 1):
                    A[r][j] -= fac * A[col][j]
    return [A[i][n] for i in range(n)]


def green_g_exact(hnf):
    a, b, c, d, e, f = hnf
    N = a * d * f
    if N == 1:
        return Fraction(0)
    cells = list(itertools.product(range(a), range(d), range(f)))
    idx = {cs: i for i, cs in enumerate(cells)}
    # Matrix M = N * L + J, where L is 3D torus graph Laplacian (parallel edges counted)
    M = [[Fraction(1) for _ in range(N)] for _ in range(N)]
    for i, cs in enumerate(cells):
        for ax in range(3):
            for sgn in (-1, 1):
                nb = list(cs)
                nb[ax] += sgn
                j = idx[cell_rep(tuple(nb), hnf)]
                M[i][i] += N
                M[i][j] -= N
    rhs = [Fraction(N - 1 if i == 0 else -1) for i in range(N)]
    u = solve_linear_fraction(M, rhs)
    assert sum(u) == 0
    return u[0]


def box_g_spectral(m1, m2, m3):
    N = m1 * m2 * m3
    total = 0.0
    for k1, k2, k3 in itertools.product(range(m1), range(m2), range(m3)):
        if (k1, k2, k3) == (0, 0, 0):
            continue
        lam = 4.0 * (
            math.sin(math.pi * k1 / m1) ** 2
            + math.sin(math.pi * k2 / m2) ** 2
            + math.sin(math.pi * k3 / m3) ** 2
        )
        total += 1.0 / lam
    return total / N


# --- 3. Det checks: 8-site volume matrix & lift cycles ---
def det_fraction(mat):
    n = len(mat)
    A = [[Fraction(x) for x in row] for row in mat]
    sign = Fraction(1)
    for col in range(n):
        piv = None
        for r in range(col, n):
            if A[r][col] != 0:
                piv = r
                break
        if piv is None:
            return Fraction(0)
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            sign = -sign
        pv = A[col][col]
        sign *= pv
        for r in range(col + 1, n):
            if A[r][col] != 0:
                fac = A[r][col] / pv
                for j in range(col, n):
                    A[r][j] -= fac * A[col][j]
    return sign


def verify_volume_and_lift_dets(cliques):
    # Build fundamental-cell adjacency with lattice shifts
    edges = []
    for pair in cliques[2]:
        i0, l0 = site_index_and_shift(pair[0])
        i1, l1 = site_index_and_shift(pair[1])
        shift = (l1[0] - l0[0], l1[1] - l0[1], l1[2] - l0[2])
        edges.append((i0, i1, shift))
    # BFS spanning tree from 0
    parent = {0: None}
    depth_shift = {0: (0, 0, 0)}
    tree_edges = []
    q = collections.deque([0])
    while q:
        u = q.popleft()
        for a, b, s in edges:
            if a == u and b not in parent:
                parent[b] = u
                depth_shift[b] = tuple(depth_shift[u][k] + s[k] for k in range(3))
                tree_edges.append((a, b))
                q.append(b)
            elif b == u and a not in parent:
                parent[a] = u
                depth_shift[a] = tuple(depth_shift[u][k] - s[k] for k in range(3))
                tree_edges.append((b, a))
                q.append(a)
    assert len(tree_edges) == 7
    # Build 8x8 matrix: 7 tree incidence columns + all-ones column
    M = [[0] * 8 for _ in range(8)]
    for col, (u, v) in enumerate(tree_edges):
        M[u][col] = -1
        M[v][col] = 1
    for r in range(8):
        M[r][7] = 1
    vol_det = abs(det_fraction(M))
    assert vol_det == 8, f"expected 8, got {vol_det}"

    # Verify fundamental cycles generate Z^3 (rank 3, unimodular basis exists)
    cycles = set()
    for a, b, s in edges:
        cyc = tuple(depth_shift[a][k] + s[k] - depth_shift[b][k] for k in range(3))
        if cyc != (0, 0, 0):
            cycles.add(cyc)
    # Check specific basis from counts.md
    want = ((-1, -1, 0), (-1, 0, -1), (-1, 0, 0))
    for w in want:
        assert w in cycles or tuple(-x for x in w) in cycles, f"cycle {w} not found"
    lift_det = det_fraction([list(w) for w in want])
    assert lift_det == -1
    return int(vol_det), int(lift_det)


# --- 4. Direction bounds M_perp & zero-strain strip limit (tube.md §8) ---
def verify_direction_bounds(cliques):
    A1 = (Fraction("0.438011"), Fraction("0.438015"))
    A2 = (Fraction("0.305227"), Fraction("0.305231"))
    A3 = (Fraction("0.552589"), Fraction("0.552594"))
    Z = (Fraction("7.05111"), Fraction("7.05113"))
    eta_o = (Fraction("0.331853"), Fraction("0.586838"))

    # l1 = sqrt(5)/2, l2 = sqrt(3/2)
    l1 = (sqrt_lo(Fraction(5, 4)), sqrt_hi(Fraction(5, 4)))
    l2 = (sqrt_lo(Fraction(3, 2)), sqrt_hi(Fraction(3, 2)))
    lhs = iv_sub(iv_add(iv_mul((Fraction(24), Fraction(24)), iv_add(iv_mul(l1, A1), iv_mul(l2, A2))), iv_mul((Fraction(6), Fraction(6)), A3)), (Fraction(24), Fraction(24)))
    assert lhs[1] < Fraction("0.040663"), f"normal budget too large: {float(lhs[1])}"
    e_star = lhs[1] / (Fraction(12) * l1[0])

    # Build incident face vectors per site (in quarter units)
    site_faces = {i: [] for i in range(8)}
    for pair in cliques[2]:
        i0, l0 = site_index_and_shift(pair[0])
        i1, l1s = site_index_and_shift(pair[1])
        w = (pair[1][0] - pair[0][0], pair[1][1] - pair[0][1], pair[1][2] - pair[0][2])
        d2 = sum(c * c for c in w)
        ftype = {20: 1, 24: 2, 16: 3}[d2]
        site_faces[i0].append((ftype, w))
        site_faces[i1].append((ftype, (-w[0], -w[1], -w[2])))
    assert all(len(site_faces[i]) in (12, 14) for i in range(8))

    # Brute-force sign enumeration for Z12 (site 0) and Z14 (sites 2, 4, 6)
    def site_model_max(sid):
        vecs = []
        for ftype, w in site_faces[sid]:
            a_hi = {1: A1[1], 2: A2[1], 3: A3[1]}[ftype]
            norm_lo = sqrt_lo(Fraction(sum(c * c for c in w), 4))
            coeff = a_hi / norm_lo
            # transverse projection (w1, w2)/2
            vecs.append((coeff * Fraction(w[1], 2), coeff * Fraction(w[2], 2)))
        # Deduplicate opposite pairs via absolute-value half-plane or full sign sum
        # Use unique set of running sums to keep tiny & exact
        sums = {(Fraction(0), Fraction(0))}
        for vx, vy in vecs:
            nxt = set()
            for sx, sy in sums:
                nxt.add((sx + vx, sy + vy))
                nxt.add((sx - vx, sy - vy))
            # prune dominated? Actually check size first
            sums = nxt
        best_sq = max(sx * sx + sy * sy for sx, sy in sums)
        # factor 1/2 from definition of h_b
        return sqrt_hi(best_sq / 4)

    # Exact closed-form formulas from tube.md §8.2
    P = A1[1] / sqrt_lo(Fraction(5))
    Q = A2[1] / sqrt_lo(Fraction(6))
    R = A3[1]
    z12_cf = 2 * P * sqrt_hi(Fraction(13))
    z14_a_cf = 2 * sqrt_hi(Fraction(2)) * (P + 2 * Q)  # site 2 (204)
    z14_b_cf = 2 * P + 4 * Q + R                      # site 4 (420)

    # Verify via exact sign enumeration on Z12 (0) and Z14 (2, 4) — only 2^12=4096 / 2^14=16384 states!
    # Wait: optimize by merging identical transverse vectors (parallel edges) so sums stay tiny
    def site_model_max_fast(sid):
        grouped = collections.defaultdict(Fraction)
        for ftype, w in site_faces[sid]:
            a_hi = {1: A1[1], 2: A2[1], 3: A3[1]}[ftype]
            norm_lo = sqrt_lo(Fraction(sum(c * c for c in w), 4))
            # transverse part (w1, w2)/2, normalize sign so first nonzero > 0
            tx, ty = w[1], w[2]
            if tx == 0 and ty == 0:
                continue
            if tx < 0 or (tx == 0 and ty < 0):
                tx, ty = -tx, -ty
            grouped[(tx, ty)] += a_hi / (2 * norm_lo)
        vecs = [(wt * tx, wt * ty) for (tx, ty), wt in grouped.items()]
        # Maximize |sum sigma_k v_k| by checking all sign vectors
        best_sq = Fraction(0)
        for signs in itertools.product((-1, 1), repeat=len(vecs)):
            sx = sum(s * v[0] for s, v in zip(signs, vecs))
            sy = sum(s * v[1] for s, v in zip(signs, vecs))
            cand = sx * sx + sy * sy
            if cand > best_sq:
                best_sq = cand
        return sqrt_hi(best_sq / 4)

    m_z12 = site_model_max_fast(0)
    m_z14_2 = site_model_max_fast(2)
    m_z14_4 = site_model_max_fast(4)
    m_z14_6 = site_model_max_fast(6)
    m_z14 = max(m_z14_2, m_z14_4, m_z14_6)

    # True normal deviation upper bound
    m_hi = max(
        m_z12 + sqrt_hi(12 * A1[1] * e_star),
        m_z14 + sqrt_hi((4 * A1[1] + 8 * A2[1]) * e_star),
    )
    # True normal deviation lower bound (site 0, u=(0,3,2)/sqrt(13))
    m_lo = (
        2 * sqrt_lo(Fraction(13, 5)) * (A1[0] - e_star / 2)
        - 2 * sqrt_hi(A1[1] * e_star / 65)
    )
    # Limit 2 * Z_* * eta_o / M_perp^2
    lim_lo = 2 * Z[0] * eta_o[0] / (m_hi * m_hi)
    lim_hi = 2 * Z[1] * eta_o[1] / (m_lo * m_lo)
    assert m_lo > Fraction("1.3986") and m_hi < Fraction("1.5556")
    assert lim_lo > Fraction("1.9339") and lim_hi < Fraction("4.2308")
    return {
        "e_budget_hi": float(lhs[1]),
        "z12_hi": float(m_z12),
        "z14_2_hi": float(m_z14_2),
        "z14_4_hi": float(m_z14_4),
        "z14_6_hi": float(m_z14_6),
        "z12_cf": float(z12_cf),
        "z14_a_cf": float(z14_a_cf),
        "z14_b_cf": float(z14_b_cf),
        "M_lo": float(m_lo),
        "M_hi": float(m_hi),
        "lim_lo": float(lim_lo),
        "lim_hi": float(lim_hi),
    }


# --- 5. Transport diameter & 1D strip unit transfer cost ---
def verify_transport(hnfs):
    max_diam = 0
    for hnf in hnfs:
        a, b, c, d, e, f = hnf
        N = a * d * f
        cells = list(itertools.product(range(a), range(d), range(f)))
        adj = collections.defaultdict(set)
        for cs in cells:
            for i, base in enumerate(SITES):
                u = (i, cs)
                for dx, dy, dz in itertools.product((-1, 0, 1), repeat=3):
                    for j, sj in enumerate(SITES):
                        q = (sj[0] + 8 * dx, sj[1] + 8 * dy, sj[2] + 8 * dz)
                        if q != base and sqdist(base, q) <= 24:
                            v = (j, cell_rep((cs[0] + dx, cs[1] + dy, cs[2] + dz), hnf))
                            adj[u].add(v)
        for s in range(8):
            start = (s, (0, 0, 0))
            dist = {start: 0}
            dq = collections.deque([start])
            while dq:
                u = dq.popleft()
                du = dist[u]
                for v in adj[u]:
                    if v not in dist:
                        dist[v] = du + 1
                        dq.append(v)
            assert len(dist) == 8 * N
            md = max(dist.values())
            if md > max_diam:
                max_diam = md
    # Check 1D strip unit transfer shortest path cost = 2 * floor(m/2)
    strip_costs = {}
    for m in (1, 2, 3, 8, 63, 64):
        # Shortest path between (0, (0,0,0)) and (0, (m//2,0,0)) in strip (m,1,1)
        hnf = (m, 0, 0, 1, 0, 1)
        target = (0, (m // 2, 0, 0))
        start = (0, (0, 0, 0))
        dist = {start: 0}
        dq = collections.deque([start])
        while dq and target not in dist:
            u = dq.popleft()
            i, cs = u
            base = SITES[i]
            for dx, dy, dz in itertools.product((-1, 0, 1), repeat=3):
                for j, sj in enumerate(SITES):
                    q = (sj[0] + 8 * dx, sj[1] + 8 * dy, sj[2] + 8 * dz)
                    if q != base and sqdist(base, q) <= 24:
                        v = (j, cell_rep((cs[0] + dx, cs[1] + dy, cs[2] + dz), hnf))
                        if v not in dist:
                            dist[v] = dist[u] + 1
                            dq.append(v)
        assert dist[target] == 2 * (m // 2)
        strip_costs[m] = dist[target]
    return max_diam, strip_costs


# --- 6. 1D profile inequalities (profiles.md eqs. (68)-(72b)) ---
def verify_1d_profiles():
    # Two-point asymmetric triangle wave a_p (out in p, back in 1-p)
    ps = [Fraction(j, m) for m in range(2, 65) for j in range(1, m // 2 + 1)]
    ps += [(Fraction(1) - Fraction(1, 10**k)) / 2 for k in range(1, 11)]
    for p in ps:
        w = 1 - 2 * p
        E = Fraction(4) / (p * (1 - p))
        delta = 1 - Fraction(16) / E
        assert delta == w * w
        # Piecewise exact comparison with midpoint-aligned b_mid(s) = q(s + w/4)
        # a_p(0) = -1, a_p(p) = +1, a_p(1) = -1
        # b_mid has breakpoint at 1/2 - w/4 = (p + 1/2)/2? Wait:
        # q(u) goes -1 at u=0 to +1 at u=1/2 to -1 at u=1
        # Shift by +w/4 = 1/4 - p/2: u = s + 1/4 - p/2
        # u=0 => s = p/2 - 1/4 (mod 1 = 3/4 + p/2)
        # u=1/2 => s = 1/4 + p/2 = (p + 1/2)/2
        def eval_a(s):
            s = s % 1
            if s <= p:
                return -1 + 2 * s / p
            return 1 - 2 * (s - p) / (1 - p)

        def eval_b(s, s0):
            u = (s - s0) % 1
            if u <= Fraction(1, 2):
                return -1 + 4 * u
            return 3 - 4 * u

        def da(s):
            return Fraction(2) / p if s < p else Fraction(-2) / (1 - p)

        def db(s, s0):
            u = (s - s0) % 1
            return Fraction(4) if u < Fraction(1, 2) else Fraction(-4)

        # Midpoint alignment: s0 = p/2 - 1/4
        s0_mid = (p / 2 - Fraction(1, 4)) % 1
        knots = sorted({Fraction(0), Fraction(1), p, s0_mid, (s0_mid + Fraction(1, 2)) % 1})
        linf_mid = max(abs(eval_a(k) - eval_b(k, s0_mid)) for k in knots)
        l2_sq_mid = sum(
            (knots[i + 1] - knots[i]) * (da((knots[i] + knots[i + 1]) / 2) - db((knots[i] + knots[i + 1]) / 2, s0_mid)) ** 2
            for i in range(len(knots) - 1)
        )
        assert linf_mid == w
        assert l2_sq_mid / E == 2 * w - w * w

        # Start alignment: s0 = 0
        knots0 = sorted({Fraction(0), Fraction(1), p, Fraction(1, 2)})
        linf_0 = max(abs(eval_a(k) - eval_b(k, Fraction(0))) for k in knots0)
        l2_sq_0 = sum(
            (knots0[i + 1] - knots0[i]) * (da((knots0[i] + knots0[i + 1]) / 2) - db((knots0[i] + knots0[i + 1]) / 2, Fraction(0))) ** 2
            for i in range(len(knots0) - 1)
        )
        assert linf_0 == 2 * w
        assert l2_sq_0 / E == 2 * w - w * w

    # Three-point polygon from profiles.md §5
    pts = [(Fraction(1), Fraction(0)), (Fraction(-3, 5), Fraction(4, 5)), (Fraction(-3, 5), Fraction(-4, 5))]
    wts = [Fraction(3, 8), Fraction(5, 16), Fraction(5, 16)]
    assert sum(wts) == 1
    assert sum(w * p[0] for w, p in zip(wts, pts)) == 0
    assert sum(w * p[1] for w, p in zip(wts, pts)) == 0
    D = sum(wts[i] * wts[j] * abs(pts[i][0] * pts[j][0] + pts[i][1] * pts[j][1]) for i in range(3) for j in range(3))
    cnt3 = 0
    for i in range(1, 24):
        for j in range(i + 1, 24):
            ts = [Fraction(0), Fraction(i, 24), Fraction(j, 24)]
            # piecewise linear closed curve through pts at ts
            E = Fraction(0)
            for k in range(3):
                dt = (ts[(k + 1) % 3] - ts[k]) % 1
                dx = pts[(k + 1) % 3][0] - pts[k][0]
                dy = pts[(k + 1) % 3][1] - pts[k][1]
                E += (dx * dx + dy * dy) / dt
            assert 1 <= E * D / 16 <= E / 16
            cnt3 += 1

    # Discrete scalar tube min_d m*E_d/8 = m^2 / (2 * floor(m^2/4))
    for m in range(2, 65):
        best = min(Fraction(m * m, 2 * d * (m - d)) for d in range(1, m))
        assert best == Fraction(m * m, 2 * (m * m // 4))

    return len(ps), cnt3


# --- 7. Verify claim.json directly against quotient dicts ---
def verify_claim_json(cliques, claim_path: Path):
    data = json.loads(claim_path.read_text(encoding="utf-8"))
    expr = data["method"]["expression"]
    dom = data["method"]["domain"]
    counts = collections.Counter()
    for case in data["cases"]:
        inp = case["inputs"]
        counts[case["kind"]] += 1
        in_dom = bool(eval(dom, {"__builtins__": {}}, dict(inp)))
        if case["kind"] == "invalid":
            assert not in_dom, f"{case['name']} should be invalid"
            continue
        assert in_dom, f"{case['name']} should be in domain"
        hnf = (inp["a"], inp["b"], inp["c"], inp["d"], inp["e"], inp["f"])
        N, mults = quotient_stats(hnf, cliques)
        actual_pairs = len(mults[2])
        got = bool(eval(expr, {"__builtins__": {}, "max": max}, dict(inp)))
        assert got == (actual_pairs >= inp["k"]) == case["expected"], f"case {case['name']} mismatch"
    # Verify mutations fail at least one positive/negative case
    mut_caught = 0
    for mut in data["mutations"]:
        mexpr = mut["expression"]
        caught = False
        for case in data["cases"]:
            if case["kind"] == "invalid":
                continue
            got = bool(eval(mexpr, {"__builtins__": {}, "max": max}, dict(case["inputs"])))
            if got != case["expected"]:
                caught = True
                break
        assert caught, f"mutation not caught: {mut['name']}"
        mut_caught += 1
    return dict(counts), mut_caught


def main():
    cliques = build_lifted_cliques()
    clique_sizes = tuple(len(cliques[k]) for k in (2, 3, 4, 5))
    assert clique_sizes == (54, 92, 46, 0), clique_sizes
    verify_five_cycles()
    shift_counts, extra_hist = verify_shift_patterns(cliques)
    assert shift_counts == {2: (9, 9, 9), 3: (14, 14, 14), 4: (5, 5, 5)}
    assert extra_hist == (4, 4, 4)
    vol_det, lift_det = verify_volume_and_lift_dets(cliques)

    hnfs = hnf_sublattices(8)
    assert len(hnfs) == 390
    total_cells = 0
    drop_rejected = 0
    g_by_n = collections.defaultdict(list)
    for hnf in hnfs:
        N, mults = quotient_stats(hnf, cliques)
        total_cells += N
        s = int(in_sublattice((1, 0, 0), hnf)) + int(in_sublattice((0, 1, 0), hnf)) + int(in_sublattice((0, 0, 1), hnf))
        assert len(mults[2]) == N * (54 - 9 * s)
        assert len(mults[3]) == N * (92 - 14 * s)
        assert len(mults[4]) == N * (46 - 5 * s)
        assert all(v <= 2 for k in (2, 3, 4) for v in mults[k].values())
        g = green_g_exact(hnf)
        g_by_n[N].append(g)
        if N > 1:
            _, mults_drop = quotient_stats(hnf, cliques, drop_shifts=True)
            if len(mults_drop[2]) != len(mults[2]) or len(mults_drop[3]) != len(mults[3]) or len(mults_drop[4]) != len(mults[4]):
                drop_rejected += 1
    assert total_cells == 2534
    assert drop_rejected == 389

    # Check (m,1,1) closed-form g = (m^2-1)/(12m) against spectral sum
    for m in (1, 2, 3, 4, 5, 8, 17, 32, 64):
        spec = box_g_spectral(m, 1, 1)
        exact = (m * m - 1) / (12 * m)
        assert abs(spec - exact) < 1e-12
    # Check 5 sample boxes
    sample_boxes = {
        (2, 2, 2): Fraction(29, 192),
        (3, 3, 3): Fraction(44, 243),
        (4, 4, 4): Fraction(1517, 7680),
        (6, 6, 1): Fraction(3359, 10080),
        (2, 3, 4): Fraction(128141, 665280),
    }
    for box, want_g in sample_boxes.items():
        assert abs(box_g_spectral(*box) - float(want_g)) < 1e-12

    max_diam, strip_costs = verify_transport(hnfs)
    dir_res = verify_direction_bounds(cliques)
    n2, n3 = verify_1d_profiles()

    claim_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("problems/kelvin-foam/files/kelvin-bv-lattice/claim.json")
    claim_counts, mut_caught = verify_claim_json(cliques, claim_path)

    print(f"CLIQUES (2,3,4,5): {clique_sizes}")
    print(f"SHIFTS pair/triple/star/extra: {shift_counts[2]} / {shift_counts[3]} / {shift_counts[4]} / {extra_hist}")
    print(f"DETS volume={vol_det}, lift_cycles={lift_det}")
    print(f"HNF N=1..8: total={len(hnfs)}, cells={total_cells}, faces/arms/verts=({54*total_cells},{92*total_cells},{46*total_cells}), drop_rejected={drop_rejected}/389")
    for n in range(1, 9):
        print(f"  N={n}: count={len(g_by_n[n])}, g_min={min(g_by_n[n])}, g_max={max(g_by_n[n])}")
    print(f"TRANSPORT max_diam={max_diam}, strip_costs={strip_costs}")
    print(f"BOXES exact_spectral_match={len(sample_boxes)}/5")
    print(f"DIRECTIONS: {dir_res}")
    print(f"PROFILES: 2pt={n2}, 3pt={n3}, discrete_tube=m=2..64 OK")
    print(f"CLAIM: cases={claim_counts}, mutations_caught={mut_caught}/3")
    print("ALL INDEPENDENT CHECKS PASSED")


if __name__ == "__main__":
    main()
