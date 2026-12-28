"""Exact Q(sqrt(3)) chromatic analysis of open regular hexagon tiling gaps.

Pure Python standard library; zero floating-point comparisons in geometry or
graph construction. All radii are represented as exact rational R^2 = p/q.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
import json
import math
import platform
import time


# ---------------------------------------------------------------------------
# 1. Exact Q(sqrt(3)) arithmetic and geometry
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class QSqrt3:
    """Exact element a + b*sqrt(3) with Fraction coefficients."""

    a: Fraction
    b: Fraction = Fraction(0)

    def __post_init__(self) -> None:
        if not isinstance(self.a, Fraction):
            object.__setattr__(self, "a", Fraction(self.a))
        if not isinstance(self.b, Fraction):
            object.__setattr__(self, "b", Fraction(self.b))

    def __add__(self, o: QSqrt3 | int | Fraction) -> QSqrt3:
        if isinstance(o, QSqrt3):
            return QSqrt3(self.a + o.a, self.b + o.b)
        return QSqrt3(self.a + o, self.b)

    def __sub__(self, o: QSqrt3 | int | Fraction) -> QSqrt3:
        if isinstance(o, QSqrt3):
            return QSqrt3(self.a - o.a, self.b - o.b)
        return QSqrt3(self.a - o, self.b)

    def __neg__(self) -> QSqrt3:
        return QSqrt3(-self.a, -self.b)

    def __mul__(self, o: QSqrt3 | int | Fraction) -> QSqrt3:
        if isinstance(o, QSqrt3):
            return QSqrt3(self.a * o.a + 3 * self.b * o.b, self.a * o.b + self.b * o.a)
        return QSqrt3(self.a * o, self.b * o)

    def __truediv__(self, o: QSqrt3 | int | Fraction) -> QSqrt3:
        if isinstance(o, QSqrt3):
            denom = o.a * o.a - 3 * o.b * o.b
            if denom == 0:
                raise ZeroDivisionError
            return self * QSqrt3(o.a / denom, -o.b / denom)
        return QSqrt3(self.a / o, self.b / o)

    def sign(self) -> int:
        a, b = self.a, self.b
        if a == 0 and b == 0:
            return 0
        if b == 0:
            return 1 if a > 0 else -1
        if a == 0:
            return 1 if b > 0 else -1
        sa = 1 if a > 0 else -1
        sb = 1 if b > 0 else -1
        if sa == sb:
            return sa
        diff = a * a - 3 * b * b
        if diff == 0:
            return 0
        return sa if diff > 0 else sb

    def __lt__(self, o: QSqrt3 | int | Fraction) -> bool:
        return (self - o).sign() < 0

    def __le__(self, o: QSqrt3 | int | Fraction) -> bool:
        return (self - o).sign() <= 0

    def __gt__(self, o: QSqrt3 | int | Fraction) -> bool:
        return (self - o).sign() > 0

    def __ge__(self, o: QSqrt3 | int | Fraction) -> bool:
        return (self - o).sign() >= 0


ZERO = QSqrt3(Fraction(0), Fraction(0))
ONE = QSqrt3(Fraction(1), Fraction(0))
HALF = Fraction(1, 2)

# Pointy-top regular hexagon H(0,0) with circumradius R = 1 (clockwise order)
VERTS_0: list[tuple[QSqrt3, QSqrt3]] = [
    (ZERO, ONE),
    (QSqrt3(0, HALF), QSqrt3(HALF, 0)),
    (QSqrt3(0, HALF), QSqrt3(-HALF, 0)),
    (ZERO, -ONE),
    (QSqrt3(0, -HALF), QSqrt3(-HALF, 0)),
    (QSqrt3(0, -HALF), QSqrt3(HALF, 0)),
]


def norm_eis(m: int, n: int) -> int:
    return m * m + m * n + n * n


def dot(u: tuple[QSqrt3, QSqrt3], v: tuple[QSqrt3, QSqrt3]) -> QSqrt3:
    return u[0] * v[0] + u[1] * v[1]


def cross(u: tuple[QSqrt3, QSqrt3], v: tuple[QSqrt3, QSqrt3]) -> QSqrt3:
    return u[0] * v[1] - u[1] * v[0]


def sub(u: tuple[QSqrt3, QSqrt3], v: tuple[QSqrt3, QSqrt3]) -> tuple[QSqrt3, QSqrt3]:
    return (u[0] - v[0], u[1] - v[1])


def add(u: tuple[QSqrt3, QSqrt3], v: tuple[QSqrt3, QSqrt3]) -> tuple[QSqrt3, QSqrt3]:
    return (u[0] + v[0], u[1] + v[1])


def dist2(u: tuple[QSqrt3, QSqrt3], v: tuple[QSqrt3, QSqrt3]) -> QSqrt3:
    d = sub(u, v)
    return dot(d, d)


def hex_center(m: int, n: int) -> tuple[QSqrt3, QSqrt3]:
    return (QSqrt3(0, Fraction(2 * m + n, 2)), QSqrt3(Fraction(3 * n, 2), 0))


def point_seg_dist2(
    p: tuple[QSqrt3, QSqrt3],
    a: tuple[QSqrt3, QSqrt3],
    b: tuple[QSqrt3, QSqrt3],
) -> QSqrt3:
    ab = sub(b, a)
    ap = sub(p, a)
    denom = dot(ab, ab)
    if denom.sign() == 0:
        return dist2(p, a)
    t = dot(ap, ab) / denom
    if t <= ZERO:
        return dist2(p, a)
    if t >= ONE:
        return dist2(p, b)
    proj = (a[0] + t * ab[0], a[1] + t * ab[1])
    return dist2(p, proj)


def hex_pair_dist2_direct(m: int, n: int) -> tuple[Fraction, Fraction]:
    """Direct vertex-vertex and vertex-edge distance in Q(sqrt(3))."""
    c = hex_center(m, n)
    v0 = VERTS_0
    v1 = [add(c, v) for v in VERTS_0]
    dmax: QSqrt3 | None = None
    for p in v0:
        for q in v1:
            d2 = dist2(p, q)
            if dmax is None or d2 > dmax:
                dmax = d2
    dmin: QSqrt3 | None = None
    for p in v0:
        for j in range(6):
            d2 = point_seg_dist2(p, v1[j], v1[(j + 1) % 6])
            if dmin is None or d2 < dmin:
                dmin = d2
    for q in v1:
        for i in range(6):
            d2 = point_seg_dist2(q, v0[i], v0[(i + 1) % 6])
            if dmin is None or d2 < dmin:
                dmin = d2
    assert dmin is not None and dmax is not None
    assert dmin.b == 0 and dmax.b == 0
    return dmin.a, dmax.a


def hex_pair_dist2_minkowski(m: int, n: int) -> tuple[Fraction, Fraction]:
    """Independent exact Minkowski difference c + 2*H(0,0) distance."""
    c = hex_center(m, n)
    poly = [add(c, (v[0] * 2, v[1] * 2)) for v in VERTS_0]
    inside = True
    for i in range(6):
        a = poly[i]
        b = poly[(i + 1) % 6]
        if cross(sub(b, a), (-a[0], -a[1])) > ZERO:
            inside = False
            break
    if inside:
        dmin = ZERO
    else:
        dmin_v: QSqrt3 | None = None
        for i in range(6):
            d2 = point_seg_dist2((ZERO, ZERO), poly[i], poly[(i + 1) % 6])
            if dmin_v is None or d2 < dmin_v:
                dmin_v = d2
        assert dmin_v is not None
        dmin = dmin_v
    dmax_v: QSqrt3 | None = None
    for p in poly:
        d2 = dot(p, p)
        if dmax_v is None or d2 > dmax_v:
            dmax_v = d2
    assert dmax_v is not None
    assert dmin.b == 0 and dmax_v.b == 0
    return dmin.a, dmax_v.a


def compute_exact_tables(max_n_direct: int, max_n_mink: int) -> tuple[dict[tuple[int, int], tuple[Fraction, Fraction]], dict[int, tuple[Fraction, Fraction]]]:
    """Compute vector-keyed table (<= max_n_mink), cross-checking direct vs Minkowski (<= max_n_direct)."""
    lim = int(math.sqrt(max_n_mink * 4 / 3)) + 2
    vtable: dict[tuple[int, int], tuple[Fraction, Fraction]] = {}
    ntable_low: dict[int, tuple[Fraction, Fraction]] = {}
    for m in range(-lim, lim + 1):
        for n in range(-lim, lim + 1):
            N = norm_eis(m, n)
            if N == 0 or N > max_n_mink:
                continue
            d_mink = hex_pair_dist2_minkowski(m, n)
            if N <= max_n_direct:
                d_dir = hex_pair_dist2_direct(m, n)
                assert d_dir == d_mink, f"Cross-check failed at {(m, n)}: {d_dir} vs {d_mink}"
                if N in ntable_low:
                    assert ntable_low[N] == d_dir, f"Split orbit at N={N}: {ntable_low[N]} vs {d_dir}"
                else:
                    ntable_low[N] = d_dir
            vtable[(m, n)] = d_mink
    return vtable, dict(sorted(ntable_low.items()))


def active_norms(ntable: dict[int, tuple[Fraction, Fraction]], r2: Fraction) -> list[int]:
    s = Fraction(1, 1) / r2
    return [N for N, (dmin2, dmax2) in ntable.items() if dmin2 < s < dmax2]


# ---------------------------------------------------------------------------
# 2. Graph helpers & two independent exact k-coloring solvers
# ---------------------------------------------------------------------------

def gen_hex_patch(rings: int) -> list[tuple[int, int]]:
    pts = [
        (m, n)
        for m in range(-rings, rings + 1)
        for n in range(-rings, rings + 1)
        if abs(m + n) <= rings
    ]
    pts.sort(key=lambda p: (norm_eis(p[0], p[1]), p[0], p[1]))
    return pts


def build_adj(pts: list[tuple[int, int]], act: set[int]) -> list[int]:
    n = len(pts)
    adj = [0] * n
    for i in range(n):
        mi, ni = pts[i]
        for j in range(i + 1, n):
            mj, nj = pts[j]
            if norm_eis(mi - mj, ni - nj) in act:
                adj[i] |= 1 << j
                adj[j] |= 1 << i
    return adj


def find_clique_of_size(adj: list[int], target: int) -> list[int] | None:
    n = len(adj)
    found: list[int] | None = None

    def dfs(chosen: list[int], cand: int) -> bool:
        nonlocal found
        if len(chosen) == target:
            found = list(chosen)
            return True
        need = target - len(chosen)
        while cand:
            if cand.bit_count() < need:
                return False
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            cand ^= lsb
            chosen.append(v)
            if dfs(chosen, cand & adj[v]):
                return True
            chosen.pop()
        return False

    dfs([], (1 << n) - 1)
    return found


def find_max_clique(adj: list[int], cap: int = 7) -> list[int]:
    n = len(adj)
    if n == 0:
        return []
    order = sorted(range(n), key=lambda v: -adj[v].bit_count())
    best: list[int] = []
    for start in order[:10]:
        c = [start]
        cand = adj[start]
        while cand:
            best_v, best_d = -1, -1
            tmp = cand
            while tmp:
                lsb = tmp & -tmp
                v = lsb.bit_length() - 1
                tmp ^= lsb
                d = (cand & adj[v]).bit_count()
                if d > best_d:
                    best_d, best_v = d, v
            c.append(best_v)
            cand &= adj[best_v]
        if len(c) > len(best):
            best = c
    for k in range(len(best) + 1, cap + 1):
        clq = find_clique_of_size(adj, k)
        if clq is None:
            break
        best = clq
    return best


def verify_clique_exact(pts: list[tuple[int, int]], r2: Fraction, vtable: dict[tuple[int, int], tuple[Fraction, Fraction]], clique: list[int]) -> bool:
    for i in range(len(clique)):
        for j in range(i + 1, len(clique)):
            a, b = pts[clique[i]], pts[clique[j]]
            dmin2, dmax2 = vtable[(a[0] - b[0], a[1] - b[1])]
            if not (dmin2 * r2 < 1 < dmax2 * r2):
                return False
    return True


def verify_coloring_adj(adj: list[int], colors: list[int], k: int) -> bool:
    n = len(adj)
    if len(colors) != n:
        return False
    for v in range(n):
        c = colors[v]
        if not (0 <= c < k):
            return False
        nb = adj[v]
        while nb:
            lsb = nb & -nb
            u = lsb.bit_length() - 1
            nb ^= lsb
            if colors[u] == c:
                return False
    return True


def verify_coloring_exact_geom(pts: list[tuple[int, int]], r2: Fraction, vtable: dict[tuple[int, int], tuple[Fraction, Fraction]], colors: list[int], k: int) -> bool:
    if len(colors) != len(pts):
        return False
    for c in colors:
        if not (0 <= c < k):
            return False
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            if colors[i] == colors[j]:
                a, b = pts[i], pts[j]
                dmin2, dmax2 = vtable[(a[0] - b[0], a[1] - b[1])]
                if dmin2 * r2 < 1 < dmax2 * r2:
                    return False
    return True


def dsatur_bitmask(
    adj: list[int],
    k: int,
    seed_clique: list[int] | None = None,
    node_limit: int = 1_000_000,
    time_limit: float = 30.0,
) -> tuple[str, list[int] | None, int, float]:
    """Solver A: bitmask DSATUR + forward checking + clique & color-order symmetry breaking."""
    t0 = time.perf_counter()
    n = len(adj)
    if n == 0:
        return "SAT", [], 0, 0.0
    all_colors = (1 << k) - 1
    colors = [-1] * n
    avail = [all_colors] * n
    uncolored = (1 << n) - 1
    nodes = 0
    timed_out = False

    if seed_clique:
        if len(seed_clique) > k:
            return "UNSAT", None, 0, time.perf_counter() - t0
        for c, v in enumerate(seed_clique):
            colors[v] = c
            uncolored ^= 1 << v
            bit = 1 << c
            nb = adj[v] & uncolored
            while nb:
                lsb = nb & -nb
                u = lsb.bit_length() - 1
                nb ^= lsb
                avail[u] &= ~bit
                if avail[u] == 0:
                    return "UNSAT", None, 0, time.perf_counter() - t0
        init_max_used = len(seed_clique) - 1
    else:
        v0 = max(range(n), key=lambda v: adj[v].bit_count())
        colors[v0] = 0
        uncolored ^= 1 << v0
        nb = adj[v0] & uncolored
        while nb:
            lsb = nb & -nb
            u = lsb.bit_length() - 1
            nb ^= lsb
            avail[u] &= ~1
        init_max_used = 0

    deg = [adj[v].bit_count() for v in range(n)]

    def bt(uncol: int, max_used: int) -> bool:
        nonlocal nodes, timed_out
        if uncol == 0:
            return True
        nodes += 1
        if nodes >= node_limit or (nodes & 4095 == 0 and time.perf_counter() - t0 >= time_limit):
            timed_out = True
            return False
        best_v = -1
        best_rem = k + 1
        best_udeg = -1
        best_deg = -1
        tmp = uncol
        while tmp:
            lsb = tmp & -tmp
            v = lsb.bit_length() - 1
            tmp ^= lsb
            rem = avail[v].bit_count()
            if rem == 0:
                return False
            if rem < best_rem:
                best_rem = rem
                best_v = v
                best_udeg = (adj[v] & uncol).bit_count()
                best_deg = deg[v]
            elif rem == best_rem:
                ud = (adj[v] & uncol).bit_count()
                if ud > best_udeg or (ud == best_udeg and deg[v] > best_deg):
                    best_v = v
                    best_udeg = ud
                    best_deg = deg[v]
        v = best_v
        uncol_next = uncol ^ (1 << v)
        mask = avail[v] & ((1 << min(k, max_used + 2)) - 1)
        nb_uncol = adj[v] & uncol_next
        while mask:
            lsb = mask & -mask
            c = lsb.bit_length() - 1
            mask ^= lsb
            colors[v] = c
            changed: list[int] = []
            ok = True
            nb = nb_uncol
            while nb:
                nlsb = nb & -nb
                u = nlsb.bit_length() - 1
                nb ^= nlsb
                if avail[u] & lsb:
                    avail[u] ^= lsb
                    changed.append(u)
                    if avail[u] == 0:
                        ok = False
                        break
            if ok:
                if bt(uncol_next, c if c > max_used else max_used):
                    return True
                if timed_out:
                    for u in changed:
                        avail[u] |= lsb
                    colors[v] = -1
                    return False
            for u in changed:
                avail[u] |= lsb
            colors[v] = -1
        return False

    ok = bt(uncolored, init_max_used)
    el = time.perf_counter() - t0
    if ok:
        return "SAT", colors, nodes, el
    if timed_out:
        return "TIMEOUT", None, nodes, el
    return "UNSAT", None, nodes, el


def dsatur_independent_sets(
    adj: list[int],
    k: int,
    node_limit: int = 500_000,
    time_limit: float = 30.0,
) -> tuple[str, list[int] | None, int, float]:
    """Solver B: independent simple Python set-based DSATUR (no bitmasks, no clique seeding)."""
    t0 = time.perf_counter()
    n = len(adj)
    if n == 0:
        return "SAT", [], 0, 0.0
    adj_sets: list[set[int]] = []
    for v in range(n):
        s = set()
        nb = adj[v]
        while nb:
            lsb = nb & -nb
            s.add(lsb.bit_length() - 1)
            nb ^= lsb
        adj_sets.append(s)

    colors = [-1] * n
    nodes = 0
    stopped = False
    v0 = max(range(n), key=lambda v: len(adj_sets[v]))
    colors[v0] = 0

    def rec(colored: int, max_used: int) -> bool:
        nonlocal nodes, stopped
        if colored == n:
            return True
        nodes += 1
        if nodes >= node_limit or (nodes & 1023 == 0 and time.perf_counter() - t0 >= time_limit):
            stopped = True
            return False
        best_v = -1
        best_sat = -1
        best_ud = -1
        best_forb: set[int] = set()
        for v in range(n):
            if colors[v] != -1:
                continue
            forb = {colors[u] for u in adj_sets[v] if colors[u] != -1}
            sat = len(forb)
            if sat == k:
                return False
            ud = sum(1 for u in adj_sets[v] if colors[u] == -1)
            if sat > best_sat or (sat == best_sat and ud > best_ud):
                best_sat, best_ud, best_v, best_forb = sat, ud, v, forb
        for c in range(min(k, max_used + 2)):
            if c not in best_forb:
                colors[best_v] = c
                if rec(colored + 1, c if c > max_used else max_used):
                    return True
                colors[best_v] = -1
                if stopped:
                    return False
        return False

    ok = rec(1, 0)
    el = time.perf_counter() - t0
    if ok:
        return "SAT", colors, nodes, el
    if stopped:
        return "TIMEOUT", None, nodes, el
    return "UNSAT", None, nodes, el


def adj_from_edges(n: int, edges: list[tuple[int, int]]) -> list[int]:
    adj = [0] * n
    for u, v in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    return adj


def run_solver_unit_tests() -> None:
    print("=== Solver unit controls (positive & negative) ===")
    # C5: chromatic number 3
    c5 = adj_from_edges(5, [(i, (i + 1) % 5) for i in range(5)])
    # K6: chromatic number 6
    k6 = adj_from_edges(6, [(i, j) for i in range(6) for j in range(i + 1, 6)])
    # K7: chromatic number 7
    k7 = adj_from_edges(7, [(i, j) for i in range(7) for j in range(i + 1, 7)])
    # Moser spindle: 7 vertices, 11 edges, chromatic number 4
    moser = adj_from_edges(7, [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3), (0, 4), (0, 5), (4, 5), (4, 6), (5, 6), (3, 6)])

    tests = [
        ("C5", c5, 2, "UNSAT"),
        ("C5", c5, 3, "SAT"),
        ("K6", k6, 5, "UNSAT"),
        ("K6", k6, 6, "SAT"),
        ("K7", k7, 6, "UNSAT"),
        ("K7", k7, 7, "SAT"),
        ("Moser", moser, 3, "UNSAT"),
        ("Moser", moser, 4, "SAT"),
    ]
    for name, adj, k, expected in tests:
        clq = find_max_clique(adj, cap=k + 1)
        st_a, col_a, _, _ = dsatur_bitmask(adj, k, seed_clique=clq)
        st_b, col_b, _, _ = dsatur_independent_sets(adj, k)
        assert st_a == expected and st_b == expected, (name, k, expected, st_a, st_b)
        if expected == "SAT":
            assert col_a is not None and verify_coloring_adj(adj, col_a, k)
            assert col_b is not None and verify_coloring_adj(adj, col_b, k)
        print(f"  {name:5s} k={k}: SolverA={st_a:5s}, SolverB={st_b:5s} (expected {expected}) OK")


def verify_vertex_critical(pts: list[tuple[int, int]], act: set[int], k: int = 6) -> bool:
    """Verify every proper (n-1)-vertex induced subgraph is k-colorable."""
    for i in range(len(pts)):
        sub_pts = pts[:i] + pts[i + 1 :]
        adj = build_adj(sub_pts, act)
        clq = find_max_clique(adj, cap=k)
        st, col, _, _ = dsatur_bitmask(adj, k, seed_clique=clq, node_limit=200_000, time_limit=10.0)
        if st != "SAT" or col is None or not verify_coloring_adj(adj, col, k):
            return False
    return True


def main() -> None:
    print(f"Python {platform.python_version()} | Exact Q(sqrt(3)) Open Hexagon Gap Chromatic Analysis")
    run_solver_unit_tests()

    # Exact distance table: cross-check direct Q(sqrt(3)) vs Minkowski up to N=42, Minkowski up to N=100
    vtable, ntable = compute_exact_tables(max_n_direct=42, max_n_mink=100)
    print("\n=== Exact (dmin^2, dmax^2) for Eisenstein norms N <= 28 (cross-checked direct Q(sqrt(3)) == Minkowski) ===")
    for N, (dmin2, dmax2) in ntable.items():
        if N <= 28:
            print(f"  N={N:2d}: dmin^2={dmin2}, dmax^2={dmax2}  |  active R^2 in ({Fraction(1, dmax2)}, {Fraction(1, dmin2) if dmin2 > 0 else 'inf'})")

    # Exact rational cutoff proof for R >= 1/7:
    # By triangle inequality, any pair in H(0) and H(m,n) has distance >= (sqrt(3N) - 2)*R.
    # For R >= 1/7, (sqrt(3N) - 2)/7 >= 1 <=> sqrt(3N) >= 9 <=> 3N >= 81 <=> N >= 27.
    # Wait: for R > 1/7, N >= 27 gives strict inequality if dmin(27) = 7:
    assert ntable[27][0] == 49
    for N in range(27, 43):
        assert 3 * N >= 81
    print("\nExact cutoff proof: for all R > 1/7 (R^2 > 1/49), 3*27 = 81 = 9^2 => (sqrt(3N)-2)*R > 1 for all N >= 27.")
    print("Also dmin^2(27) = 49 = 7^2 => N=27 is inactive for all R >= 1/7. Thus active norms satisfy N <= 25.")

    # Exact partition of R^2 in [1/49, 1/13]
    print("\n=== Exact topological partition of R^2 in [1/49, 1/13] ===")
    lo_r2, hi_r2 = Fraction(1, 49), Fraction(1, 13)
    events: dict[Fraction, list[str]] = {}
    for N, (dmin2, dmax2) in ntable.items():
        if dmin2 > 0:
            r2_off = Fraction(1, dmin2)
            if lo_r2 <= r2_off <= hi_r2:
                events.setdefault(r2_off, []).append(f"N={N} OFF")
        r2_on = Fraction(1, dmax2)
        if lo_r2 <= r2_on <= hi_r2:
            events.setdefault(r2_on, []).append(f"N={N} ON")
    pts_ev = sorted(events.keys())
    for i, p in enumerate(pts_ev):
        an = active_norms(ntable, p)
        print(f"  pt  R^2={str(p):>5s} (R≈{math.sqrt(float(p)):.10f}) | {', '.join(events[p]):22s} | active={an}")
        if i + 1 < len(pts_ev):
            a, b = pts_ev[i], pts_ev[i + 1]
            mid = (a + b) / 2
            an_m = active_norms(ntable, mid)
            print(f"  int R^2∈({a}, {b}) (R≈({math.sqrt(float(a)):.8f}, {math.sqrt(float(b)):.8f})) | active={an_m}")

    # Verify Theorem 1 K7 intervals + negative control R=0.45
    print("\n=== Known K7 positive controls & L7 7-color negative control ===")
    k7_controls = [
        ("POS_K7_flower R=0.30", Fraction(9, 100), [(0, 0), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0)]),
        ("POS_K7_mid R=0.22", Fraction(121, 2500), [(0, 0), (-2, 1), (-1, -1), (-1, 2), (1, -2), (1, 1), (2, -1)]),
        ("POS_K7_low R=0.191", Fraction(191 * 191, 1000000), [(0, 0), (-2, 0), (-2, 2), (0, -2), (0, 2), (2, -2), (2, 0)]),
    ]
    for label, r2, clq_pts in k7_controls:
        idx = list(range(len(clq_pts)))
        assert verify_clique_exact(clq_pts, r2, vtable, idx)
        act = set(active_norms(ntable, r2))
        adj = build_adj(clq_pts, act)
        st_a, _, _, _ = dsatur_bitmask(adj, 6, seed_clique=idx)
        st_b, _, _, _ = dsatur_independent_sets(adj, 6)
        assert st_a == "UNSAT" and st_b == "UNSAT"
        print(f"  {label}: exact K7 verified in Q(sqrt(3)), active={sorted(act)}, SolverA={st_a}, SolverB={st_b}")

    # Negative control: R=0.45 has valid 7-coloring on rings 3, 4, 5
    r2_neg = Fraction(81, 400)
    act_neg = set(active_norms(ntable, r2_neg))
    neg_colorings: dict[str, list] = {}
    for r in [3, 4, 5]:
        patch = gen_hex_patch(r)
        adj = build_adj(patch, act_neg)
        st, col, nodes, el = dsatur_bitmask(adj, 7, seed_clique=find_max_clique(adj, 7))
        assert st == "SAT" and col is not None
        assert verify_coloring_exact_geom(patch, r2_neg, vtable, col, 7)
        print(f"  NEG_CTRL R=0.45 ring={r} (n={len(patch)}): active={sorted(act_neg)}, k=7 SAT ({nodes} nodes, {el:.4f}s), exact-geom verified")
        if r == 3:
            neg_colorings["R=0.45_ring3_7color"] = [[list(p), c] for p, c in zip(patch, col)]

    # Gap and sub-interval comprehensive study
    # Verified minimal cores found in exploration (re-verified from scratch here!)
    known_cores: dict[str, list[tuple[int, int]]] = {
        "GAP1": [(0, 0), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (-1, 2), (1, -2), (1, 1), (2, -1), (-2, 0), (-2, 2), (0, -2), (0, 2), (2, -2), (2, 0), (-1, 3), (1, 2), (2, -3), (2, 1), (3, -2), (3, -1)],
        "GAP2": [(0, 0), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (-2, 1), (-1, -1), (-1, 2), (1, -2), (1, 1), (2, -1), (-2, 0), (-2, 2), (0, -2), (0, 2), (2, -2), (2, 0), (-2, -1), (-2, 3), (-1, 3), (1, -3), (1, 2), (2, -3), (2, 1), (3, -2), (3, -1)],
        "SUB_B": [(0, 0), (-1, 0), (-1, 1), (0, -1), (1, 0), (-2, 1), (-1, -1), (-1, 2), (1, -2), (1, 1), (2, -1), (0, 2), (2, -2), (2, 0), (-3, 1), (-3, 2), (-2, -1), (-2, 3), (-1, -2), (-1, 3), (1, -3), (1, 2), (2, -3), (2, 1), (3, -2), (3, -1), (-3, 0), (-3, 3), (0, -3), (0, 3), (3, -3), (3, 0), (2, 2), (4, -2)],
        "SUB_C": [(0, 0), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (-2, 1), (-1, -1), (-1, 2), (1, -2), (1, 1), (2, -1), (-2, 0), (-2, 2), (0, -2), (0, 2), (2, -2), (2, 0), (-3, 1), (-3, 2), (-2, -1), (-2, 3), (-1, -2), (-1, 3), (1, -3), (1, 2), (2, -3), (2, 1), (3, -2), (3, -1), (-3, 0), (-3, 3), (0, -3), (0, 3), (3, -3), (3, 0), (-2, 4), (2, -4), (2, 2), (4, -2)],
    }

    regimes = [
        ("GAP1", "R^2 in [1/16, 1/13]", [Fraction(1, 16), Fraction(29, 416), Fraction(1, 13)], [3, 4, 7, 9], [2, 3, 4, 5]),
        ("GAP2", "R^2 in [1/27, 1/25]", [Fraction(1, 27), Fraction(26, 675), Fraction(1, 25)], [4, 7, 9, 12, 13], [2, 3, 4, 5]),
        ("SUB_D", "R^2 in [1/31, 1/28]", [Fraction(1, 31), Fraction(81, 2500), Fraction(1, 28)], [7, 9, 12, 13, 16], [3, 4, 5]),
        ("SUB_C", "R^2 in [1/37, 1/31)", [Fraction(1, 37), Fraction(1, 34)], [7, 9, 12, 13, 16, 19], [3, 4, 5]),
        ("SUB_B", "R^2 in (1/43, 1/37)", [Fraction(16, 625)], [7, 9, 12, 13, 16, 19, 21], [3, 4, 5]),
        ("SUB_A", "R^2 in [1/48, 1/43]", [Fraction(1, 48), Fraction(9, 400), Fraction(1, 43)], [9, 12, 13, 16, 19, 21], [3, 4, 5]),
        ("SUB_A0", "R^2 in (1/49, 1/48)", [Fraction(97, 4704)], [9, 12, 13, 16, 19, 21, 25], [3, 4, 5]),
    ]

    witnesses: dict[str, dict] = {"negative_controls": neg_colorings, "regimes": {}}
    print("\n=== Gap & small-radius regime results (exact Q(sqrt(3)) + dual independent solvers) ===")
    for key, desc, sample_r2s, expected_act, rings in regimes:
        # Verify exact active norm set matches every sample R^2 in this regime (incl. endpoints)
        for sr2 in sample_r2s:
            assert active_norms(ntable, sr2) == expected_act, (key, sr2, active_norms(ntable, sr2), expected_act)
        act_set = set(expected_act)
        print(f"\n[{key}] {desc} | active={expected_act} | verified R^2={[str(x) for x in sample_r2s]}")
        rec_out: dict = {"interval_r2": desc, "active_norms": expected_act, "sample_r2": [str(x) for x in sample_r2s], "patches": {}}
        largest_sat = None
        for r in rings:
            patch = gen_hex_patch(r)
            adj = build_adj(patch, act_set)
            m = sum(a.bit_count() for a in adj) // 2
            clq = find_max_clique(adj, cap=7)
            assert len(clq) <= 6, f"Unexpected K7 in {key}!"
            st_a, col_a, nodes_a, el_a = dsatur_bitmask(adj, 6, seed_clique=clq, node_limit=1_000_000, time_limit=30.0)
            if st_a == "SAT":
                assert col_a is not None
                for sr2 in sample_r2s:
                    assert verify_coloring_exact_geom(patch, sr2, vtable, col_a, 6)
                used = len(set(col_a))
                print(f"  ring={r} (n={len(patch):2d}, m={m:4d}, omega={len(clq)}): SAT ({used} colors, {nodes_a} nodes, {el_a:.4f}s) [exact-geom verified]")
                largest_sat = (r, patch, col_a)
                rec_out["patches"][f"ring{r}"] = {"n": len(patch), "m": m, "omega": len(clq), "status": "SAT", "colors_used": used, "nodes_a": nodes_a}
            elif st_a == "UNSAT":
                print(f"  ring={r} (n={len(patch):2d}, m={m:4d}, omega={len(clq)}): UNSAT chi>=7 ({nodes_a} nodes, {el_a:.4f}s)")
                rec_out["patches"][f"ring{r}"] = {"n": len(patch), "m": m, "omega": len(clq), "status": "UNSAT", "nodes_a": nodes_a}
            else:
                raise RuntimeError(f"Unexpected TIMEOUT in {key} ring={r}")

        if largest_sat is not None:
            r_sat, p_sat, c_sat = largest_sat
            rec_out["explicit_6coloring_max_sat"] = {"ring": r_sat, "assignment": [[list(p), c] for p, c in zip(p_sat, c_sat)]}

        # Verify UNSAT core / witness with independent Solver B and exact geometry
        core_pts = known_cores.get(key)
        if core_pts is not None:
            adj_c = build_adj(core_pts, act_set)
            m_c = sum(a.bit_count() for a in adj_c) // 2
            clq_c = find_max_clique(adj_c, cap=7)
            st_a, _, nodes_a, el_a = dsatur_bitmask(adj_c, 6, seed_clique=clq_c, node_limit=500_000, time_limit=30.0)
            st_b, _, nodes_b, el_b = dsatur_independent_sets(adj_c, 6, node_limit=500_000, time_limit=30.0)
            assert st_a == "UNSAT" and st_b == "UNSAT"
            # Verify every edge in exact Q(sqrt(3)) geometry across all sample R^2
            for sr2 in sample_r2s:
                for i in range(len(core_pts)):
                    for j in range(i + 1, len(core_pts)):
                        a_p, b_p = core_pts[i], core_pts[j]
                        dmin2, dmax2 = vtable[(a_p[0] - b_p[0], a_p[1] - b_p[1])]
                        is_edge = bool((adj_c[i] >> j) & 1)
                        assert is_edge == (dmin2 * sr2 < 1 < dmax2 * sr2)
            is_vc = verify_vertex_critical(core_pts, act_set, k=6)
            print(f"  CORE: {len(core_pts)} cells, m={m_c}, omega={len(clq_c)}, vertex-critical={is_vc} | SolverA=UNSAT ({nodes_a} nodes, {el_a:.4f}s), SolverB=UNSAT ({nodes_b} nodes, {el_b:.4f}s)")
            rec_out["unsat_core"] = {
                "n": len(core_pts), "m": m_c, "omega": len(clq_c), "vertex_critical": is_vc,
                "nodes_a": nodes_a, "nodes_b": nodes_b, "coords": [list(p) for p in core_pts],
            }
        else:
            # Verify smallest UNSAT ring with independent Solver B
            r_unsat = min(r for r in rings if rec_out["patches"][f"ring{r}"]["status"] == "UNSAT")
            p_u = gen_hex_patch(r_unsat)
            adj_u = build_adj(p_u, act_set)
            st_b, _, nodes_b, el_b = dsatur_independent_sets(adj_u, 6, node_limit=500_000, time_limit=30.0)
            assert st_b == "UNSAT"
            print(f"  WITNESS ring={r_unsat} ({len(p_u)} cells): SolverB=UNSAT ({nodes_b} nodes, {el_b:.4f}s)")
            rec_out["unsat_witness_ring"] = {"ring": r_unsat, "n": len(p_u), "nodes_b": nodes_b}
        witnesses["regimes"][key] = rec_out

    # Exact R=1/7 boundary report
    print("\n=== Boundary R=1/7 (R^2=1/49) ===")
    act_17 = active_norms(ntable, Fraction(1, 49))
    print(f"  R=1/7 active={act_17}")
    for r in [4, 5]:
        p = gen_hex_patch(r)
        adj = build_adj(p, set(act_17))
        st, col, nodes, el = dsatur_bitmask(adj, 6, seed_clique=find_max_clique(adj, 6))
        assert st == "SAT" and col is not None and verify_coloring_exact_geom(p, Fraction(1, 49), vtable, col, 6)
        print(f"  ring={r} (n={len(p)}): SAT ({len(set(col))} colors, {nodes} nodes, {el:.4f}s) [exact-geom verified]")

    # Cross-check Theorem 1 index-6 sublattice orbit coverage for R in [0.06, 0.5]
    print("\n=== Index-6 sublattice orbit active-vector coverage check (N <= 100) ===")
    orbits = [("(1,0,6)", (1, 0), (0, 6)), ("(3,2,2)", (3, 0), (2, 2)), ("(2,0,3)", (2, 0), (0, 3))]
    for name, b1, b2 in orbits:
        intervals = []
        for x in range(-10, 11):
            for y in range(-10, 11):
                if x == 0 and y == 0:
                    continue
                v = (x * b1[0] + y * b2[0], x * b1[1] + y * b2[1])
                if v in vtable:
                    dmin2, dmax2 = vtable[v]
                    lo = Fraction(1, dmax2)
                    hi = Fraction(1, dmin2) if dmin2 > 0 else Fraction(10**9, 1)
                    intervals.append((lo, hi))
        intervals.sort()
        merged: list[list[Fraction]] = []
        gaps = 0
        for lo, hi in intervals:
            if not merged or lo >= merged[-1][1]:
                if merged:
                    gaps += 1
                merged.append([lo, hi])
            elif hi > merged[-1][1]:
                merged[-1][1] = hi
        assert gaps == 0, (name, gaps)
        print(f"  {name}: zero gaps on R in [{math.sqrt(float(merged[0][0])):.6f}, >=0.5]")

    with open("hex_gap_witnesses.json", "w", encoding="utf-8") as f:
        json.dump(witnesses, f, ensure_ascii=False, indent=2)
    print("\nSaved hex_gap_witnesses.json")


if __name__ == "__main__":
    main()
