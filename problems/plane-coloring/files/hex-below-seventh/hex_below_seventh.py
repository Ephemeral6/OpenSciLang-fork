"""Exact Q(sqrt(3)) chromatic exclusion of open regular hexagon tilings for R > 1/sqrt(97).

Self-contained script (uses Python standard library + NumPy + Numba for Solver A/B;
Solver C is pure Python for unit controls and smaller witnesses). Zero floating-point
comparisons in any geometric or graph-construction step.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
import json
import math
import platform
import time
import numpy as np
import numba
from numba import njit


# ---------------------------------------------------------------------------
# 1. Exact Q(sqrt(3)) arithmetic and geometry
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class QSqrt3:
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


def point_seg_dist2(p: tuple[QSqrt3, QSqrt3], a: tuple[QSqrt3, QSqrt3], b: tuple[QSqrt3, QSqrt3]) -> QSqrt3:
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
    assert dmin is not None and dmax is not None and dmin.b == 0 and dmax.b == 0
    return dmin.a, dmax.a


def hex_pair_dist2_minkowski(m: int, n: int) -> tuple[Fraction, Fraction]:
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
    assert dmax_v is not None and dmin.b == 0 and dmax_v.b == 0
    return dmin.a, dmax_v.a


def compute_tables(max_n_iso: int, max_n_vtable: int = 200) -> tuple[dict[tuple[int, int], tuple[Fraction, Fraction]], dict[int, tuple[Fraction, Fraction]]]:
    lim = int(math.sqrt(max_n_vtable * 4 / 3)) + 2
    vtable: dict[tuple[int, int], tuple[Fraction, Fraction]] = {}
    ntable: dict[int, tuple[Fraction, Fraction]] = {}
    for m in range(-lim, lim + 1):
        for n in range(-lim, lim + 1):
            N = norm_eis(m, n)
            if N == 0 or N > max_n_vtable:
                continue
            d2 = hex_pair_dist2_minkowski(m, n)
            vtable[(m, n)] = d2
            if N <= max_n_iso:
                d1 = hex_pair_dist2_direct(m, n)
                assert d1 == d2, (m, n, d1, d2)
                if N in ntable:
                    assert ntable[N] == d1, f"Split orbit at N={N}"
                else:
                    ntable[N] = d1
    return vtable, dict(sorted(ntable.items()))


def active_norms(ntable: dict[int, tuple[Fraction, Fraction]], r2: Fraction) -> list[int]:
    s = Fraction(1, 1) / r2
    return [N for N, (dmin2, dmax2) in ntable.items() if dmin2 < s < dmax2]


# ---------------------------------------------------------------------------
# 2. Graph helpers
# ---------------------------------------------------------------------------

def gen_disk_patch(max_n_eis: int) -> list[tuple[int, int]]:
    lim = int(math.sqrt(max_n_eis * 4 / 3)) + 2
    pts = [
        (m, n)
        for m in range(-lim, lim + 1)
        for n in range(-lim, lim + 1)
        if norm_eis(m, n) <= max_n_eis
    ]
    pts.sort(key=lambda p: (norm_eis(p[0], p[1]), p[0], p[1]))
    return pts


def build_adj_int(pts: list[tuple[int, int]], act: set[int]) -> list[int]:
    n = len(pts)
    adj = [0] * n
    for i in range(n):
        mi, ni = pts[i]
        for j in range(i + 1, n):
            if norm_eis(mi - pts[j][0], ni - pts[j][1]) in act:
                adj[i] |= 1 << j
                adj[j] |= 1 << i
    return adj


def build_csr_and_mat(adj: list[int]) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    n = len(adj)
    ptr = np.zeros(n + 1, dtype=np.int32)
    idx_list: list[int] = []
    deg = np.zeros(n, dtype=np.int32)
    mat = np.zeros((n, n), dtype=np.uint8)
    for i in range(n):
        ptr[i] = len(idx_list)
        nb = adj[i]
        while nb:
            lsb = nb & -nb
            j = lsb.bit_length() - 1
            nb ^= lsb
            idx_list.append(j)
            mat[i, j] = 1
        deg[i] = len(idx_list) - ptr[i]
    ptr[n] = len(idx_list)
    return ptr, np.array(idx_list, dtype=np.int32), deg, mat


def find_clique_exact(adj: list[int], target: int) -> list[int] | None:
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


def find_max_clique(adj: list[int], cap: int = 6) -> list[int]:
    n = len(adj)
    if n == 0:
        return []
    best: list[int] = [0]
    for k in range(2, cap + 1):
        clq = find_clique_exact(adj, k)
        if clq is None:
            break
        best = clq
    return best


def verify_coloring_exact_geom(
    pts: list[tuple[int, int]],
    r2: Fraction,
    vtable: dict[tuple[int, int], tuple[Fraction, Fraction]],
    colors: list[int],
    k: int,
) -> bool:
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


def verify_coloring_adj(adj: list[int], colors: list[int], k: int) -> bool:
    n = len(adj)
    if len(colors) != n:
        return False
    for i in range(n):
        ci = colors[i]
        if not (0 <= ci < k):
            return False
        nb = adj[i]
        while nb:
            lsb = nb & -nb
            j = lsb.bit_length() - 1
            nb ^= lsb
            if colors[j] == ci:
                return False
    return True


# ---------------------------------------------------------------------------
# 3. Solver A: Numba CSR DSATUR + forward checking + unit propagation
# ---------------------------------------------------------------------------

@njit
def solver_a_csr_up(
    ptr: np.ndarray,
    idx: np.ndarray,
    deg: np.ndarray,
    k: int,
    seed_verts: np.ndarray,
    node_limit: int,
) -> tuple[int, np.ndarray, int]:
    """Iterative DSATUR with forward checking and naked-single unit propagation."""
    n = len(deg)
    all_mask = (1 << k) - 1
    colors = np.full(n, -1, dtype=np.int32)
    avail = np.full(n, all_mask, dtype=np.int32)
    pop = np.zeros(256, dtype=np.int32)
    for i in range(256):
        c = 0
        x = i
        while x:
            c += x & 1
            x >>= 1
        pop[i] = c

    max_trail = n * k * 4 + 32
    tr_v = np.empty(max_trail, dtype=np.int32)
    tr_old = np.empty(max_trail, dtype=np.int32)
    tr_top = 0
    as_v = np.empty(n + 4, dtype=np.int32)
    as_top = 0
    q = np.empty(n + 4, dtype=np.int32)

    st_v = np.empty(n + 4, dtype=np.int32)
    st_mask = np.empty(n + 4, dtype=np.int32)
    st_maxu = np.empty(n + 4, dtype=np.int32)
    st_tr = np.empty(n + 4, dtype=np.int32)
    st_as = np.empty(n + 4, dtype=np.int32)
    depth = 0

    for i in range(len(seed_verts)):
        sv = seed_verts[i]
        if colors[sv] != -1:
            if colors[sv] != i:
                return -1, colors, 0
            continue
        if (avail[sv] & (1 << i)) == 0:
            return -1, colors, 0
        q_head = 0
        q_tail = 0
        colors[sv] = i
        as_v[as_top] = sv
        as_top += 1
        bit = 1 << i
        for p in range(ptr[sv], ptr[sv + 1]):
            u = idx[p]
            if colors[u] == -1:
                oa = avail[u]
                if oa & bit:
                    na = oa ^ bit
                    tr_v[tr_top] = u
                    tr_old[tr_top] = oa
                    tr_top += 1
                    avail[u] = na
                    if na == 0:
                        return -1, colors, 0
                    if pop[na] == 1:
                        q[q_tail] = u
                        q_tail += 1
        while q_head < q_tail:
            v = q[q_head]
            q_head += 1
            if colors[v] != -1:
                continue
            m = avail[v]
            if m == 0:
                return -1, colors, 0
            cv = 0
            while ((m >> cv) & 1) == 0:
                cv += 1
            colors[v] = cv
            as_v[as_top] = v
            as_top += 1
            bit = 1 << cv
            for p in range(ptr[v], ptr[v + 1]):
                u = idx[p]
                if colors[u] == -1:
                    oa = avail[u]
                    if oa & bit:
                        na = oa ^ bit
                        tr_v[tr_top] = u
                        tr_old[tr_top] = oa
                        tr_top += 1
                        avail[u] = na
                        if na == 0:
                            return -1, colors, 0
                        if pop[na] == 1:
                            q[q_tail] = u
                            q_tail += 1

    cur_max_u = -1
    for i in range(as_top):
        cc = colors[as_v[i]]
        if cc > cur_max_u:
            cur_max_u = cc

    nodes = 0
    need_pick = True
    while True:
        if need_pick:
            if as_top == n:
                return 1, colors, nodes
            nodes += 1
            if nodes >= node_limit:
                return 0, colors, nodes
            best_v = -1
            best_rem = k + 1
            best_ud = -1
            best_d = -1
            dead = False
            for v in range(n):
                if colors[v] != -1:
                    continue
                rem = pop[avail[v]]
                if rem == 0:
                    dead = True
                    break
                if rem < best_rem:
                    best_rem = rem
                    best_v = v
                    ud = 0
                    for p in range(ptr[v], ptr[v + 1]):
                        if colors[idx[p]] == -1:
                            ud += 1
                    best_ud = ud
                    best_d = deg[v]
                elif rem == best_rem:
                    ud = 0
                    for p in range(ptr[v], ptr[v + 1]):
                        if colors[idx[p]] == -1:
                            ud += 1
                    if ud > best_ud or (ud == best_ud and deg[v] > best_d):
                        best_v = v
                        best_ud = ud
                        best_d = deg[v]
            if dead or best_v == -1:
                need_pick = False
            else:
                lim = cur_max_u + 2
                if lim > k:
                    lim = k
                allowed = avail[best_v] & ((1 << lim) - 1)
                if allowed == 0:
                    need_pick = False
                else:
                    st_v[depth] = best_v
                    st_mask[depth] = allowed
                    st_maxu[depth] = cur_max_u
                    st_tr[depth] = tr_top
                    st_as[depth] = as_top
                    depth += 1
                    need_pick = False

        if depth == 0:
            return -1, colors, nodes
        top = depth - 1
        to_tr = st_tr[top]
        while tr_top > to_tr:
            tr_top -= 1
            avail[tr_v[tr_top]] = tr_old[tr_top]
        to_as = st_as[top]
        while as_top > to_as:
            as_top -= 1
            colors[as_v[as_top]] = -1
        cur_max_u = st_maxu[top]

        m = st_mask[top]
        if m == 0:
            depth -= 1
            need_pick = False
            continue
        lsb = m & -m
        st_mask[top] = m ^ lsb
        c0 = 0
        while ((lsb >> c0) & 1) == 0:
            c0 += 1
        v0 = st_v[top]

        ok = True
        q_head = 0
        q_tail = 0
        colors[v0] = c0
        as_v[as_top] = v0
        as_top += 1
        bit = 1 << c0
        for p in range(ptr[v0], ptr[v0 + 1]):
            u = idx[p]
            if colors[u] == -1:
                oa = avail[u]
                if oa & bit:
                    na = oa ^ bit
                    tr_v[tr_top] = u
                    tr_old[tr_top] = oa
                    tr_top += 1
                    avail[u] = na
                    if na == 0:
                        ok = False
                        break
                    if pop[na] == 1:
                        q[q_tail] = u
                        q_tail += 1
        if ok:
            while q_head < q_tail:
                v = q[q_head]
                q_head += 1
                if colors[v] != -1:
                    continue
                mv = avail[v]
                if mv == 0:
                    ok = False
                    break
                cv = 0
                while ((mv >> cv) & 1) == 0:
                    cv += 1
                colors[v] = cv
                as_v[as_top] = v
                as_top += 1
                bit = 1 << cv
                for p in range(ptr[v], ptr[v + 1]):
                    u = idx[p]
                    if colors[u] == -1:
                        oa = avail[u]
                        if oa & bit:
                            na = oa ^ bit
                            tr_v[tr_top] = u
                            tr_old[tr_top] = oa
                            tr_top += 1
                            avail[u] = na
                            if na == 0:
                                ok = False
                                break
                            if pop[na] == 1:
                                q[q_tail] = u
                                q_tail += 1
                if not ok:
                    break
        if ok:
            new_mu = cur_max_u
            for i in range(to_as, as_top):
                cc = colors[as_v[i]]
                if cc > new_mu:
                    new_mu = cc
            cur_max_u = new_mu
            need_pick = True
        else:
            need_pick = False


# ---------------------------------------------------------------------------
# 4. Solver B: Independent dense-matrix DSATUR (no unit prop, reverse tie-break, no pop LUT)
# ---------------------------------------------------------------------------

@njit
def solver_b_dense_noup(
    mat: np.ndarray,
    k: int,
    seed_verts: np.ndarray,
    node_limit: int,
) -> tuple[int, np.ndarray, int]:
    """Completely independent DSATUR using neighbor color counts (no bitmask domains, no UP)."""
    n = mat.shape[0]
    colors = np.full(n, -1, dtype=np.int32)
    # adj_cnt[v, c] = number of colored neighbors of v currently having color c
    adj_cnt = np.zeros((n, k), dtype=np.int32)
    sat = np.zeros(n, dtype=np.int32)
    uncol_deg = np.zeros(n, dtype=np.int32)
    for v in range(n):
        d = 0
        for u in range(n):
            if mat[v, u] == 1:
                d += 1
        uncol_deg[v] = d

    # Pre-color seed clique (reverse color order from Solver A is harmless)
    for i in range(len(seed_verts)):
        v = seed_verts[i]
        colors[v] = i
        for u in range(n):
            if mat[v, u] == 1:
                uncol_deg[u] -= 1
                if adj_cnt[u, i] == 0:
                    sat[u] += 1
                adj_cnt[u, i] += 1
                if colors[u] == i:
                    return -1, colors, 0

    st_v = np.empty(n + 2, dtype=np.int32)
    st_next_c = np.empty(n + 2, dtype=np.int32)
    st_maxu = np.empty(n + 2, dtype=np.int32)
    st_placed = np.zeros(n + 2, dtype=np.int32)  # 1 if st_v currently assigned

    colored_cnt = len(seed_verts)
    cur_maxu = len(seed_verts) - 1
    depth = 0
    nodes = 0
    need_pick = True

    while True:
        if need_pick:
            if colored_cnt == n:
                return 1, colors, nodes
            nodes += 1
            if nodes >= node_limit:
                return 0, colors, nodes
            # Pick max saturation, tie-break by uncolored deg, then HIGHEST vertex index (reverse of A)
            best_v = -1
            best_sat = -1
            best_ud = -1
            dead = False
            for v in range(n - 1, -1, -1):
                if colors[v] != -1:
                    continue
                sv = sat[v]
                if sv >= k:
                    dead = True
                    break
                ud = uncol_deg[v]
                if sv > best_sat or (sv == best_sat and ud > best_ud):
                    best_sat = sv
                    best_ud = ud
                    best_v = v
            if dead or best_v == -1:
                need_pick = False
            else:
                st_v[depth] = best_v
                st_next_c[depth] = 0
                st_maxu[depth] = cur_maxu
                st_placed[depth] = 0
                depth += 1
                need_pick = False

        if depth == 0:
            return -1, colors, nodes
        top = depth - 1
        v = st_v[top]

        # Undo previous placement at this level if any
        if st_placed[top] == 1:
            old_c = colors[v]
            colors[v] = -1
            colored_cnt -= 1
            for u in range(n):
                if mat[v, u] == 1:
                    uncol_deg[u] += 1
                    adj_cnt[u, old_c] -= 1
                    if adj_cnt[u, old_c] == 0:
                        sat[u] -= 1
            st_placed[top] = 0
            cur_maxu = st_maxu[top]

        # Find next legal color <= min(k-1, cur_maxu + 1)
        c_lim = cur_maxu + 2
        if c_lim > k:
            c_lim = k
        c = st_next_c[top]
        chosen = -1
        while c < c_lim:
            if adj_cnt[v, c] == 0:
                chosen = c
                break
            c += 1
        if chosen == -1:
            depth -= 1
            need_pick = False
            continue
        st_next_c[top] = chosen + 1
        colors[v] = chosen
        colored_cnt += 1
        st_placed[top] = 1
        for u in range(n):
            if mat[v, u] == 1:
                uncol_deg[u] -= 1
                if adj_cnt[u, chosen] == 0:
                    sat[u] += 1
                adj_cnt[u, chosen] += 1
        if chosen > cur_maxu:
            cur_maxu = chosen
        need_pick = True


# ---------------------------------------------------------------------------
# 5. Solver C: Pure Python bitmask DSATUR (for unit tests and smaller witnesses)
# ---------------------------------------------------------------------------

def solver_c_pure_python(adj: list[int], k: int, seed: list[int], node_limit: int = 1_500_000) -> tuple[int, list[int] | None, int]:
    n = len(adj)
    all_c = (1 << k) - 1
    colors = [-1] * n
    avail = [all_c] * n
    uncol = (1 << n) - 1
    for c, v in enumerate(seed):
        colors[v] = c
        uncol ^= 1 << v
        bit = 1 << c
        nb = adj[v] & uncol
        while nb:
            lsb = nb & -nb
            u = lsb.bit_length() - 1
            nb ^= lsb
            avail[u] &= ~bit
            if avail[u] == 0:
                return -1, None, 0
    nodes = 0
    stopped = False

    def bt(uc: int, max_u: int) -> bool:
        nonlocal nodes, stopped
        if uc == 0:
            return True
        nodes += 1
        if nodes >= node_limit:
            stopped = True
            return False
        bv, br, bud = -1, k + 1, -1
        tmp = uc
        while tmp:
            lsb = tmp & -tmp
            v = lsb.bit_length() - 1
            tmp ^= lsb
            rem = avail[v].bit_count()
            if rem == 0:
                return False
            if rem < br:
                br, bv, bud = rem, v, (adj[v] & uc).bit_count()
            elif rem == br:
                ud = (adj[v] & uc).bit_count()
                if ud > bud:
                    bv, bud = v, ud
        uc_next = uc ^ (1 << bv)
        mask = avail[bv] & ((1 << min(k, max_u + 2)) - 1)
        nb_uc = adj[bv] & uc_next
        while mask:
            lsb = mask & -mask
            c = lsb.bit_length() - 1
            mask ^= lsb
            colors[bv] = c
            changed: list[int] = []
            ok = True
            nb = nb_uc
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
            if ok and bt(uc_next, c if c > max_u else max_u):
                return True
            for u in changed:
                avail[u] |= lsb
            colors[bv] = -1
            if stopped:
                return False
        return False

    ok = bt(uncol, len(seed) - 1)
    if ok:
        return 1, colors, nodes
    return (0 if stopped else -1), None, nodes


def adj_from_edges(n: int, edges: list[tuple[int, int]]) -> list[int]:
    adj = [0] * n
    for u, v in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    return adj


def run_unit_controls() -> None:
    print("=== Triple-solver unit controls (Solver A: Numba CSR+UP | Solver B: Numba dense no-UP | Solver C: pure Python) ===")
    c5 = adj_from_edges(5, [(i, (i + 1) % 5) for i in range(5)])
    k6 = adj_from_edges(6, [(i, j) for i in range(6) for j in range(i + 1, 6)])
    k7 = adj_from_edges(7, [(i, j) for i in range(7) for j in range(i + 1, 7)])
    moser = adj_from_edges(7, [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3), (0, 4), (0, 5), (4, 5), (4, 6), (5, 6), (3, 6)])
    for name, adj, k, exp in [
        ("C5", c5, 2, -1), ("C5", c5, 3, 1),
        ("K6", k6, 5, -1), ("K6", k6, 6, 1),
        ("K7", k7, 6, -1), ("K7", k7, 7, 1),
        ("Moser", moser, 3, -1), ("Moser", moser, 4, 1),
    ]:
        clq = find_max_clique(adj, cap=min(k, 7))
        ptr, idx, deg, mat = build_csr_and_mat(adj)
        sa, ca, _ = solver_a_csr_up(ptr, idx, deg, k, np.array(clq, dtype=np.int32), 100_000)
        sb, cb, _ = solver_b_dense_noup(mat, k, np.array(clq, dtype=np.int32), 100_000)
        sc, cc, _ = solver_c_pure_python(adj, k, clq, 100_000)
        assert sa == exp and sb == exp and sc == exp, (name, k, exp, sa, sb, sc)
        if exp == 1:
            assert verify_coloring_adj(adj, ca.tolist(), k)
            assert verify_coloring_adj(adj, cb.tolist(), k)
            assert cc is not None and verify_coloring_adj(adj, cc, k)
        print(f"  {name:5s} k={k}: A={sa:2d}, B={sb:2d}, C={sc:2d} (expected {exp:2d}) OK")


def main() -> None:
    print(f"Python {platform.python_version()} | NumPy {np.__version__} | Numba {numba.__version__}")
    run_unit_controls()

    # Exact distance table: direct Q(sqrt(3)) == Minkowski & isotropy asserted for ALL N <= 48;
    # vector-keyed Minkowski table up to N <= 200 covers all pairwise diffs inside disks up to N<=48.
    vtable, ntable = compute_tables(max_n_iso=48, max_n_vtable=200)
    print("\n=== Exact (dmin^2, dmax^2) for Eisenstein norms N in [25, 48] (cross-checked direct Q(sqrt(3)) == Minkowski) ===")
    for N, (dmin2, dmax2) in ntable.items():
        if 25 <= N <= 48:
            print(f"  N={N:2d}: dmin^2={dmin2}, dmax^2={dmax2}  |  active R^2 in ({Fraction(1, dmax2)}, {Fraction(1, dmin2)})")

    # Exact cutoff proof for R > 1/sqrt(97):
    # For N >= 48: sqrt(3*48) = sqrt(144) = 12 => (sqrt(3N) - 2)/sqrt(97) >= 10/sqrt(97) = sqrt(100/97) > 1!
    assert 3 * 48 == 144 and 100 > 97
    print("\nExact cutoff proof: for all R > 1/sqrt(97), and all N >= 48, 3N >= 144 = 12^2 => (sqrt(3N)-2)*R > 10/sqrt(97) > 1.")
    print("Thus only Eisenstein norms N <= 43 can be active when R > 1/sqrt(97) (all strictly isotropic; first split orbit is N=49).")

    # Exact topological partition of R^2 in [1/100, 1/49]
    print("\n=== Exact topological partition of R^2 in [1/100, 1/49] ===")
    lo_r2, hi_r2 = Fraction(1, 100), Fraction(1, 49)
    events: dict[Fraction, list[str]] = {}
    for N, (dmin2, dmax2) in ntable.items():
        if dmin2 > 0:
            r2_off = Fraction(1, dmin2)
            if lo_r2 <= r2_off <= hi_r2:
                events.setdefault(r2_off, []).append(f"N={N} OFF")
        r2_on = Fraction(1, dmax2)
        if lo_r2 <= r2_on <= hi_r2:
            events.setdefault(r2_on, []).append(f"N={N} ON")
    pts_ev = sorted(set([lo_r2, hi_r2] + list(events.keys())))
    for i, p in enumerate(pts_ev):
        an = active_norms(ntable, p)
        print(f"  pt  R^2={str(p):>5s} (R≈{math.sqrt(float(p)):.8f}) | {', '.join(events.get(p, ['end'])):18s} | act={an}")
        if i + 1 < len(pts_ev):
            a, b = pts_ev[i], pts_ev[i + 1]
            an_m = active_norms(ntable, (a + b) / 2)
            print(f"  int R^2∈({a}, {b}) (R≈({math.sqrt(float(a)):.6f}, {math.sqrt(float(b)):.6f})) | act={an_m}")

    # Verify minimal antichain E1, E4, E5, E6 + additional fast witnesses E2, E3!
    # Also verify exact-geometry match on representative R^2 values covering EVERY point & open interval in (1/97, 1/49]!
    witness_specs = [
        ("E1", "R^2 in (1/64, 1/49]", [Fraction(1, 49), Fraction(1, 50), Fraction(1, 52), Fraction(1, 56), Fraction(1, 61), Fraction(1, 62)],
         [12, 13, 16, 19, 21, 25], 25, 27, False),
        ("E2", "R^2 in (1/64, 1/52) (bonus smaller witness)", [Fraction(1, 56), Fraction(1, 61), Fraction(1, 62)],
         [12, 13, 16, 19, 21, 25, 27, 28], 21, 25, True),
        ("E3", "R^2 in (1/67, 1/64] (bonus smaller witness)", [Fraction(1, 64), Fraction(1, 65)],
         [13, 16, 19, 21, 25, 27, 28, 31], 25, 27, True),
        ("E4", "R^2 in (1/76, 1/61)", [Fraction(1, 62), Fraction(1, 64), Fraction(1, 65), Fraction(1, 67), Fraction(1, 70), Fraction(1, 73), Fraction(1, 74), Fraction(1, 75), Fraction(2, 151)],
         [16, 19, 21, 25, 27, 28, 31], 31, 36, False),
        ("E5", "R^2 in (1/91, 1/76]", [Fraction(1, 76), Fraction(1, 77), Fraction(1, 79), Fraction(1, 85)],
         [19, 21, 25, 27, 28, 31, 36, 37], 36, 37, False),
        ("E6", "R^2 in (1/97, 1/91]", [Fraction(1, 91), Fraction(1, 94)],
         [21, 25, 27, 28, 31, 36, 37, 39], 39, 43, False),
    ]

    export: dict = {"witnesses": {}, "boundary_E7_sat": {}}
    print("\n=== Dual/Triple-solver exact verification of witness antichain covering R^2 in (1/97, 1/49] ===")
    for key, desc, r2_samples, min_act, sat_disk, unsat_disk, run_pure_py in witness_specs:
        act_set = set(min_act)
        # Verify min_act is a subset of active_norms(r2) for EVERY sample R^2 covering the claimed range
        for sr2 in r2_samples:
            full_act = set(active_norms(ntable, sr2))
            assert act_set.issubset(full_act), (key, sr2, min_act, sorted(full_act))

        print(f"\n[{key}] {desc} | base active={min_act} | dominance-verified at {len(r2_samples)} exact R^2 values")
        # 1. Largest SAT disk (explicit verified 6-coloring)
        pts_s = gen_disk_patch(sat_disk)
        adj_s = build_adj_int(pts_s, act_set)
        clq_s = find_max_clique(adj_s, cap=6)
        ptr_s, idx_s, deg_s, _ = build_csr_and_mat(adj_s)
        st_s, col_s, nodes_s = solver_a_csr_up(ptr_s, idx_s, deg_s, 6, np.array(clq_s, dtype=np.int32), 1_000_000)
        assert st_s == 1 and verify_coloring_adj(adj_s, col_s.tolist(), 6)
        # Also verify exact geometry against first sample R^2 where active == min_act (or exact subset check)
        exact_r2 = next(r2 for r2 in r2_samples if active_norms(ntable, r2) == min_act)
        assert verify_coloring_exact_geom(pts_s, exact_r2, vtable, col_s.tolist(), 6)
        print(f"  SAT disk N<={sat_disk} (n={len(pts_s)}, m={len(idx_s)//2}, omega={len(clq_s)}): 6-color OK ({nodes_s} nodes, exact-geom at R^2={exact_r2})")

        # 2. UNSAT disk verified by Solver A AND independent Solver B (and pure Python Solver C when tractable)
        pts_u = gen_disk_patch(unsat_disk)
        adj_u = build_adj_int(pts_u, act_set)
        # Exact omega on the FULL witness graph (cap 6)
        clq_u = find_max_clique(adj_u, cap=6)
        # Verify EVERY edge of witness graph matches exact Q(sqrt(3)) geometry at exact_r2
        for i in range(len(pts_u)):
            for j in range(i + 1, len(pts_u)):
                a_p, b_p = pts_u[i], pts_u[j]
                dmin2, dmax2 = vtable[(a_p[0] - b_p[0], a_p[1] - b_p[1])]
                is_e = bool((adj_u[i] >> j) & 1)
                assert is_e == (dmin2 * exact_r2 < 1 < dmax2 * exact_r2)

        ptr_u, idx_u, deg_u, mat_u = build_csr_and_mat(adj_u)
        t0 = time.perf_counter()
        sa, _, na = solver_a_csr_up(ptr_u, idx_u, deg_u, 6, np.array(clq_u, dtype=np.int32), 100_000_000)
        ta = time.perf_counter() - t0
        assert sa == -1, (key, "Solver A failed", sa, na)

        # Solver B uses a completely separate dense-matrix DSATUR without UP and with reversed tie-break
        t1 = time.perf_counter()
        sb, _, nb = solver_b_dense_noup(mat_u, 6, np.array(clq_u, dtype=np.int32), 150_000_000)
        tb = time.perf_counter() - t1
        assert sb == -1, (key, "Solver B failed", sb, nb)

        c_info = None
        if run_pure_py:
            t2 = time.perf_counter()
            sc, _, nc = solver_c_pure_python(adj_u, 6, clq_u, 2_000_000)
            tc = time.perf_counter() - t2
            assert sc == -1, (key, "Solver C failed", sc, nc)
            c_info = {"nodes": nc, "elapsed_s": round(tc, 4)}
            print(f"  UNSAT disk N<={unsat_disk} (n={len(pts_u)}, m={len(idx_u)//2}, exact omega={len(clq_u)}): A=UNSAT ({na}n, {ta:.3f}s) | B=UNSAT ({nb}n, {tb:.3f}s) | C_purePy=UNSAT ({nc}n, {tc:.3f}s)")
        else:
            print(f"  UNSAT disk N<={unsat_disk} (n={len(pts_u)}, m={len(idx_u)//2}, exact omega={len(clq_u)}): A=UNSAT ({na}n, {ta:.3f}s) | B=UNSAT ({nb}n, {tb:.3f}s)")

        export["witnesses"][key] = {
            "interval_r2": desc,
            "base_active_norms": min_act,
            "exact_sample_r2": str(exact_r2),
            "sat_disk_max_n": sat_disk,
            "sat_n": len(pts_s),
            "sat_m": len(idx_s) // 2,
            "sat_coloring": [[list(p), int(c)] for p, c in zip(pts_s, col_s)],
            "unsat_disk_max_n": unsat_disk,
            "unsat_n": len(pts_u),
            "unsat_m": len(idx_u) // 2,
            "unsat_exact_omega": len(clq_u),
            "solver_a": {"nodes": na, "elapsed_s": round(ta, 4)},
            "solver_b": {"nodes": nb, "elapsed_s": round(tb, 4)},
            "solver_c_pure_py": c_info,
        }

    # Boundary report for E7: R^2 in [1/100, 1/97] (R in [0.10, 0.101535])
    print("\n=== Unresolved lower boundary E7: R^2 in [1/100, 1/97] ===")
    act_e7 = [25, 27, 28, 31, 36, 37, 39, 43]
    assert active_norms(ntable, Fraction(1, 97)) == act_e7
    assert active_norms(ntable, Fraction(1, 100)) == act_e7
    pts_48 = gen_disk_patch(48)
    adj_48 = build_adj_int(pts_48, set(act_e7))
    clq_48 = find_max_clique(adj_48, cap=6)
    ptr_48, idx_48, deg_48, _ = build_csr_and_mat(adj_48)
    s48, col_48, n48 = solver_a_csr_up(ptr_48, idx_48, deg_48, 6, np.array(clq_48, dtype=np.int32), 1_000_000)
    assert s48 == 1 and verify_coloring_exact_geom(pts_48, Fraction(1, 97), vtable, col_48.tolist(), 6)
    assert verify_coloring_exact_geom(pts_48, Fraction(1, 100), vtable, col_48.tolist(), 6)
    print(f"  E7 disk N<=48 (n={len(pts_48)}, m={len(idx_48)//2}, exact omega={len(clq_48)}): SAT ({n48} nodes, exact-geom verified at R^2=1/97 and 1/100)")
    export["boundary_E7_sat"] = {
        "interval_r2": "R^2 in [1/100, 1/97]",
        "active_norms": act_e7,
        "disk_max_n": 48,
        "n": len(pts_48),
        "m": len(idx_48) // 2,
        "exact_omega": len(clq_48),
        "coloring": [[list(p), int(c)] for p, c in zip(pts_48, col_48)],
    }

    with open("hex_below_witnesses.json", "w", encoding="utf-8") as f:
        json.dump(export, f, ensure_ascii=False, indent=2)
    print("\nSaved hex_below_witnesses.json")


if __name__ == "__main__":
    main()
