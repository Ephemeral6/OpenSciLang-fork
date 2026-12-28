"""Independent symmetry-blocked sparse ED for the spin-1/2 J1-J2 torus.

Conventions:
- N = Lx * Ly, site index i = x + Lx * y (0 <= x < Lx, 0 <= y < Ly).
- J1 bonds: displacements (1, 0), (0, 1) mod (Lx, Ly).
- J2 bonds: displacements (1, 1), (1, -1) mod (Lx, Ly).
- H(g) = H1 + g * H2, where H_a = sum_{<i,j>_a} S_i . S_j, S = sigma / 2, hbar = 1.
- Compactified parameter u = g / (1 + g), K(u) = (1 - u) * H1 + u * H2 = H(g) / (1 + g).
- Symmetry blocks in S^z_tot = 0: translations T_{rx,ry} (momentum k) and spin flip Z.
- Optional reflection parity splitting (sigma_x, sigma_y) on high-symmetry momenta.
"""

from __future__ import annotations

import math
import time
import numpy as np
from numba import njit, prange
from scipy import sparse
from scipy.sparse.linalg import eigsh


def build_bonds(lx: int, ly: int, allow_wrap_dedup: bool = False) -> tuple[np.ndarray, np.ndarray]:
    """Generate J1 and J2 undirected bond lists and cross-check by min-image distance."""
    def idx(x: int, y: int) -> int:
        return (x % lx) + lx * (y % ly)

    def from_disps(disps: list[tuple[int, int]]) -> list[tuple[int, int]]:
        bonds = []
        seen = set()
        for y in range(ly):
            for x in range(lx):
                i = idx(x, y)
                for dx, dy in disps:
                    j = idx(x + dx, y + dy)
                    if i == j:
                        raise ValueError(f"Self-bond on {lx}x{ly}")
                    pair = (i, j) if i < j else (j, i)
                    if pair in seen:
                        if allow_wrap_dedup:
                            continue
                        raise ValueError(f"Duplicate bond {pair} on {lx}x{ly}")
                    seen.add(pair)
                    bonds.append(pair)
        bonds.sort()
        return bonds

    b1 = from_disps([(1, 0), (0, 1)])
    b2 = from_disps([(1, 1), (1, -1)])

    # Cross-check against minimum-image squared Euclidean distance for all i < j
    n = lx * ly
    d1_check, d2_check = [], []
    for i in range(n):
        xi, yi = i % lx, i // lx
        for j in range(i + 1, n):
            xj, yj = j % lx, j // lx
            dx = abs(xi - xj)
            dx = min(dx, lx - dx)
            dy = abs(yi - yj)
            dy = min(dy, ly - dy)
            r2 = dx * dx + dy * dy
            if r2 == 1:
                d1_check.append((i, j))
            elif r2 == 2:
                d2_check.append((i, j))

    # Note: for Lx=2 or Ly=2, wrapping causes fewer unique pairs than 2N.
    # For Lx, Ly >= 3, b1 == d1_check and b2 == d2_check strictly.
    if lx >= 3 and ly >= 3:
        assert b1 == d1_check, f"J1 mismatch on {lx}x{ly}"
        assert b2 == d2_check, f"J2 mismatch on {lx}x{ly}"
        assert len(b1) == n * 2 and len(b2) == n * 2
    return np.array(b1, dtype=np.int32), np.array(b2, dtype=np.int32)


def make_translation_lut(lx: int, ly: int) -> np.ndarray:
    """Create byte-chunk lookup table to apply translations T_{rx,ry} in O(1)."""
    n = lx * ly
    assert n <= 24
    n_trans = lx * ly
    lut = np.zeros((n_trans, 3, 256), dtype=np.uint32)
    for ry in range(ly):
        for rx in range(lx):
            t = rx + lx * ry
            perm = np.empty(n, dtype=np.int32)
            for y in range(ly):
                for x in range(lx):
                    src = x + lx * y
                    dst = ((x + rx) % lx) + lx * ((y + ry) % ly)
                    perm[src] = dst
            for chunk in range(3):
                base = chunk * 8
                if base >= n:
                    continue
                for bval in range(256):
                    out = np.uint32(0)
                    for bit in range(8):
                        src = base + bit
                        if src < n and ((bval >> bit) & 1):
                            out |= np.uint32(1) << perm[src]
                    lut[t, chunk, bval] = out
    return lut


def make_site_perm_lut(perm: np.ndarray, n: int) -> np.ndarray:
    """Create byte-chunk lookup table for an arbitrary site permutation."""
    lut = np.zeros((3, 256), dtype=np.uint32)
    for chunk in range(3):
        base = chunk * 8
        if base >= n:
            continue
        for bval in range(256):
            out = np.uint32(0)
            for bit in range(8):
                src = base + bit
                if src < n and ((bval >> bit) & 1):
                    out |= np.uint32(1) << perm[src]
            lut[chunk, bval] = out
    return lut


def make_reflection_perms(lx: int, ly: int) -> tuple[np.ndarray, np.ndarray]:
    """Reflections sigma_x: x -> -x mod Lx, sigma_y: y -> -y mod Ly (center site 0)."""
    n = lx * ly
    px = np.empty(n, dtype=np.int32)
    py = np.empty(n, dtype=np.int32)
    for y in range(ly):
        for x in range(lx):
            s = x + lx * y
            px[s] = ((-x) % lx) + lx * y
            py[s] = x + lx * ((-y) % ly)
    return px, py


def irreducible_momenta(lx: int, ly: int) -> list[tuple[int, int, int]]:
    """Return list of (mx, my, star_size) under sigma_x and sigma_y reflections."""
    seen = set()
    reps = []
    for mx in range(lx):
        for my in range(ly):
            if (mx, my) in seen:
                continue
            orbit = {
                (mx, my),
                ((-mx) % lx, my),
                (mx, (-my) % ly),
                ((-mx) % lx, (-my) % ly),
            }
            seen.update(orbit)
            # Choose canonical small representative
            rep = min(orbit)
            reps.append((rep[0], rep[1], len(orbit)))
    reps.sort()
    assert sum(w for _, _, w in reps) == lx * ly
    return reps


def generate_sz0_states(n: int) -> np.ndarray:
    """Generate all n-bit integers with popcount n//2 in strictly ascending order."""
    assert n % 2 == 0
    k = n // 2
    total = math.comb(n, k)
    states = np.empty(total, dtype=np.uint32)
    _fill_gosper(states, n, k)
    return states


@njit
def _fill_gosper(states: np.ndarray, n: int, k: int) -> None:
    s = (1 << k) - 1
    limit = 1 << n
    idx = 0
    while s < limit:
        states[idx] = s
        idx += 1
        c = s & -s
        r = s + c
        s = (((r ^ s) >> 2) // c) | r


@njit
def _apply_trans(s: np.uint32, t: int, lut: np.ndarray) -> np.uint32:
    return (
        lut[t, 0, s & np.uint32(0xFF)]
        | lut[t, 1, (s >> np.uint32(8)) & np.uint32(0xFF)]
        | lut[t, 2, (s >> np.uint32(16)) & np.uint32(0xFF)]
    )


@njit
def _apply_perm(s: np.uint32, lut: np.ndarray) -> np.uint32:
    return (
        lut[0, s & np.uint32(0xFF)]
        | lut[1, (s >> np.uint32(8)) & np.uint32(0xFF)]
        | lut[2, (s >> np.uint32(16)) & np.uint32(0xFF)]
    )


@njit
def _canonicalize_kz(
    s: np.uint32, mask: np.uint32, n_trans: int, lut: np.ndarray
) -> tuple[np.uint32, int, int]:
    """Find min_g g(s), returning (rep, best_t, best_f) such that Z^best_f T_{best_t} s = rep."""
    best = s
    best_t = 0
    best_f = 0
    for t in range(n_trans):
        st = _apply_trans(s, t, lut)
        if st < best:
            best = st
            best_t = t
            best_f = 0
        sf = st ^ mask
        if sf < best:
            best = sf
            best_t = t
            best_f = 1
    return best, best_t, best_f


@njit(parallel=True)
def enumerate_orbits(
    states: np.ndarray, mask: np.uint32, n_trans: int, lut: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return all unique orbit representatives and their stabilizers encoded as bitmasks."""
    total = states.shape[0]
    is_rep = np.zeros(total, dtype=np.uint8)
    for idx in prange(total):
        s = states[idx]
        ok = True
        for t in range(n_trans):
            st = _apply_trans(s, t, lut)
            if st < s:
                ok = False
                break
            if (st ^ mask) < s:
                ok = False
                break
        if ok:
            is_rep[idx] = 1

    count = 0
    for idx in range(total):
        count += is_rep[idx]

    orbits = np.empty(count, dtype=np.uint32)
    stab_t = np.zeros(count, dtype=np.uint32)  # bit t set if T_t(s) == s
    stab_f = np.zeros(count, dtype=np.uint32)  # bit t set if Z*T_t(s) == s
    pos = 0
    for idx in range(total):
        if is_rep[idx]:
            orbits[pos] = states[idx]
            pos += 1

    for i in prange(count):
        s = orbits[i]
        mt = np.uint32(0)
        mf = np.uint32(0)
        for t in range(n_trans):
            st = _apply_trans(s, t, lut)
            if st == s:
                mt |= np.uint32(1) << t
            if (st ^ mask) == s:
                mf |= np.uint32(1) << t
        stab_t[i] = mt
        stab_f[i] = mf

    return orbits, stab_t, stab_f


def filter_block_kz(
    orbits: np.ndarray,
    stab_t: np.ndarray,
    stab_f: np.ndarray,
    chi_t: np.ndarray,
    z: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Select compatible orbit representatives and return (reps, orb_sizes)."""
    n_trans = chi_t.shape[0]
    g_size = 2 * n_trans
    reps, sizes = _filter_kz_numba(orbits, stab_t, stab_f, chi_t, z, n_trans, g_size)
    return reps, sizes


@njit
def _filter_kz_numba(
    orbits: np.ndarray,
    stab_t: np.ndarray,
    stab_f: np.ndarray,
    chi_t: np.ndarray,
    z: int,
    n_trans: int,
    g_size: int,
) -> tuple[np.ndarray, np.ndarray]:
    m = orbits.shape[0]
    keep = np.zeros(m, dtype=np.uint8)
    orb_size = np.zeros(m, dtype=np.int32)
    zf = float(z)
    for i in range(m):
        mt = stab_t[i]
        mf = stab_f[i]
        s_real = 0.0
        s_imag = 0.0
        stab_sz = 0
        for t in range(n_trans):
            if (mt >> t) & np.uint32(1):
                s_real += chi_t[t].real
                s_imag += chi_t[t].imag
                stab_sz += 1
            if (mf >> t) & np.uint32(1):
                s_real += zf * chi_t[t].real
                s_imag += zf * chi_t[t].imag
                stab_sz += 1
        if abs(s_real - stab_sz) < 1e-9 and abs(s_imag) < 1e-9:
            keep[i] = 1
            orb_size[i] = g_size // stab_sz
    cnt = 0
    for i in range(m):
        cnt += keep[i]
    reps = np.empty(cnt, dtype=np.uint32)
    sizes = np.empty(cnt, dtype=np.int32)
    pos = 0
    for i in range(m):
        if keep[i]:
            reps[pos] = orbits[i]
            sizes[pos] = orb_size[i]
            pos += 1
    return reps, sizes


@njit
def _bsearch(arr: np.ndarray, val: np.uint32) -> int:
    lo = 0
    hi = arr.shape[0] - 1
    while lo <= hi:
        mid = (lo + hi) >> 1
        v = arr[mid]
        if v == val:
            return mid
        elif v < val:
            lo = mid + 1
        else:
            hi = mid - 1
    return -1


@njit(parallel=True)
def _build_coo_for_bonds(
    reps: np.ndarray,
    sizes: np.ndarray,
    bonds: np.ndarray,
    mask: np.uint32,
    n_trans: int,
    lut: np.ndarray,
    chi_t: np.ndarray,
    z: int,
    use_real: bool,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Build COO (rows, cols, data) for H_bonds in the (k, Z) basis."""
    dim = reps.shape[0]
    nb = bonds.shape[0]
    sqrt_sz = np.sqrt(sizes.astype(np.float64))
    zf = float(z)
    # Count exact number of entries first (upper bound dim * (1 + nb))
    counts = np.empty(dim, dtype=np.int32)
    for a in prange(dim):
        s = reps[a]
        c = 1  # diagonal
        for bi in range(nb):
            i = bonds[bi, 0]
            j = bonds[bi, 1]
            bi_val = (s >> i) & np.uint32(1)
            bj_val = (s >> j) & np.uint32(1)
            if bi_val != bj_val:
                c += 1
        counts[a] = c

    offsets = np.empty(dim + 1, dtype=np.int64)
    offsets[0] = 0
    for a in range(dim):
        offsets[a + 1] = offsets[a] + counts[a]
    nnz_max = offsets[dim]

    rows = np.empty(nnz_max, dtype=np.int32)
    cols = np.empty(nnz_max, dtype=np.int32)
    data = np.empty(nnz_max, dtype=np.complex128)

    for a in prange(dim):
        s = reps[a]
        sa = sqrt_sz[a]
        pos = offsets[a]
        diag = 0.0
        for bi in range(nb):
            i = bonds[bi, 0]
            j = bonds[bi, 1]
            bi_val = (s >> i) & np.uint32(1)
            bj_val = (s >> j) & np.uint32(1)
            if bi_val == bj_val:
                diag += 0.25
            else:
                diag -= 0.25
                s_flip = s ^ (np.uint32(1) << i) ^ (np.uint32(1) << j)
                rep, bt, bf = _canonicalize_kz(s_flip, mask, n_trans, lut)
                b = _bsearch(reps, rep)
                if b >= 0:
                    phase = np.conj(chi_t[bt])
                    if bf == 1:
                        phase *= zf
                    val = 0.5 * phase * (sa / sqrt_sz[b])
                    rows[pos] = b
                    cols[pos] = a
                    data[pos] = val
                    pos += 1
                else:
                    rows[pos] = -1
                    cols[pos] = -1
                    data[pos] = 0.0
                    pos += 1
        rows[pos] = a
        cols[pos] = a
        data[pos] = diag
        pos += 1

    # Filter out skipped entries (where b < 0, incompatible orbits)
    keep = 0
    for k in range(nnz_max):
        if rows[k] >= 0:
            keep += 1
    out_r = np.empty(keep, dtype=np.int32)
    out_c = np.empty(keep, dtype=np.int32)
    out_d = np.empty(keep, dtype=np.complex128)
    p = 0
    for k in range(nnz_max):
        if rows[k] >= 0:
            out_r[p] = rows[k]
            out_c[p] = cols[k]
            out_d[p] = data[k]
            p += 1
    return out_r, out_c, out_d


def build_block_matrices(
    reps: np.ndarray,
    sizes: np.ndarray,
    b1: np.ndarray,
    b2: np.ndarray,
    lx: int,
    ly: int,
    lut: np.ndarray,
    mx: int,
    my: int,
    z: int,
) -> tuple[sparse.csr_matrix, sparse.csr_matrix, bool]:
    """Build CSR matrices H1 and H2 in the (k=(mx,my), Z=z) block."""
    n = lx * ly
    n_trans = n
    mask = np.uint32((1 << n) - 1)
    chi_t = np.empty(n_trans, dtype=np.complex128)
    for ry in range(ly):
        for rx in range(lx):
            t = rx + lx * ry
            ang = -2.0 * math.pi * (mx * rx / lx + my * ry / ly)
            chi_t[t] = complex(math.cos(ang), math.sin(ang))
    is_real = (2 * mx) % lx == 0 and (2 * my) % ly == 0
    dim = len(reps)
    if dim == 0:
        dt = np.float64 if is_real else np.complex128
        empty = sparse.csr_matrix((0, 0), dtype=dt)
        return empty, empty.copy(), is_real

    r1, c1, d1 = _build_coo_for_bonds(reps, sizes, b1, mask, n_trans, lut, chi_t, z, is_real)
    r2, c2, d2 = _build_coo_for_bonds(reps, sizes, b2, mask, n_trans, lut, chi_t, z, is_real)
    if is_real:
        assert np.max(np.abs(d1.imag)) < 1e-12
        assert np.max(np.abs(d2.imag)) < 1e-12
        h1 = sparse.coo_matrix((d1.real.copy(), (r1, c1)), shape=(dim, dim)).tocsr()
        h2 = sparse.coo_matrix((d2.real.copy(), (r2, c2)), shape=(dim, dim)).tocsr()
    else:
        h1 = sparse.coo_matrix((d1, (r1, c1)), shape=(dim, dim)).tocsr()
        h2 = sparse.coo_matrix((d2, (r2, c2)), shape=(dim, dim)).tocsr()
    h1.sum_duplicates()
    h2.sum_duplicates()
    return h1, h2, is_real


@njit(parallel=True)
def _compute_s2_expect_numba(
    vecs: np.ndarray,
    reps: np.ndarray,
    sizes: np.ndarray,
    n: int,
    mask: np.uint32,
    n_trans: int,
    lut: np.ndarray,
    chi_t: np.ndarray,
    z: int,
) -> np.ndarray:
    """Compute <v|S^2|v> for each column v in vecs (shape dim x k)."""
    dim = reps.shape[0]
    k = vecs.shape[1]
    sqrt_sz = np.sqrt(sizes.astype(np.float64))
    zf = float(z)
    acc = np.zeros((k, dim), dtype=np.float64)
    for a in prange(dim):
        s = reps[a]
        sa = sqrt_sz[a]
        for i in range(n):
            bi_val = (s >> i) & np.uint32(1)
            for j in range(i + 1, n):
                bj_val = (s >> j) & np.uint32(1)
                if bi_val != bj_val:
                    s_flip = s ^ (np.uint32(1) << i) ^ (np.uint32(1) << j)
                    rep, bt, bf = _canonicalize_kz(s_flip, mask, n_trans, lut)
                    b = _bsearch(reps, rep)
                    if b >= 0:
                        phase = np.conj(chi_t[bt])
                        if bf == 1:
                            phase *= zf
                        elem = phase * (sa / sqrt_sz[b])
                        for col in range(k):
                            val = np.conj(vecs[b, col]) * elem * vecs[a, col]
                            acc[col, a] += val.real
    out = np.empty(k, dtype=np.float64)
    base = 0.5 * n
    for col in range(k):
        tot = base
        for a in range(dim):
            tot += acc[col, a]
        out[col] = tot
    return out


def compute_s2_expect(
    vecs: np.ndarray,
    reps: np.ndarray,
    sizes: np.ndarray,
    lx: int,
    ly: int,
    lut: np.ndarray,
    mx: int,
    my: int,
    z: int,
) -> np.ndarray:
    n = lx * ly
    mask = np.uint32((1 << n) - 1)
    chi_t = np.empty(n, dtype=np.complex128)
    for ry in range(ly):
        for rx in range(lx):
            t = rx + lx * ry
            ang = -2.0 * math.pi * (mx * rx / lx + my * ry / ly)
            chi_t[t] = complex(math.cos(ang), math.sin(ang))
    v = np.ascontiguousarray(vecs, dtype=np.complex128)
    if v.ndim == 1:
        v = v[:, None]
    return _compute_s2_expect_numba(v, reps, sizes, n, mask, n, lut, chi_t, z)


@njit
def _canonicalize_t(s: np.uint32, n_trans: int, lut: np.ndarray) -> tuple[np.uint32, int, int]:
    """Find min_t T_t(s), returning (rep, best_t, stab_sz)."""
    best = s
    best_t = 0
    stab_sz = 0
    for t in range(n_trans):
        st = _apply_trans(s, t, lut)
        if st == s:
            stab_sz += 1
        if st < best:
            best = st
            best_t = t
    return best, best_t, stab_sz


@njit
def _t_compatible_and_size(s: np.uint32, n_trans: int, lut: np.ndarray, chi_t: np.ndarray) -> int:
    """Return R_s^(T) = n_trans / |stab_T(s)| if s is compatible with chi_t, else 0."""
    sr = 0.0
    si = 0.0
    stab_sz = 0
    for t in range(n_trans):
        if _apply_trans(s, t, lut) == s:
            sr += chi_t[t].real
            si += chi_t[t].imag
            stab_sz += 1
    if abs(sr - stab_sz) < 1e-9 and abs(si) < 1e-9:
        return n_trans // stab_sz
    return 0


@njit
def _splus_norm2_numba(
    vecs: np.ndarray,
    reps: np.ndarray,
    sizes: np.ndarray,
    n: int,
    mask: np.uint32,
    n_trans: int,
    lut: np.ndarray,
    chi_t: np.ndarray,
    z: int,
) -> np.ndarray:
    """Exact <v|S^2|v> = ||S^+ v||^2 on S^z=0 using translation-only S^z=+1 hash accumulation.

    For each basis state |a; k, z> (only 12 bits set -> 12 flips in a and 12 in Za),
    accumulates <b; k | S^+ | v> into an open-addressing hash table keyed by
    translation-canonical S^z=+1 representatives b. Zero approximation, ~10-20x faster
    than summing all N(N-1)/2 = 276 pairs on N=24.
    """
    dim = reps.shape[0]
    k = vecs.shape[1]
    zf = float(z)
    # Precompute open-addressing hash table size (load factor <= 0.5 for ~1.35M unique keys)
    # On 4x6, total S^z=+1 T-orbits <= C(24,13)/24 = 104,006... wait: <= 104,006 unique reps!
    # Use 2^20 = 1,048,576 slots (~24 MB) for virtually zero collisions.
    cap = 1 << 20
    hmask = np.uint64(cap - 1)
    keys = np.full(cap, np.uint32(0xFFFFFFFF), dtype=np.uint32)
    rb_arr = np.zeros(cap, dtype=np.int32)
    vals = np.zeros((cap, k), dtype=np.complex128)

    for a in range(dim):
        s = reps[a]
        ra = float(sizes[a])
        # Determine T-orbit size of s and whether Z*s is in the same T-orbit
        sz = s ^ mask
        same_t_orb = False
        rt_stab = 0
        for t in range(n_trans):
            st = _apply_trans(s, t, lut)
            if st == s:
                rt_stab += 1
            if st == sz:
                same_t_orb = True
        ra_t = float(n_trans // rt_stab)
        pref = ra_t / math.sqrt(ra)

        # Two branches: s (factor +1) and Z*s (factor z, only if not in same T-orbit)
        n_branch = 1 if same_t_orb else 2
        for br in range(n_branch):
            cur = s if br == 0 else sz
            bfac = 1.0 if br == 0 else zf
            for i in range(n):
                if ((cur >> i) & np.uint32(1)) == np.uint32(0):
                    sp = cur | (np.uint32(1) << i)
                    rep, bt, stab_b = _canonicalize_t(sp, n_trans, lut)
                    # Insert/lookup in hash table
                    h = (np.int64(rep) * np.int64(2654435761)) & np.int64(cap - 1)
                    slot = h
                    while True:
                        ky = keys[slot]
                        if ky == rep:
                            rb = rb_arr[slot]
                            break
                        if ky == np.uint32(0xFFFFFFFF):
                            keys[slot] = rep
                            rb = _t_compatible_and_size(rep, n_trans, lut, chi_t)
                            rb_arr[slot] = rb
                            break
                        slot = (slot + 1) & np.int64(cap - 1)
                    if rb > 0:
                        elem = (pref * bfac / math.sqrt(float(rb))) * np.conj(chi_t[bt])
                        for col in range(k):
                            vals[slot, col] += elem * vecs[a, col]

    out = np.zeros(k, dtype=np.float64)
    for slot in range(cap):
        if keys[slot] != np.uint32(0xFFFFFFFF) and rb_arr[slot] > 0:
            for col in range(k):
                v = vals[slot, col]
                out[col] += v.real * v.real + v.imag * v.imag
    return out


def compute_s2_expect_fast(
    vecs: np.ndarray,
    reps: np.ndarray,
    sizes: np.ndarray,
    lx: int,
    ly: int,
    lut: np.ndarray,
    mx: int,
    my: int,
    z: int,
) -> np.ndarray:
    """Exact <v|S^2|v> = ||S^+ v||^2 using translation-only S^z=+1 accumulation."""
    n = lx * ly
    mask = np.uint32((1 << n) - 1)
    chi_t = np.empty(n, dtype=np.complex128)
    for ry in range(ly):
        for rx in range(lx):
            t = rx + lx * ry
            ang = -2.0 * math.pi * (mx * rx / lx + my * ry / ly)
            chi_t[t] = complex(math.cos(ang), math.sin(ang))
    v = np.ascontiguousarray(vecs, dtype=np.complex128)
    if v.ndim == 1:
        v = v[:, None]
    return _splus_norm2_numba(v, reps, sizes, n, mask, n, lut, chi_t, z)


@njit(parallel=True)
def _compute_perm_expect_numba(
    vecs: np.ndarray,
    reps: np.ndarray,
    sizes: np.ndarray,
    mask: np.uint32,
    n_trans: int,
    lut: np.ndarray,
    perm_lut: np.ndarray,
    chi_t: np.ndarray,
    z: int,
) -> np.ndarray:
    dim = reps.shape[0]
    k = vecs.shape[1]
    sqrt_sz = np.sqrt(sizes.astype(np.float64))
    zf = float(z)
    acc = np.zeros((k, dim), dtype=np.complex128)
    for a in prange(dim):
        s = reps[a]
        sa = sqrt_sz[a]
        sp = _apply_perm(s, perm_lut)
        rep, bt, bf = _canonicalize_kz(sp, mask, n_trans, lut)
        b = _bsearch(reps, rep)
        if b >= 0:
            phase = np.conj(chi_t[bt])
            if bf == 1:
                phase *= zf
            elem = phase * (sa / sqrt_sz[b])
            for col in range(k):
                acc[col, a] = np.conj(vecs[b, col]) * elem * vecs[a, col]
    out = np.zeros(k, dtype=np.complex128)
    for col in range(k):
        tot = 0.0 + 0.0j
        for a in range(dim):
            tot += acc[col, a]
        out[col] = tot
    return out


def compute_perm_expect(
    vecs: np.ndarray,
    reps: np.ndarray,
    sizes: np.ndarray,
    lx: int,
    ly: int,
    lut: np.ndarray,
    perm_lut: np.ndarray,
    mx: int,
    my: int,
    z: int,
) -> np.ndarray:
    n = lx * ly
    mask = np.uint32((1 << n) - 1)
    chi_t = np.empty(n, dtype=np.complex128)
    for ry in range(ly):
        for rx in range(lx):
            t = rx + lx * ry
            ang = -2.0 * math.pi * (mx * rx / lx + my * ry / ly)
            chi_t[t] = complex(math.cos(ang), math.sin(ang))
    v = np.ascontiguousarray(vecs, dtype=np.complex128)
    if v.ndim == 1:
        v = v[:, None]
    return _compute_perm_expect_numba(v, reps, sizes, mask, n, lut, perm_lut, chi_t, z)


def build_parity_operator(
    reps: np.ndarray,
    sizes: np.ndarray,
    lx: int,
    ly: int,
    lut: np.ndarray,
    perm_lut: np.ndarray,
    mx: int,
    my: int,
    z: int,
) -> sparse.csr_matrix:
    """Build exact reflection operator matrix in a (k, Z) block that preserves k."""
    n = lx * ly
    mask = np.uint32((1 << n) - 1)
    chi_t = np.empty(n, dtype=np.complex128)
    for ry in range(ly):
        for rx in range(lx):
            t = rx + lx * ry
            ang = -2.0 * math.pi * (mx * rx / lx + my * ry / ly)
            chi_t[t] = complex(math.cos(ang), math.sin(ang))
    rows, cols, data = _build_perm_coo(reps, sizes, mask, n, lut, perm_lut, chi_t, z)
    if np.any(rows < 0):
        raise RuntimeError("Permutation mapped out of symmetry block")
    dim = len(reps)
    is_real = (2 * mx) % lx == 0 and (2 * my) % ly == 0
    if is_real:
        assert np.max(np.abs(data.imag)) < 1e-12
        return sparse.coo_matrix((data.real.copy(), (rows, cols)), shape=(dim, dim)).tocsr()
    return sparse.coo_matrix((data, (rows, cols)), shape=(dim, dim)).tocsr()


@njit(parallel=True)
def _build_perm_coo(
    reps: np.ndarray,
    sizes: np.ndarray,
    mask: np.uint32,
    n_trans: int,
    lut: np.ndarray,
    perm_lut: np.ndarray,
    chi_t: np.ndarray,
    z: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    dim = reps.shape[0]
    sqrt_sz = np.sqrt(sizes.astype(np.float64))
    zf = float(z)
    rows = np.empty(dim, dtype=np.int32)
    cols = np.empty(dim, dtype=np.int32)
    data = np.empty(dim, dtype=np.complex128)
    for a in prange(dim):
        s = reps[a]
        sp = _apply_perm(s, perm_lut)
        rep, bt, bf = _canonicalize_kz(sp, mask, n_trans, lut)
        b = _bsearch(reps, rep)
        rows[a] = b
        cols[a] = a
        if b >= 0:
            phase = np.conj(chi_t[bt])
            if bf == 1:
                phase *= zf
            data[a] = phase * (sqrt_sz[a] / sqrt_sz[b])
        else:
            data[a] = 0.0
    return rows, cols, data


def build_parity_projector_basis(
    sx: sparse.csr_matrix, sy: sparse.csr_matrix, px: int, py: int
) -> sparse.csr_matrix:
    """Build orthonormal basis matrix Q (dim x subdim) for (sigma_x=px, sigma_y=py) subblock.

    Valid when sx^2 = sy^2 = I, sx = sx^H, sy = sy^H, [sx, sy] = 0, and entries are
    signed permutations (monomial matrices with entries in {+1, -1}).
    """
    dim = sx.shape[0]
    sx_c = sx.tocsr()
    sy_c = sy.tocsr()
    assert np.allclose((sx_c @ sy_c - sy_c @ sx_c).data, 0.0, atol=1e-12)
    # Extract permutation & sign for each column
    sx_col = np.empty(dim, dtype=np.int32)
    sx_sgn = np.empty(dim, dtype=np.float64)
    sy_col = np.empty(dim, dtype=np.int32)
    sy_sgn = np.empty(dim, dtype=np.float64)
    sx_csc = sx_c.tocsc()
    sy_csc = sy_c.tocsc()
    for a in range(dim):
        assert sx_csc.indptr[a + 1] - sx_csc.indptr[a] == 1
        sx_col[a] = sx_csc.indices[sx_csc.indptr[a]]
        sx_sgn[a] = float(np.real(sx_csc.data[sx_csc.indptr[a]]))
        assert sy_csc.indptr[a + 1] - sy_csc.indptr[a] == 1
        sy_col[a] = sy_csc.indices[sy_csc.indptr[a]]
        sy_sgn[a] = float(np.real(sy_csc.data[sy_csc.indptr[a]]))

    visited = np.zeros(dim, dtype=np.uint8)
    rows, cols, data = [], [], []
    col_idx = 0
    for a in range(dim):
        if visited[a]:
            continue
        # Generate orbit under {I, sx, sy, sxsy}
        members: dict[int, float] = {}
        ok = True
        for ox, fx in [(0, 1.0), (1, float(px))]:
            for oy, fy in [(0, 1.0), (1, float(py))]:
                cur = a
                sgn = 1.0
                if ox:
                    sgn *= sx_sgn[cur]
                    cur = int(sx_col[cur])
                if oy:
                    sgn *= sy_sgn[cur]
                    cur = int(sy_col[cur])
                coeff = fx * fy * sgn
                if cur in members:
                    if abs(members[cur] - coeff) > 1e-9:
                        ok = False
                else:
                    members[cur] = coeff
        for m in members:
            visited[m] = 1
        if ok:
            norm = math.sqrt(len(members))
            for m, c in members.items():
                rows.append(m)
                cols.append(col_idx)
                data.append(c / norm)
            col_idx += 1
    return sparse.coo_matrix((np.array(data), (np.array(rows), np.array(cols))), shape=(dim, col_idx)).tocsr()


def s2_to_spin(s2: float) -> tuple[int | None, float]:
    """Infer integer S from <S^2> = S(S+1) and return (S, error)."""
    if s2 < -1e-6:
        return None, abs(s2)
    s_est = 0.5 * (-1.0 + math.sqrt(max(0.0, 1.0 + 4.0 * s2)))
    s_int = int(round(s_est))
    err = abs(s2 - s_int * (s_int + 1))
    return s_int, err


def herm_err(mat: sparse.spmatrix) -> float:
    diff = mat - mat.getH()
    if diff.nnz == 0:
        return 0.0
    return float(np.max(np.abs(diff.data)))


@njit(parallel=True)
def _matvec_full_sz0_numba(
    x: np.ndarray,
    y: np.ndarray,
    states: np.ndarray,
    b1: np.ndarray,
    b2: np.ndarray,
    w1: float,
    w2: float,
) -> None:
    """Matrix-free full S^z=0 matvec without any translation/spin-flip symmetry."""
    dim = states.shape[0]
    nb1 = b1.shape[0]
    nb2 = b2.shape[0]
    for a in prange(dim):
        s = states[a]
        xa = x[a]
        acc = 0.0
        diag = 0.0
        for bi in range(nb1):
            i = b1[bi, 0]
            j = b1[bi, 1]
            bi_val = (s >> i) & np.uint32(1)
            bj_val = (s >> j) & np.uint32(1)
            if bi_val == bj_val:
                diag += 0.25 * w1
            else:
                diag -= 0.25 * w1
                s_flip = s ^ (np.uint32(1) << i) ^ (np.uint32(1) << j)
                b = _bsearch(states, s_flip)
                acc += 0.5 * w1 * x[b]
        for bi in range(nb2):
            i = b2[bi, 0]
            j = b2[bi, 1]
            bi_val = (s >> i) & np.uint32(1)
            bj_val = (s >> j) & np.uint32(1)
            if bi_val == bj_val:
                diag += 0.25 * w2
            else:
                diag -= 0.25 * w2
                s_flip = s ^ (np.uint32(1) << i) ^ (np.uint32(1) << j)
                b = _bsearch(states, s_flip)
                acc += 0.5 * w2 * x[b]
        y[a] = diag * xa + acc
