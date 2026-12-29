"""Independent translation-symmetry ED for J1-J2 Heisenberg model on 16, 18, 20 tori."""
import itertools
import math
import sys
import time
import numpy as np
from scipy import optimize, sparse
from scipy.sparse.linalg import eigsh


def make_cluster(L1, L2):
    L1 = np.array(L1, dtype=int)
    L2 = np.array(L2, dtype=int)
    M = np.column_stack([L1, L2])
    det = int(round(np.linalg.det(M)))
    N = abs(det)
    Minv = np.linalg.inv(M)

    def wrap(v):
        v = np.asarray(v, dtype=float)
        c = Minv @ v
        c = c - np.floor(c + 1e-9)
        w = np.rint(M @ c).astype(int)
        return (int(w[0]), int(w[1]))

    def min_image_d2(v):
        best = 10**9
        v = np.array(v, dtype=float)
        c = Minv @ v
        c = c - np.rint(c)
        base = M @ c
        for a in (-1, 0, 1):
            for b in (-1, 0, 1):
                d = base + a * L1 + b * L2
                d2 = float(d[0] * d[0] + d[1] * d[1])
                if d2 < best:
                    best = d2
        return int(round(best))

    sites = []
    seen = set()
    rad = int(max(np.max(np.abs(L1)), np.max(np.abs(L2)))) * 2 + 2
    for x in range(-rad, rad + 1):
        for y in range(-rad, rad + 1):
            w = wrap((x, y))
            if w not in seen:
                seen.add(w)
                sites.append(w)
    assert len(sites) == N
    sites.sort(key=lambda s: (0 if s == (0, 0) else 1, s[0], s[1]))
    assert sites[0] == (0, 0)
    site_idx = {s: i for i, s in enumerate(sites)}

    def collect_bonds(disps, expected_d2):
        pairs = set()
        for i, (x, y) in enumerate(sites):
            for dx, dy in disps:
                j = site_idx[wrap((x + dx, y + dy))]
                if i == j:
                    continue
                d2 = min_image_d2((sites[j][0] - x, sites[j][1] - y))
                assert d2 == expected_d2
                pairs.add((min(i, j), max(i, j)))
        assert len(pairs) == 2 * N
        return sorted(pairs)

    nn_bonds = collect_bonds([(1, 0), (0, 1)], 1)
    nnn_bonds = collect_bonds([(1, 1), (1, -1)], 2)
    trans_perms = [[site_idx[wrap((r[0] + t[0], r[1] + t[1]))] for r in sites] for t in sites]
    c4_perm = [site_idx[wrap((-r[1], r[0]))] for r in sites]

    b1 = 2.0 * math.pi * Minv[0, :]
    b2 = 2.0 * math.pi * Minv[1, :]
    ks = []
    kseen = set()
    for m1 in range(-N, N + 1):
        for m2 in range(-N, N + 1):
            k = m1 * b1 + m2 * b2
            kx = (k[0] + math.pi) % (2.0 * math.pi) - math.pi
            ky = (k[1] + math.pi) % (2.0 * math.pi) - math.pi
            if abs(kx + math.pi) < 1e-9:
                kx = math.pi
            if abs(ky + math.pi) < 1e-9:
                ky = math.pi
            key = (round(kx, 8), round(ky, 8))
            if key not in kseen:
                kseen.add(key)
                ks.append((kx, ky))
    assert len(ks) == N
    ks.sort(key=lambda p: (round(p[0] ** 2 + p[1] ** 2, 8), round(p[0], 8), round(p[1], 8)))

    def kkey(k):
        kx = (k[0] + math.pi) % (2.0 * math.pi) - math.pi
        ky = (k[1] + math.pi) % (2.0 * math.pi) - math.pi
        if abs(kx + math.pi) < 1e-9:
            kx = math.pi
        if abs(ky + math.pi) < 1e-9:
            ky = math.pi
        return (round(kx, 8), round(ky, 8))

    orbit_reps = []
    visited = set()
    for k in ks:
        kk = kkey(k)
        if kk in visited:
            continue
        orbit_reps.append(k)
        cur = k
        for _ in range(4):
            visited.add(kkey(cur))
            visited.add(kkey((-cur[0], -cur[1])))
            cur = (-cur[1], cur[0])

    return {
        "N": N,
        "sites": np.array(sites, dtype=float),
        "nn": nn_bonds,
        "nnn": nnn_bonds,
        "trans_perms": trans_perms,
        "c4_perm": c4_perm,
        "ks": ks,
        "orbit_reps": orbit_reps,
    }


def make_perm_lut(perm, N):
    half = N // 2
    lo_size = 1 << half
    hi_size = 1 << (N - half)
    lut_lo = np.zeros(lo_size, dtype=np.int32)
    lut_hi = np.zeros(hi_size, dtype=np.int32)
    idx_lo = np.arange(lo_size, dtype=np.int32)
    idx_hi = np.arange(hi_size, dtype=np.int32)
    for b in range(half):
        lut_lo |= np.where((idx_lo >> b) & 1, 1 << perm[b], 0)
    for b in range(N - half):
        lut_hi |= np.where((idx_hi >> b) & 1, 1 << perm[half + b], 0)
    return half, (1 << half) - 1, lut_lo, lut_hi


def apply_perm_vec(states, lut_info):
    half, mask_lo, lut_lo, lut_hi = lut_info
    return lut_lo[states & mask_lo] | lut_hi[states >> half]


def generate_sz_basis(N, n_up):
    states = []
    for comb in itertools.combinations(range(N), n_up):
        s = 0
        for b in comb:
            s |= 1 << b
        states.append(s)
    arr = np.array(states, dtype=np.int32)
    arr.sort()
    return arr


def build_trans_orbits(basis, trans_luts):
    M = len(basis)
    N = len(trans_luts)
    min_s = basis.copy()
    best_t = np.zeros(M, dtype=np.int32)
    for t_idx in range(N):
        ps = apply_perm_vec(basis, trans_luts[t_idx])
        mask = ps < min_s
        min_s[mask] = ps[mask]
        best_t[mask] = t_idx
    rep_mask = min_s == basis
    reps = basis[rep_mask]
    rep_idx_of_state = np.searchsorted(reps, min_s)
    R = len(reps)
    stab_counts = np.zeros(R, dtype=np.int32)
    stab_masks = np.zeros((N, R), dtype=bool)
    for t_idx in range(N):
        ps = apply_perm_vec(reps, trans_luts[t_idx])
        eq = ps == reps
        stab_masks[t_idx] = eq
        stab_counts += eq
    return reps, rep_idx_of_state, best_t, stab_counts, stab_masks


def build_sector_data(reps, stab_counts, stab_masks, k, sites, wrong_phase_mult=1.0):
    phases = np.array(
        [np.exp(1j * wrong_phase_mult * (k[0] * r[0] + k[1] * r[1])) for r in sites],
        dtype=np.complex128,
    )
    stab_sum = phases @ stab_masks.astype(np.complex128)
    valid = np.abs(stab_sum) > 1e-6
    assert np.all(np.isclose(np.abs(stab_sum[valid]), stab_counts[valid], atol=1e-6))
    sec_rep_pos = np.nonzero(valid)[0]
    sec_reps = reps[sec_rep_pos]
    norms = np.sqrt(len(sites) * stab_counts[sec_rep_pos].astype(np.float64))
    rep_to_sec = np.full(len(reps), -1, dtype=np.int32)
    rep_to_sec[sec_rep_pos] = np.arange(len(sec_rep_pos), dtype=np.int32)
    return sec_reps, norms, rep_to_sec, phases


def build_sector_bond_matrix(basis, sec_reps, norms, rep_to_sec, rep_idx_of_state, best_t, phases, bonds):
    D = len(sec_reps)
    if D == 0:
        return sparse.csr_matrix((0, 0), dtype=np.complex128)
    diag = np.zeros(D, dtype=np.float64)
    rows, cols, vals = [], [], []
    inv_norms = 1.0 / norms
    conj_phases = np.conj(phases)
    row_idx_all = np.arange(D, dtype=np.int32)
    for i, j in bonds:
        bi = (sec_reps >> i) & 1
        bj = (sec_reps >> j) & 1
        same = bi == bj
        diag += np.where(same, 0.25, -0.25)
        diff_mask = ~same
        if not np.any(diff_mask):
            continue
        cols_d = row_idx_all[diff_mask]
        flipped = sec_reps[diff_mask] ^ ((1 << i) | (1 << j))
        fpos = np.searchsorted(basis, flipped)
        f_sec = rep_to_sec[rep_idx_of_state[fpos]]
        keep = f_sec >= 0
        if not np.any(keep):
            continue
        c = cols_d[keep]
        r = f_sec[keep]
        t = best_t[fpos[keep]]
        v = 0.5 * (norms[r] * inv_norms[c]) * conj_phases[t]
        rows.append(r)
        cols.append(c)
        vals.append(v)
    rows.append(row_idx_all)
    cols.append(row_idx_all)
    vals.append(diag.astype(np.complex128))
    return sparse.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(D, D)).tocsr()


def expand_to_full(vec_sec, sec_reps, norms, trans_luts, phases, basis):
    full = np.zeros(len(basis), dtype=np.complex128)
    conj_phases = np.conj(phases)
    w = vec_sec / norms
    for t_idx, lut in enumerate(trans_luts):
        ps = apply_perm_vec(sec_reps, lut)
        pos = np.searchsorted(basis, ps)
        np.add.at(full, pos, conj_phases[t_idx] * w)
    return full


def s2_via_splus(full_vec, basis, basis_plus, sz, N):
    """Exact <S^2> = Sz^2 + Sz + ||S^+ |psi>||^2 using only N shifts (super fast!)."""
    sp_vec = np.zeros(len(basis_plus), dtype=np.complex128)
    for i in range(N):
        bit = 1 << i
        mask = (basis & bit) == 0
        if not np.any(mask):
            continue
        raised = basis[mask] | bit
        pos = np.searchsorted(basis_plus, raised)
        sp_vec[pos] += full_vec[mask]
    return float(sz * sz + sz + np.real(np.vdot(sp_vec, sp_vec)))


def s2_via_splus_sec(vec_sec, sec_reps, norms, phases, basis, basis_plus, sz, N, trans_luts):
    """Expand and compute S^2."""
    full = expand_to_full(vec_sec, sec_reps, norms, trans_luts, phases, basis)
    return s2_via_splus(full, basis, basis_plus, sz, N), full


def s2_fast_sector_vec(vec_sec, sec_reps, norms, phases, sz_p_data, sz, N):
    """Compute <S^2> INSIDE momentum sector k (O(D * N), zero full-space expansion!)."""
    # For |psi> in sector k: S^+ commutes with T_t, so S^+ |psi> lies in sector k of Sz+1!
    # <k, r+| S^+ |k, r> = sqrt(stab(r+)/stab(r)) * sum_{i: bit i=0 in r, T_t(r|2^i)=r+} e^{-i k.t}
    basis_p = sz_p_data["basis"]
    rios_p = sz_p_data["rep_idx_of_state"]
    bt_p = sz_p_data["best_t"]
    rep_to_sec_p = sz_p_data["rep_to_sec"]
    norms_p = sz_p_data["norms"]
    conj_phases = np.conj(phases)
    sp_sec = np.zeros(len(norms_p), dtype=np.complex128)
    w = vec_sec / norms
    for i in range(N):
        bit = 1 << i
        mask = (sec_reps & bit) == 0
        if not np.any(mask):
            continue
        raised = sec_reps[mask] | bit
        pos = np.searchsorted(basis_p, raised)
        r_p = rep_to_sec_p[rios_p[pos]]
        keep = r_p >= 0
        if not np.any(keep):
            continue
        rp_k = r_p[keep]
        t_k = bt_p[pos[keep]]
        np.add.at(sp_sec, rp_k, w[mask][keep] * norms_p[rp_k] * conj_phases[t_k])
    return float(sz * sz + sz + np.real(np.vdot(sp_sec, sp_sec)))


def expectation_c4(full_vec, basis, c4_lut):
    ps = apply_perm_vec(basis, c4_lut)
    pos = np.searchsorted(basis, ps)
    return float(np.real(np.vdot(full_vec[pos], full_vec)))


def structure_factors(full_vec, basis, sites, N):
    probs = np.abs(full_vec) ** 2
    r0 = sites[0]
    corr = np.zeros(N, dtype=np.float64)
    corr[0] = 0.75
    b0 = (basis >> 0) & 1
    for j in range(1, N):
        bj = (basis >> j) & 1
        c = 0.25 * float(np.sum(probs * np.where(b0 == bj, 1.0, -1.0)))
        mask = b0 != bj
        if np.any(mask):
            fl = basis[mask] ^ ((1 << 0) | (1 << j))
            pos = np.searchsorted(basis, fl)
            c += 0.5 * float(np.real(np.vdot(full_vec[pos], full_vec[mask])))
        corr[j] = c
    dr = sites - r0
    norm = float(N + 2)
    ph_pp = np.cos(math.pi * (dr[:, 0] + dr[:, 1]))
    ph_p0 = np.cos(math.pi * dr[:, 0])
    ph_0p = np.cos(math.pi * dr[:, 1])
    return float(np.sum(corr * ph_pp)) / norm, float(0.5 * np.sum(corr * (ph_p0 + ph_0p))) / norm


def solve_sector(H, k_eig=10, tol=1e-12):
    D = H.shape[0]
    if D == 0:
        return np.array([]), np.zeros((0, 0), dtype=np.complex128)
    if D <= 400:
        evals, evecs = np.linalg.eigh(H.toarray())
        return evals[: min(k_eig, D)], evecs[:, : min(k_eig, D)]
    nev = min(k_eig, D - 2)
    evals, evecs = eigsh(H, k=nev, which="SA", tol=tol)
    idx = np.argsort(evals)
    return evals[idx], evecs[:, idx]


def setup_cluster(L1, L2, wrong_nnn=False):
    cl = make_cluster(L1, L2)
    N = cl["N"]
    nn = list(cl["nn"])
    nnn = list(cl["nnn"])
    if wrong_nnn:
        M = np.column_stack([np.array(L1, float), np.array(L2, float)])
        Minv = np.linalg.inv(M)
        def wrap(v):
            c = Minv @ np.asarray(v, float)
            c = c - np.floor(c + 1e-9)
            w = np.rint(M @ c).astype(int)
            return (int(w[0]), int(w[1]))
        sidx = {(int(r[0]), int(r[1])): i for i, r in enumerate(cl["sites"])}
        j_bad = sidx[wrap((cl["sites"][0][0] + 2, cl["sites"][0][1] + 1))]
        nnn[0] = (min(0, j_bad), max(0, j_bad))

    trans_luts = [make_perm_lut(p, N) for p in cl["trans_perms"]]
    c4_lut = make_perm_lut(cl["c4_perm"], N)
    data = {"cl": cl, "trans_luts": trans_luts, "c4_lut": c4_lut, "sz": {}}
    # Build Sz=0, 1, and Sz=2 orbit metadata (for fast in-sector S^2!)
    for sz in (0, 1, 2):
        basis = generate_sz_basis(N, N // 2 + sz)
        reps, rios, bt, sc, sm = build_trans_orbits(basis, trans_luts)
        sectors = {}
        for k in cl["orbit_reps"]:
            sec_reps, norms, rep_to_sec, phases = build_sector_data(reps, sc, sm, k, cl["sites"])
            kkey = (round(k[0], 6), round(k[1], 6))
            sec = {
                "k": k, "sec_reps": sec_reps, "norms": norms, "phases": phases,
                "rep_to_sec": rep_to_sec, "basis": basis, "rep_idx_of_state": rios, "best_t": bt,
            }
            if sz in (0, 1):
                sec["H1"] = build_sector_bond_matrix(basis, sec_reps, norms, rep_to_sec, rios, bt, phases, nn)
                sec["H2"] = build_sector_bond_matrix(basis, sec_reps, norms, rep_to_sec, rios, bt, phases, nnn)
            sectors[kkey] = sec
        data["sz"][sz] = {"basis": basis, "reps": reps, "stab_masks": sm, "sectors": sectors}
    return data


def get_levels(data, g, k_eig_0=10, k_eig_1=2, tol=1e-12, need_c4=True, need_full=False, only_kkeys=None):
    N = data["cl"]["N"]
    singlets = []
    for kkey, sec in data["sz"][0]["sectors"].items():
        if only_kkeys is not None and kkey not in only_kkeys:
            continue
        H = sec["H1"] + g * sec["H2"]
        evals, evecs = solve_sector(H, k_eig=k_eig_0, tol=tol)
        sp_sec_data = data["sz"][1]["sectors"][kkey]
        for m in range(len(evals)):
            s2 = s2_fast_sector_vec(evecs[:, m], sec["sec_reps"], sec["norms"], sec["phases"], sp_sec_data, 0, N)
            if abs(s2) < 0.05:
                c4 = None
                full = None
                is_gm = (abs(sec["k"][0]) < 1e-6 and abs(sec["k"][1]) < 1e-6) or (
                    abs(abs(sec["k"][0]) - math.pi) < 1e-6 and abs(abs(sec["k"][1]) - math.pi) < 1e-6
                )
                if (need_c4 and is_gm) or need_full:
                    full = expand_to_full(evecs[:, m], sec["sec_reps"], sec["norms"], data["trans_luts"], sec["phases"], sec["basis"])
                    if need_c4 and is_gm:
                        c4 = expectation_c4(full, sec["basis"], data["c4_lut"])
                singlets.append((float(evals[m]), sec["k"], kkey, c4, full if need_full else None))
    singlets.sort(key=lambda x: x[0])

    triplets = []
    for kkey, sec in data["sz"][1]["sectors"].items():
        if only_kkeys is not None and kkey not in only_kkeys:
            continue
        H = sec["H1"] + g * sec["H2"]
        evals, evecs = solve_sector(H, k_eig=k_eig_1, tol=tol)
        sp_sec_data = data["sz"][2]["sectors"][kkey]
        if len(evals) > 0:
            s2 = s2_fast_sector_vec(evecs[:, 0], sec["sec_reps"], sec["norms"], sec["phases"], sp_sec_data, 1, N)
            triplets.append((float(evals[0]), sec["k"], kkey, s2))
    triplets.sort(key=lambda x: x[0])
    return singlets, triplets


def run_cluster(label, L1, L2, g_table, scan_grid, k_eig_0=10):
    t0 = time.perf_counter()
    data = setup_cluster(L1, L2)
    cl = data["cl"]
    N = cl["N"]
    print(f"=== Cluster {label} (N={N}, {len(cl['orbit_reps'])} k-orbits) setup {time.perf_counter()-t0:.2f}s ===", flush=True)

    # Check dimension sum across ALL N momenta and negative control N2
    basis0 = data["sz"][0]["basis"]
    sm0 = data["sz"][0]["stab_masks"]
    tot_good = sum(
        int(np.sum(np.abs(np.array([np.exp(1j * (k[0]*r[0]+k[1]*r[1])) for r in cl["sites"]]) @ sm0.astype(np.complex128)) > 1e-6))
        for k in cl["ks"]
    )
    tot_bad = sum(
        int(np.sum(np.abs(np.array([np.exp(-2j * (k[0]*r[0]+k[1]*r[1])) for r in cl["sites"]]) @ sm0.astype(np.complex128)) > 1e-6))
        for k in cl["ks"]
    )
    assert tot_good == len(basis0)
    print(f"  Dim sum Sz=0: good={tot_good} (exact), neg N2 (-2ik.t)={tot_bad}", flush=True)

    # Table energies & structure factors
    print("  Table:")
    for g in g_table:
        sl, tl = get_levels(data, g, k_eig_0=8, need_c4=True, need_full=True)
        e0, k0, _, c4_0, f0 = sl[0]
        e1, k1, _, c4_1, _ = sl[1]
        et, kt, _, s2t = tl[0]
        m2pp, m2p0 = structure_factors(f0, basis0, cl["sites"], N)
        c4s = f"{c4_0:+.2f}" if c4_0 is not None else "n/a"
        c4_1s = f"{c4_1:+.2f}" if c4_1 is not None else "n/a"
        print(
            f"    g={g:5.3f}  E0/N={e0/N:+.8f} (k={k0[0]/math.pi:+.2f},{k0[1]/math.pi:+.2f} C4={c4s})  "
            f"dS={e1-e0:.6f} (C4={c4_1s})  dT={et-e0:.6f} (k={kt[0]/math.pi:+.2f},{kt[1]/math.pi:+.2f} S2={s2t:.3f})  "
            f"M2pp={m2pp:.7f}  M2p0={m2p0:.7f}",
            flush=True,
        )

    # Coarse scan to bracket crossings
    prev_g = prev_diff = prev_lbl = prev_k0 = prev_k1 = prev_kt = None
    st_cross = []
    gs_cross = []
    for g in scan_grid:
        sl, tl = get_levels(data, g, k_eig_0=k_eig_0, need_c4=True, need_full=False)
        e0, k0, kk0, c4_0, _ = sl[0]
        e1, k1, kk1, c4_1, _ = sl[1]
        et, kt, kkt, s2t = tl[0]
        diff = e1 - et
        lbl0 = (kk0, round(c4_0) if c4_0 is not None else None)
        if prev_diff is not None and prev_diff * diff < 0:
            kk_set = {prev_k1, kk1, prev_kt, kkt}
            def fd(gv):
                s2, t2 = get_levels(data, gv, k_eig_0=k_eig_0, need_c4=False, need_full=False, only_kkeys=kk_set)
                # Note s2[0] is ground state if kk0 in kk_set
                s_all = [x for x in s2 if x[0] > s2[0][0] + 1e-9] if kk0 in kk_set else s2
                return s_all[0][0] - t2[0][0]
            root = optimize.brentq(fd, prev_g, g, xtol=1e-12)
            sr, tr = get_levels(data, root, k_eig_0=k_eig_0, need_c4=True, need_full=False)
            st_cross.append((root, sr[1][1], sr[1][3], tr[0][1]))
        if prev_lbl is not None and lbl0 != prev_lbl:
            kk_set = {prev_k0, kk0}
            def fg(gv):
                s2, _ = get_levels(data, gv, k_eig_0=6, need_c4=True, need_full=False, only_kkeys=kk_set)
                ep = [x[0] for x in s2 if (x[2], round(x[3]) if x[3] is not None else None) == prev_lbl][0]
                ec = [x[0] for x in s2 if (x[2], round(x[3]) if x[3] is not None else None) == lbl0][0]
                return ep - ec
            gr = optimize.brentq(fg, prev_g, g, xtol=1e-12)
            gs_cross.append((gr, prev_lbl, lbl0))
        prev_g, prev_diff, prev_lbl, prev_k0, prev_k1, prev_kt = g, diff, lbl0, kk0, kk1, kkt

    print("  ST crossings:", [(round(r, 10), (round(ks[0]/math.pi, 2), round(ks[1]/math.pi, 2)), round(c4, 1) if c4 is not None else None, (round(kt[0]/math.pi, 2), round(kt[1]/math.pi, 2))) for r, ks, c4, kt in st_cross])
    print("  GS crossings:", [(round(r, 10), a, b) for r, a, b in gs_cross])

    if N == 16:
        k0_key = (0.0, 0.0)
        def m2d(gv):
            s2, _ = get_levels(data, gv, k_eig_0=4, need_c4=False, need_full=True, only_kkeys={k0_key})
            mp, m0 = structure_factors(s2[0][4], basis0, cl["sites"], N)
            return mp - m0
        gx = optimize.brentq(m2d, 0.5, 0.7, xtol=1e-12)
        print(f"  g_cross (M2pp==M2p0): {gx:.10f}")

    print(f"  Elapsed: {time.perf_counter()-t0:.2f}s\n", flush=True)


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "16":
        run_cluster("16", (4, 0), (0, 4), [0.0, 0.30, 0.40, 0.50, 0.55, 0.60, 0.65, 0.70], np.arange(0.0, 1.501, 0.05), k_eig_0=10)
        db = setup_cluster((4, 0), (0, 4), wrong_nnn=True)
        e0 = min(float(solve_sector(s["H1"] + 0.5 * s["H2"], k_eig=2)[0][0]) for s in db["sz"][0]["sectors"].values())
        print(f"Neg N1 (N=16, one NNN -> (2,1), g=0.5): E0/N = {e0/16:.6f}")
    elif mode == "18":
        run_cluster("18", (3, 3), (3, -3), [0.0, 0.50, 0.54, 0.60, 0.88, 0.92], np.arange(0.0, 1.501, 0.05), k_eig_0=10)
    elif mode == "20":
        run_cluster("20", (4, 2), (-2, 4), [0.0, 0.30, 0.40, 0.50, 0.55, 0.575, 0.59, 0.60, 0.70], [0.45, 0.52, 0.57, 0.60], k_eig_0=8)
    elif mode == "20_neg":
        db = setup_cluster((4, 2), (-2, 4), wrong_nnn=True)
        e0 = min(float(solve_sector(s["H1"] + 0.5 * s["H2"], k_eig=2)[0][0]) for s in db["sz"][0]["sectors"].values())
        print(f"Neg N1 (N=20, one NNN -> (2,1), g=0.5): E0/N = {e0/20:.6f}")
