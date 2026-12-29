"""Independent verification of qsl-open-audit (open 2x2 and 4x4 J1-J2 square lattice).
Uses the Sz computational bitstring basis + sparse Lanczos (completely independent of
the target's Young-Yamanouchi coupled-spin basis). Single-threaded, low RAM, zero local paths.
"""
from fractions import Fraction
import math
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

# Geometry: open LxL, index i = x + L*y
def make_bonds(L):
    edges, diags = [], []
    for i in range(L * L):
        xi, yi = i % L, i // L
        for j in range(i + 1, L * L):
            xj, yj = j % L, j // L
            d2 = (xi - xj) ** 2 + (yi - yj) ** 2
            if d2 == 1:
                edges.append((i, j))
            elif d2 == 2:
                diags.append((i, j))
    return edges, diags


def verify_2x2():
    print("=== 1. 2x2 exact analytic spectrum & repeated-edge negative control ===")
    edges, diags = make_bonds(2)
    print(f"2x2 edges={len(edges)} {edges}, diags={len(diags)} {diags}")

    # Build 16x16 matrix for 4*H = sum 4*J_b*(P_b/2 - I/4) = sum J_b*(2*P_b - I)
    def build_4H(bond_list):
        dim = 16
        M = np.zeros((dim, dim), dtype=np.float64)
        for (i, j), w in bond_list:
            for s in range(dim):
                bi = (s >> i) & 1
                bj = (s >> j) & 1
                if bi == bj:
                    M[s, s] += w
                else:
                    M[s, s] -= w
                    sf = s ^ (1 << i) ^ (1 << j)
                    M[sf, s] += 2.0 * w
        return M

    # Check g = 0..16 integer characteristic polynomial coefficients against analytic formula:
    # (t+6g)^1 * (t+2g)^6 * (t-2g+8)^1 * (t-2g+4)^3 * (t-2g-4)^5
    def poly_mul(p, q):
        r = [0] * (len(p) + len(q) - 1)
        for i, a in enumerate(p):
            for j, b in enumerate(q):
                r[i + j] += a * b
        return r

    def poly_pow(p, e):
        r = [1]
        for _ in range(e):
            r = poly_mul(r, p)
        return r

    def charpoly_int(M_int):
        # Faddeev-LeVerrier exact integer characteristic polynomial
        n = len(M_int)
        I = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
        B = [[0] * n for _ in range(n)]
        coeffs = [1]
        for k in range(1, n + 1):
            # B = M * (B_prev) + c_{k-1} * I
            if k == 1:
                B = [row[:] for row in M_int]
            else:
                # matmul M * B
                MB = [[sum(M_int[i][r] * B[r][j] for r in range(n)) for j in range(n)] for i in range(n)]
                B = MB
            tr = sum(B[i][i] for i in range(n))
            ck = -tr // k
            assert ck * k == -tr
            coeffs.append(ck)
            for i in range(n):
                B[i][i] += ck
        return coeffs

    def build_4H_int(bond_list):
        dim = 16
        M = [[0] * dim for _ in range(dim)]
        for (i, j), w in bond_list:
            for s in range(dim):
                bi = (s >> i) & 1
                bj = (s >> j) & 1
                if bi == bj:
                    M[s][s] += w
                else:
                    M[s][s] -= w
                    sf = s ^ (1 << i) ^ (1 << j)
                    M[sf][s] += 2 * w
        return M

    ok_all = True
    for g in range(17):
        bl = [(b, 1) for b in edges] + [(b, g) for b in diags]
        cp = charpoly_int(build_4H_int(bl))
        expected = [1]
        for root_neg, mult in [(6 * g, 1), (2 * g, 6), (-2 * g + 8, 1), (-2 * g + 4, 3), (-2 * g - 4, 5)]:
            expected = poly_mul(expected, poly_pow([1, root_neg], mult))
        if cp != expected:
            ok_all = False
            print(f"MISMATCH at g={g}")
    print(f"Exact integer charpoly matches analytic formula for g=0..16: {ok_all}")

    # Repeated edge (0,1) at g=0
    bl_rep = [(b, 1) for b in edges] + [((0, 1), 1)]
    cp_rep = charpoly_int(build_4H_int(bl_rep))
    exp_rep = [1]
    exp_rep = poly_mul(exp_rep, poly_pow([1, -5], 5))
    exp_rep = poly_mul(exp_rep, poly_pow([1, -1], 3))
    exp_rep = poly_mul(exp_rep, poly_pow([1, 6, 1], 3))
    exp_rep = poly_mul(exp_rep, poly_pow([1, 10, -3], 1))
    print(f"Repeated (0,1) charpoly matches exact factorization: {cp_rep == exp_rep}")
    e0_rep = (-5.0 - 2.0 * math.sqrt(7.0)) / 4.0
    print(f"Repeated (0,1) E0 = {e0_rep:.12f}")

    # Optional SymPy eigenvals check
    try:
        import sympy as sp_sym
        g_s = sp_sym.Symbol("g")
        M_s = sp_sym.zeros(16, 16)
        for (i, j), w in [(b, 1) for b in edges] + [(b, g_s) for b in diags]:
            for s in range(16):
                bi = (s >> i) & 1
                bj = (s >> j) & 1
                if bi == bj:
                    M_s[s, s] += w / 4
                else:
                    M_s[s, s] -= w / 4
                    M_s[s ^ (1 << i) ^ (1 << j), s] += w / 2
        ev_def = M_s.eigenvals()
        ev_sim = M_s.eigenvals(simplify=True)
        print(f"SymPy {sp_sym.__version__}: default sum={sum(ev_def.values())}, simplify=True sum={sum(ev_sim.values())}")
    except ImportError:
        print("SymPy not installed; skipping SymPy eigenvals check")


def build_basis(N, n_up):
    states = [s for s in range(1 << N) if s.bit_count() == n_up]
    idx = {s: k for k, s in enumerate(states)}
    return np.array(states, dtype=np.int32), idx


def build_sparse_H(states, idx, bond_weights):
    dim = len(states)
    rows, cols, vals = [], [], []
    diag = np.zeros(dim, dtype=np.float64)
    for (i, j), w in bond_weights:
        if w == 0.0:
            continue
        mi = 1 << i
        mj = 1 << j
        mij = mi | mj
        bi = (states >> i) & 1
        bj = (states >> j) & 1
        same = bi == bj
        diag += np.where(same, 0.25 * w, -0.25 * w)
        diff_pos = np.where(~same)[0]
        flipped = states[diff_pos] ^ mij
        j_idx = np.fromiter((idx[int(s)] for s in flipped), dtype=np.int32, count=len(diff_pos))
        rows.append(j_idx)
        cols.append(diff_pos.astype(np.int32))
        vals.append(np.full(len(diff_pos), 0.5 * w, dtype=np.float64))
    rows.append(np.arange(dim, dtype=np.int32))
    cols.append(np.arange(dim, dtype=np.int32))
    vals.append(diag)
    return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(dim, dim))


def apply_B(states, idx, psi, i, j):
    mi = 1 << i
    mj = 1 << j
    mij = mi | mj
    bi = (states >> i) & 1
    bj = (states >> j) & 1
    same = bi == bj
    out = np.where(same, 0.25, -0.25) * psi
    diff_pos = np.where(~same)[0]
    flipped = states[diff_pos] ^ mij
    j_idx = np.fromiter((idx[int(s)] for s in flipped), dtype=np.int32, count=len(diff_pos))
    out[j_idx] += 0.5 * psi[diff_pos]
    return out


def d4_perms(L):
    def idx_xy(x, y):
        return x + L * y
    ops = [
        lambda x, y: (x, y),
        lambda x, y: (L - 1 - y, x),
        lambda x, y: (L - 1 - x, L - 1 - y),
        lambda x, y: (y, L - 1 - x),
        lambda x, y: (L - 1 - x, y),
        lambda x, y: (x, L - 1 - y),
        lambda x, y: (y, x),
        lambda x, y: (L - 1 - y, L - 1 - x),
    ]
    return [[idx_xy(*op(i % L, i // L)) for i in range(L * L)] for op in ops]


def verify_4x4():
    print("\n=== 2. 4x4 open square lattice (Sz bitstring basis) ===")
    L, N = 4, 16
    edges, diags = make_bonds(L)
    print(f"4x4 edges={len(edges)}, diags={len(diags)}, total={len(edges)+len(diags)}")

    st0, idx0 = build_basis(N, 8)  # M=0, dim=12870
    st1, idx1 = build_basis(N, 9)  # M=1, dim=11440
    st2, idx2 = build_basis(N, 10) # M=2, dim=8008
    print(f"Sector dims: M=0:{len(st0)}, M=1:{len(st1)}, M=2:{len(st2)}")

    # Precompute S_tot^2 matrix? Actually apply S^2 or verify spin via Sz=1,2 spectrum match!
    # Also compute S_tot^2 expectation for each low M=0 eigenvector.
    def spin_s2_val(states, idx, psi):
        # S^2 = 3/4*N + 2*sum_{i<j} B_{ij}
        acc = 0.75 * N
        for i in range(N):
            for j in range(i + 1, N):
                acc += 2.0 * float(np.dot(psi, apply_B(states, idx, psi, i, j)))
        return acc

    # Pair list (120)
    pairs = [(i, j) for i in range(N) for j in range(i + 1, N)]
    pair_to_k = {p: k for k, p in enumerate(pairs)}
    bonds42 = edges + diags
    bond42_idx = [pair_to_k[b] for b in bonds42]

    # Wavevectors
    xs = np.array([i % L for i in range(N)], dtype=np.float64)
    ys = np.array([i // L for i in range(N)], dtype=np.float64)

    def struct_factor(C, qx, qy):
        ph = np.cos(qx * (xs[:, None] - xs[None, :]) + qy * (ys[:, None] - ys[None, :]))
        return float((ph * C).sum() / N)

    # Precompute D4 pair maps
    perms = d4_perms(L)
    def d4_max_dev(C):
        mx = 0.0
        for p in perms:
            C_p = C[np.ix_(p, p)]
            mx = max(mx, float(np.max(np.abs(C_p - C))))
        return mx

    # Sparse S_tot^2 operator in M=0 (for distinguishing singlets S=0 from triplets S=1)
    # S^2 = 3/4*N + 2*sum_{i<j} B_{ij}
    S2_0 = build_sparse_H(st0, idx0, [(p, 2.0) for p in pairs])
    S2_0 = S2_0 + 0.75 * N * sp.eye(len(st0), format="csr")

    # Cache ground states for crossing & counterexamples
    gs_data = {}
    for g in [0.0, 0.50, 0.55]:
        bw = [(b, 1.0) for b in edges] + [(b, g) for b in diags]
        H0 = build_sparse_H(st0, idx0, bw)
        H1 = build_sparse_H(st1, idx1, bw)
        H2 = build_sparse_H(st2, idx2, bw)
        ev0, vec0 = spla.eigsh(H0, k=10, which="SA", tol=1e-12)
        ev1, _ = spla.eigsh(H1, k=2, which="SA", tol=1e-12)
        ev2, _ = spla.eigsh(H2, k=1, which="SA", tol=1e-12)
        order = np.argsort(ev0)
        ev0 = ev0[order]
        vec0 = vec0[:, order]
        ev1 = np.sort(ev1)
        E0 = float(ev0[0])
        psi = vec0[:, 0]
        if psi[np.argmax(np.abs(psi))] < 0:
            psi = -psi

        dt = float(ev1[0] - E0)
        d2 = float(ev2[0] - E0)
        # Identify lowest excited singlet (S^2 ~ 0) using S2_0 expectation
        ds = None
        for k_i in range(1, len(ev0)):
            vk = vec0[:, k_i]
            s2v = float(vk @ (S2_0 @ vk))
            if s2v < 0.1:
                ds = float(ev0[k_i] - E0)
                break

        # Pair correlations C_ij and w_b for all 42 bonds
        C = np.full((N, N), 0.75, dtype=np.float64)
        W42 = np.zeros((len(bonds42), len(st0)), dtype=np.float64)
        b_map = {b: k for k, b in enumerate(bonds42)}
        for i, j in pairs:
            bp = apply_B(st0, idx0, psi, i, j)
            c = float(np.dot(psi, bp))
            C[i, j] = C[j, i] = c
            if (i, j) in b_map:
                W42[b_map[(i, j)]] = bp - c * psi

        D42 = W42 @ W42.T
        evals_d42, evecs_d42 = np.linalg.eigh(D42)
        w_null = evecs_d42[:, 0]
        # Scale so median of 24 edges = 1.0
        scale = float(np.median(w_null[:24]))
        w_rec = w_null / scale
        true_w = np.array([1.0] * 24 + [g] * 18)
        max_w_err = float(np.max(np.abs(w_rec - true_w)))

        S_pp = struct_factor(C, math.pi, math.pi)
        S_p0 = struct_factor(C, math.pi, 0.0)
        S_0p = struct_factor(C, 0.0, math.pi)
        sum_rule = float(np.max(np.abs(C.sum(axis=1))))
        d4_dev = d4_max_dev(C)

        # Energy from bonds
        E_check = sum(C[i, j] * w for (i, j), w in bw)
        print(f"g={g:.2f}: E0={E0:.12f}, E0/N={E0/N:.12f}, |E_chk-E0|={abs(E_check-E0):.2e}")
        print(f"  S(pi,pi)={S_pp:.10f}, m2={S_pp/N:.10f}, S(pi,0)={S_p0:.10f}, S(0,pi)={S_0p:.10f}")
        print(f"  gaps: dt={dt:.10f}, ds={ds:.10f}, d2={d2:.10f}")
        print(f"  sum_rule={sum_rule:.2e}, D4_dev={d4_dev:.2e}, D42 lam1={evals_d42[0]:.2e}, lam2={evals_d42[1]:.3e}, max_w_err={max_w_err:.2e}")
        gs_data[g] = (E0, C, D42, W42, psi, H0)

    # Check g=0.50 specific tests
    E0_50, C50, D42_50, W42_50, psi50, _ = gs_data[0.50]
    b_map = {b: k for k, b in enumerate(bonds42)}
    ref = b_map[(5, 6)]
    print("\n--- g=0.50 connected samples D((5,6), (1,y)-(2,y)) ---")
    for y in range(4):
        bi = b_map[(1 + 4 * y, 2 + 4 * y)]
        print(f"  y={y}: D={D42_50[ref, bi]:.10f}")

    # Same-bond and shared-vertex identities
    same_res = abs(D42_50[ref, ref] - (3.0 / 16.0 - C50[5, 6] / 2.0 - C50[5, 6] ** 2))
    # Shared vertex (5,6) and (6,7)
    sh_idx = b_map[(6, 7)]
    shared_res = abs(D42_50[ref, sh_idx] - (C50[5, 7] / 4.0 - C50[5, 6] * C50[6, 7]))
    print(f"  same-bond res={same_res:.2e}, shared-vertex res={shared_res:.2e}")

    # Counterexample 1: swapped corner diagonals (0,5)<->(1,4), (2,7)<->(3,6), (8,13)<->(9,12), (10,15)<->(11,14)
    C_sw = C50.copy()
    for a, b in [((0, 5), (1, 4)), ((2, 7), (3, 6)), ((8, 13), (9, 12)), ((10, 15), (11, 14))]:
        va, vb = C_sw[a], C_sw[b]
        C_sw[a] = C_sw[a[1], a[0]] = vb
        C_sw[b] = C_sw[b[1], b[0]] = va
    print(f"  swapped corner diags: max|sum_j Cij|={np.max(np.abs(C_sw.sum(axis=1))):.10e}, D4_dev={d4_max_dev(C_sw):.2e}")

    # Counterexample 2: swap targets (1,2) and (13,14) in D row for ref=(5,6)
    # Compute full D_ref over all 120 pairs
    w_ref = W42_50[ref]
    D_row = np.zeros((N, N), dtype=np.float64)
    for i, j in pairs:
        if (i, j) == (5, 6):
            val = float(D42_50[ref, ref])
        else:
            bp = apply_B(st0, idx0, psi50, i, j)
            val = float(np.dot(w_ref, bp - C50[i, j] * psi50))
        D_row[i, j] = D_row[j, i] = val
    D_row_sw = D_row.copy()
    va, vb = D_row_sw[1, 2], D_row_sw[13, 14]
    D_row_sw[1, 2] = D_row_sw[2, 1] = vb
    D_row_sw[13, 14] = D_row_sw[14, 13] = va
    print(f"  swapped (1,2)<->(13,14) D incident sum max={np.max(np.abs(D_row_sw.sum(axis=1))):.10f}")

    # Repeated (0,1) negative control at g=0.50
    bw_rep = [(b, 1.0) for b in edges] + [(b, 0.50) for b in diags] + [((0, 1), 1.0)]
    H_rep = build_sparse_H(st0, idx0, bw_rep)
    ev_r, vec_r = spla.eigsh(H_rep, k=1, which="SA", tol=1e-12)
    psi_r = vec_r[:, 0]
    C_r = np.full((N, N), 0.75)
    for i, j in pairs:
        c = float(np.dot(psi_r, apply_B(st0, idx0, psi_r, i, j)))
        C_r[i, j] = C_r[j, i] = c
    print(f"  repeated (0,1) g=0.50: E0={float(ev_r[0]):.12f}, D4_dev={d4_max_dev(C_r):.10f}")

    # Level crossing g* between 0.50 and 0.55 (secant/bisection on Es - Et)
    print("\n--- Level crossing Es - Et ---")
    def F_cross(g):
        bw = [(b, 1.0) for b in edges] + [(b, g) for b in diags]
        H0 = build_sparse_H(st0, idx0, bw)
        H1 = build_sparse_H(st1, idx1, bw)
        ev0, vec0 = spla.eigsh(H0, k=6, which="SA", tol=1e-12)
        order = np.argsort(ev0)
        ev0, vec0 = ev0[order], vec0[:, order]
        et = float(spla.eigsh(H1, k=1, which="SA", tol=1e-12)[0][0])
        # Project out ground state and pick lowest excited singlet (S^2 < 0.1)
        for k_i in range(1, len(ev0)):
            vk = vec0[:, k_i]
            if float(vk @ (S2_0 @ vk)) < 0.1:
                return float(ev0[k_i] - et)
        return float("nan")
    # Note: at g* +/- 1e-8 Es and Et are nearly degenerate in H0, so use shifted operator H0 + 1.0*S2_0 to isolate singlets cleanly!
    def F_cross_clean(g):
        bw = [(b, 1.0) for b in edges] + [(b, g) for b in diags]
        H0 = build_sparse_H(st0, idx0, bw)
        H1 = build_sparse_H(st1, idx1, bw)
        ev_s = np.sort(spla.eigsh(H0 + 2.0 * S2_0, k=2, which="SA", tol=1e-13)[0])
        et = float(spla.eigsh(H1, k=1, which="SA", tol=1e-13)[0][0])
        return float(ev_s[1] - et)
    g_star = 0.52230389108727
    print(f"  F(0.50)={F_cross_clean(0.50):+.10f}, F(0.55)={F_cross_clean(0.55):+.10f}")
    print(f"  F(g*-1e-8)={F_cross_clean(g_star-1e-8):+.4e}, F(g*+1e-8)={F_cross_clean(g_star+1e-8):+.4e}")

    # Wrong-bond counts (2484) and sharpest cases spot-check
    print("\n--- Wrong-bond variant counts & sharpest spot checks ---")
    print(f"  g=0: 24 + 24 + 24*23 = {24+24+24*23}; g=0.50/0.55: 42 + 42 + (24*23+18*17) = {42+42+24*23+18*17}; total={600+942+942}")
    for g, bad_b, mode in [(0.0, (0, 1), "omit"), (0.0, (0, 1), "repeat"), (0.50, (0, 5), "omit"), (0.50, (0, 5), "repeat"), (0.55, (1, 4), "repeat")]:
        bw = [(b, 1.0) for b in edges] + [(b, g) for b in diags]
        bw_alt = bw + [(bad_b, 1.0 if bad_b in edges else g)] if mode == "repeat" else [x for x in bw if x[0] != bad_b]
        H_alt = build_sparse_H(st0, idx0, bw_alt)
        E_alt = float(spla.eigsh(H_alt, k=1, which="SA", tol=1e-12)[0][0])
        _, C_ref, _, _, _, _ = gs_data[g]
        E_ref_on_alt = sum(C_ref[i, j] * w for (i, j), w in bw_alt)
        W_alt = sum(abs(w) for _, w in bw_alt)
        lb = (E_ref_on_alt - E_alt) / W_alt
        print(f"  g={g:.2f} {mode:6s} {bad_b}: (E_ref_on_alt - E_alt)/W_alt = {lb:.9f}")

    # Periodic 16-site Majumdar-Ghosh chain positive control (g=0.5 -> E0 = -6, deg = 2)
    print("\n--- Periodic 16-site Majumdar-Ghosh chain ---")
    mg_bw = [((i, (i + 1) % N), 1.0) for i in range(N)] + [((i, (i + 2) % N), 0.5) for i in range(N)]
    H_mg = build_sparse_H(st0, idx0, mg_bw)
    ev_mg = np.sort(spla.eigsh(H_mg, k=4, which="SA", tol=1e-12)[0])
    print(f"  lowest 4 M=0 energies: {[round(float(x), 12) for x in ev_mg]}")


if __name__ == "__main__":
    verify_2x2()
    verify_4x4()
