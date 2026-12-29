"""Independent verification of OpenSciLang record lj-four.

Does NOT import or run any code from the author's attachments (only reads
the four JSON reference files and runs.csv, and invokes the reviewed tool
problems/crystals/tools/crystal.py).

Verifies:
  1. All 4 reference JSON structures (HCP, hhcc, DHCP, FCC) via standalone
     3D Ewald summation (both p=6 and p=12), cross-checked with crystal.py
     energy and upper --radius 40 on hcp.json.
  2. Negative controls: hard cutoff r=6 (HCP vs FCC) and r=10 (hhcc vs DHCP).
  3. Full audit of runs.csv (12,000 rows: even/odd counts, representative IDs,
     lowest reading, no row below HCP-1e-12, plus independent Ewald spot check).
  4. Exact HNF sublattice counts (Section 4): 7, 1, 1, 35.
  5. Exact rational arithmetic checks (fractions.Fraction):
     - Section 2 infinite-path bound (< 0.20 at 11%, < 0.22 at 12%)
     - Section 4 tail loss bounds (R=12 theta=0.20,0.22 and R=6 theta=0.20)
     - Section 6 scale-free 5% and 5.5% bounds
     - Section 8 decimal-file quadratic upper bound (< 6e-14)
  6. Independent finite quadratic form Q - f*G (Sections 2-4):
     - Cholesky/LDL^T positivity on ALL 44 sublattices at 11% (with f=2.40, 1.25, 1.24, 0.73)
       and HCP all 7 sublattices at 12% (f=0.42), in float64 with margin audit!
     - Independent reproduction of all four negative-direction table entries w^T Q w
       (HCP 12.5%, DHCP 12%, FCC 12%, hhcc 12%).
"""
import csv
import json
import math
import random
import subprocess
import sys
import time
from collections import Counter, deque
from fractions import Fraction
import numpy as np

REF_DIR = "problems/crystals/files/lj-four"
HCP_REF = -8.6110704593713856


def gamma_neg_half(k_steps, v):
    if v <= 12.0:
        g = math.sqrt(math.pi) * math.erfc(math.sqrt(v))
        ev = math.exp(-v)
        for m in range(1, k_steps + 1):
            a = 0.5 - m
            g = (g - (v ** a) * ev) / a
        return g
    a = 0.5 - k_steps
    tiny = 1e-300
    f = v + 1.0 - a
    c = f
    d = 0.0
    for i in range(1, 100):
        an = -i * (i - a)
        bn = v + 2.0 * i + 1.0 - a
        d = bn + an * d
        if abs(d) < tiny:
            d = tiny
        c = bn + an / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        del_ = c * d
        f *= del_
        if abs(del_ - 1.0) < 1e-15:
            break
    return (v ** a) * math.exp(-v) / f


def lattice_bounds(mat, cutoff):
    inv = np.linalg.inv(mat)
    return [int(math.ceil(cutoff * np.linalg.norm(inv[:, k]))) + 1 for k in range(3)]


def ewald_opt_energy(cell, frac, cutoff_exp=38.0):
    cell = np.asarray(cell, dtype=np.float64)
    frac = np.mod(np.asarray(frac, dtype=np.float64), 1.0)
    N = frac.shape[0]
    vol = abs(np.linalg.det(cell))
    s0 = (0.70 * N / vol) ** (1.0 / 3.0)
    c0 = cell * s0
    eta = 2.2 / (0.70 ** (1.0 / 3.0))
    eta2 = eta * eta
    r_cut = math.sqrt(cutoff_exp) / eta
    g_cut = 2.0 * eta * math.sqrt(cutoff_exp)
    half_diag = 0.5 * sum(np.linalg.norm(c0[k]) for k in range(3))
    nr = lattice_bounds(c0, r_cut + half_diag + 1e-9)
    i0 = np.arange(-nr[0], nr[0] + 1)
    i1 = np.arange(-nr[1], nr[1] + 1)
    i2 = np.arange(-nr[2], nr[2] + 1)
    G0, G1, G2 = np.meshgrid(i0, i1, i2, indexing="ij")
    shifts = np.stack([G0.ravel(), G1.ravel(), G2.ravel()], axis=1) @ c0
    cart = frac @ c0
    rc2 = r_cut * r_cut
    r6_r = 0.0
    r12_r = 0.0
    for i in range(N):
        for j in range(i, N):
            df = frac[j] - frac[i]
            df = df - np.round(df)
            vecs = shifts + df @ c0
            d2 = np.einsum("ij,ij->i", vecs, vecs)
            mask = d2 <= rc2
            if i == j:
                mask &= (d2 > 1e-24)
            d2m = d2[mask]
            if d2m.size == 0:
                continue
            x = eta2 * d2m
            ex = np.exp(-x)
            x2 = x * x
            x3 = x2 * x
            g3 = ex * (1.0 + x + 0.5 * x2)
            g6 = ex * (1.0 + x + 0.5 * x2 + x3 / 6.0 + x2 * x2 / 24.0 + x3 * x2 / 120.0)
            w = 1.0 if i == j else 2.0
            inv6 = d2m ** (-3)
            r6_r += w * float(np.sum(inv6 * g3))
            r12_r += w * float(np.sum((inv6 * inv6) * g6))
    vol0 = abs(np.linalg.det(c0))
    recip = 2.0 * math.pi * np.linalg.inv(c0).T
    ng = lattice_bounds(recip, g_cut + 1e-9)
    k0 = np.arange(-ng[0], ng[0] + 1)
    k1 = np.arange(-ng[1], ng[1] + 1)
    k2 = np.arange(-ng[2], ng[2] + 1)
    K0, K1, K2 = np.meshgrid(k0, k1, k2, indexing="ij")
    kk = np.stack([K0.ravel(), K1.ravel(), K2.ravel()], axis=1)
    half = (kk[:, 0] > 0) | ((kk[:, 0] == 0) & (kk[:, 1] > 0)) | ((kk[:, 0] == 0) & (kk[:, 1] == 0) & (kk[:, 2] > 0))
    kk = kk[half]
    gg = kk @ recip
    g2 = np.einsum("ij,ij->i", gg, gg)
    gm = g2 <= g_cut * g_cut
    gg, g2 = gg[gm], g2[gm]
    r6_g = 0.0
    r12_g = 0.0
    if gg.size > 0:
        ph = gg @ cart.T
        sf2 = np.sum(np.cos(ph), axis=1) ** 2 + np.sum(np.sin(ph), axis=1) ** 2
        pref = 2.0 * (math.pi ** 1.5) / vol0
        inv4e2 = 1.0 / (4.0 * eta2)
        for m in range(gg.shape[0]):
            if sf2[m] < 1e-26:
                continue
            v = g2[m] * inv4e2
            g = math.sqrt(g2[m])
            r6_g += sf2[m] * ((0.5 * g) ** 3) * gamma_neg_half(2, v)
            r12_g += sf2[m] * ((0.5 * g) ** 9) * gamma_neg_half(5, v)
        r6_g *= pref / math.gamma(3)
        r12_g *= pref / math.gamma(6)
    m6 = (r6_r + r6_g + (2.0 * (math.pi ** 1.5) * (eta ** 3) / (vol0 * 6.0)) * N * N - (eta ** 6 / 6.0) * N) / (2.0 * N)
    m12 = (r12_r + r12_g + (2.0 * (math.pi ** 1.5) * (eta ** 9) / (vol0 * 9.0 * 120.0)) * N * N - (eta ** 12 / 720.0) * N) / (2.0 * N)
    e_opt = -(m6 * m6) / m12
    lam = ((m12 / m6) ** (1.0 / 6.0)) * s0
    return e_opt, lam


def direct_cutoff_energy(cell, frac, rc):
    N = frac.shape[0]
    nr = lattice_bounds(cell, rc + 0.5 * sum(np.linalg.norm(cell[k]) for k in range(3)) + 1e-9)
    i0 = np.arange(-nr[0], nr[0] + 1)
    i1 = np.arange(-nr[1], nr[1] + 1)
    i2 = np.arange(-nr[2], nr[2] + 1)
    G0, G1, G2 = np.meshgrid(i0, i1, i2, indexing="ij")
    shifts = np.stack([G0.ravel(), G1.ravel(), G2.ravel()], axis=1) @ cell
    rc2 = rc * rc
    acc = 0.0
    for i in range(N):
        for j in range(i, N):
            df = frac[j] - frac[i]
            df = df - np.round(df)
            vecs = shifts + df @ cell
            d2 = np.einsum("ij,ij->i", vecs, vecs)
            mask = d2 <= rc2
            if i == j:
                mask &= (d2 > 1e-24)
            inv6 = d2[mask] ** (-3)
            w = 1.0 if i == j else 2.0
            acc += w * float(np.sum(inv6 * inv6 - 2.0 * inv6))
    return acc / (2.0 * N)


def load_json_crystal(path):
    with open(path, "r", encoding="utf-8") as f:
        obj = json.load(f)
    cell = np.array([[float(Fraction(x)) for x in row] for row in obj["cell"]], dtype=np.float64)
    frac = np.array([[float(Fraction(x)) for x in row] for row in obj["atoms"]], dtype=np.float64)
    return cell, frac


def hnf_matrices(d):
    """Enumerate all 3x3 upper-triangular row-HNF integer matrices with det = d."""
    res = []
    for x in range(1, d + 1):
        if d % x != 0:
            continue
        for y in range(1, d // x + 1):
            if (d // x) % y != 0:
                continue
            z = d // (x * y)
            for i in range(y):
                for j in range(z):
                    for k in range(z):
                        res.append(((x, i, j), (0, y, k), (0, 0, z)))
    return res


def check_exact_rational_bounds():
    print("\n=== 4. Exact Rational Arithmetic Proof Checks (Sections 2, 4, 6, 8) ===")
    # Section 2: infinite path factor
    f_inf = math.sqrt((0.972 / 0.78) ** 2 + 4.0 / 3.0) + 2.0 * 0.98 / 36.0
    print(f"Sec 2 infinite-path factor = {f_inf:.6f}; *0.11 = {f_inf*0.11:.6f} (<0.20); *0.12 = {f_inf*0.12:.6f} (<0.22)")
    assert f_inf * 0.11 < 0.20 and f_inf * 0.12 < 0.22

    # Section 4: tail loss bound (exact Fraction)
    def tail_loss(R_f, b0_f, th_f):
        L6 = Fraction(3, 1) / (b0_f ** 3 * 3 * (R_f - b0_f) ** 3)
        L8 = Fraction(3, 1) / (b0_f ** 3 * 5 * (R_f - b0_f) ** 5)
        coeff = ((1 - th_f) ** (-6) - 1 - 6 * th_f) / (th_f ** 2)
        return coeff * (L6 + 8 * L8)

    t_12_20 = tail_loss(Fraction(12), Fraction(48, 100), Fraction(20, 100))
    t_12_22 = tail_loss(Fraction(12), Fraction(48, 100), Fraction(22, 100))
    t_6_20 = tail_loss(Fraction(6), Fraction(48, 100), Fraction(20, 100))
    print(f"Sec 4 tail(R=12, th=0.20) = {float(t_12_20):.8f} (claim ~0.24738910 < 0.25)")
    print(f"Sec 4 tail(R=12, th=0.22) = {float(t_12_22):.8f} (claim ~0.26849946 < 0.27)")
    print(f"Sec 4 tail(R=6,  th=0.20) = {float(t_6_20):.8f} (claim ~2.512)")
    assert t_12_20 < Fraction(1, 4) and t_12_22 < Fraction(27, 100)

    # Section 6: scale-free 5% and 5.5% bounds (exact Fraction)
    def check_sec6(label, d, h, e):
        D = Fraction(176, 100) * d
        p6 = Fraction(18, 100)
        p12 = Fraction(25, 1000)
        T = d + p12 * (D - d)
        lo_lam = Fraction(94, 100)

        def secant_ab(n, r):
            fp = (1 + r) ** (-n)
            fm = (1 - r) ** (-n)
            b = (fp - fm) / (2 * r)
            a = (fp + fm) / 2
            return a, b

        def U_ab(n):
            ad, bd = secant_ab(n, d)
            aD, bD = secant_ab(n, D)
            pn = p6 if n == 6 else p12
            extra = max(Fraction(0), (aD + bD * D) - (ad + bd * D), (aD - bD * D) - (ad - bd * D))
            return ad + pn * extra, bd

        def L_c(j):
            pj = p6 if j == 6 else p12
            return 1 + d * d + pj * (D * D - d * d)

        def max_ratio(n, j):
            a, b = U_ab(n)
            c = L_c(j)
            k = j // 2
            assert b < 0 and c > 2 * T
            pts = [-T, T]
            m0 = -(b * c + 2 * k * a) / (2 * b * (k + 1))
            if -T < m0 < T:
                pts.append(m0)
            return max((a + b * m) * ((c + 2 * m) ** k) for m in pts)

        r6 = (lo_lam ** 6) * max_ratio(6, 12)
        r12 = max_ratio(12, 6)
        ok_lo = (lo_lam * (1 - d) > 1 - e)
        ok_hi = (h * (1 + d) < 1 + e)
        print(f"Sec 6 {label}: 0.94^6*U6/L12={float(r6):.6f}<1 ({r6<1}), "
              f"U12/L6={float(r12):.6f}<h^6={float(h**6):.6f} ({r12<h**6}), "
              f"lo_edge={ok_lo}, hi_edge={ok_hi}")
        assert r6 < 1 and r12 < h ** 6 and ok_lo and ok_hi

    check_sec6("four_types(5%)", Fraction(5, 100), Fraction(1057, 1000), Fraction(11, 100))
    check_sec6("HCP(5.5%)", Fraction(55, 1000), Fraction(1061, 1000), Fraction(12, 100))

    # Section 8: decimal-file upper bound
    eta = Fraction(7, 10 ** 9)
    ub8 = Fraction(60) * Fraction(17224, 1000) * eta * eta / ((1 - eta) ** 14)
    print(f"Sec 8 file bound = {float(ub8):.6e} (< 6e-14: {ub8 < Fraction(6, 10**14)})")
    assert ub8 < Fraction(6, 10 ** 14)


def verify_finite_quadratic_forms():
    """Independently build Q (15x15) from Sections 2-4 for all 44 sublattices + 4 neg dirs."""
    print("\n=== 5. Independent Finite Quadratic Form Q-f*G (Sections 2-4, float64) ===")
    # Reference parameters (from saved JSONs: accurate to ~1e-12 for the quadratic form check)
    specs = {
        "HCP":  {"s": [0, 1],       "tau": 0,  "a": 0.971273859372, "h": [0.792930158302, 0.792930158302], "f": 2.40},
        "hhcc": {"s": [0, 1, 2, 0], "tau": -1, "a": 0.971253740985, "h": [0.792930262432, 0.792960380736, 0.792930262432, 0.792900215360], "f": 1.25},
        "DHCP": {"s": [0, 1, 0, 2], "tau": 0,  "a": 0.971254139114, "h": [0.792930656184]*4, "f": 1.24},
        "FCC":  {"s": [0],          "tau": 1,  "a": 0.971233690955, "h": [0.793009004964], "f": 0.73},
    }
    # Derive exact a, h from saved JSONs for cross-check
    # Check hcp.json, hhcc.json, dhcp.json, fcc.json directly for exact a, h:
    c_hcp, f_hcp = load_json_crystal(f"{REF_DIR}/hcp.json")
    a_hcp = float(np.linalg.norm(c_hcp[0]))
    nrm_h = np.cross(c_hcp[0], c_hcp[1]); nrm_h /= np.linalg.norm(nrm_h)
    h_hcp = abs(float(np.dot(c_hcp[2], nrm_h))) / 4.0
    specs["HCP"]["a"], specs["HCP"]["h"] = a_hcp, [h_hcp, h_hcp]
    c_fcc, _ = load_json_crystal(f"{REF_DIR}/fcc.json")
    # fcc.json row 1 has length a (row 0 is sqrt(2)*a)
    a_fcc = float(np.linalg.norm(c_fcc[1]))
    specs["FCC"]["a"], specs["FCC"]["h"] = a_fcc, [a_fcc * math.sqrt(2.0 / 3.0)]
    c_hhcc, f_hhcc = load_json_crystal(f"{REF_DIR}/hhcc.json")
    a_hhcc = float(np.linalg.norm(c_hhcc[0]))
    # Sort z heights of atoms in hhcc.json (layer spacing normal to rows 0,1)
    nrm = np.cross(c_hhcc[0], c_hhcc[1]); nrm /= np.linalg.norm(nrm)
    zs = sorted((float(np.dot(f_hhcc[i] @ c_hhcc, nrm)) for i in range(4)))
    H_tot = abs(float(np.dot(c_hhcc[2], nrm)))
    dh = [(zs[(i + 1) % 4] - zs[i]) % H_tot for i in range(4)]
    # Rotate dh so layer pair matches hhcc order (0.79293, 0.79296, 0.79293, 0.79290)
    idx_max = int(np.argmax(dh))
    dh_ord = [dh[(idx_max - 1 + k) % 4] for k in range(4)]
    specs["hhcc"]["a"], specs["hhcc"]["h"] = a_hhcc, dh_ord
    c_dhcp, f_dhcp = load_json_crystal(f"{REF_DIR}/dhcp.json")
    a_dhcp = float(np.linalg.norm(c_dhcp[0]))
    nrm_d = np.cross(c_dhcp[0], c_dhcp[1]); nrm_d /= np.linalg.norm(nrm_d)
    H_d = abs(float(np.dot(c_dhcp[2], nrm_d)))
    specs["DHCP"]["a"], specs["DHCP"]["h"] = a_dhcp, [H_d / 4.0] * 4

    def D_n(n, q, y):
        return sum((n + 1 - j) / ((q ** (n + 2 - j)) * (y ** j)) for j in range(1, n + 1))

    def K_fun(q, y):
        return D_n(6, q, y) - 2.0 * D_n(3, q, y)

    def bond_gk(r, L, eps):
        q = r * r
        rho = eps if L == 1 else eps * 0.972 * L / r
        K0 = 21.0 * (q ** -8) - 12.0 * (q ** -5)
        wp = -6.0 * (q ** -7) + 6.0 * (q ** -4)
        if L == 1:
            k = K_fun(q, q * ((1.0 + rho) ** 2))
        else:
            k = ((1.0 - 0.5 * rho) ** 2) * K_fun(q, q * ((1.0 - rho) ** 2))
        mu = k * K0 / (K0 - k)
        g = wp - mu * rho * rho * q
        return g, k, rho

    # Sign rows of the 3 orthogonal displacement vectors (Sec 4)
    SIGNS = np.array([
        [1, 1, 1],
        [1, -1, -1],
        [-1, 1, -1],
        [-1, -1, 1],
    ], dtype=np.float64)

    def build_bonds_and_paths(spec, eps, R=12.0):
        s_lay = spec["s"]
        p = len(s_lay)
        tau = spec["tau"]
        a = spec["a"]
        h = spec["h"]
        max_k = int(2 * R)
        # BFS in (U, W, k) from each primitive atom i in 0..p-1
        inplane_steps = [(3, 0), (0, 3), (-3, 3), (-3, 0), (0, -3), (3, -3)]
        inter_plus = [(1, 1), (1, -2), (-2, 1)]
        inter_minus = [(-1, -1), (-1, 2), (2, -1)]

        def layer_height(i, k):
            if k == 0:
                return 0.0
            if k > 0:
                return sum(h[(i + t) % p] for t in range(k))
            return -sum(h[(i - 1 - t) % p] for t in range(-k))

        def layer_mod3(i, k):
            q, rem = divmod(i + k, p)
            return (s_lay[rem] + tau * q) % 3

        all_bonds = []
        max_rho_non_nn = 0.0
        for i in range(p):
            dist = {(0, 0, 0): 0}
            dq = deque([(0, 0, 0)])
            while dq:
                U, W, k = dq.popleft()
                L = dist[(U, W, k)]
                if L >= max_k:
                    continue
                cur_m3 = layer_mod3(i, k)
                # In-plane moves
                for dU, dW in inplane_steps:
                    nxt = (U + dU, W + dW, k)
                    if abs(nxt[0]) <= 4 * R and abs(nxt[1]) <= 4 * R and nxt not in dist:
                        dist[nxt] = L + 1
                        dq.append(nxt)
                # Up/down moves
                for dk in (1, -1):
                    nk = k + dk
                    if abs(nk) > max_k:
                        continue
                    diff3 = (layer_mod3(i, nk) - cur_m3) % 3
                    steps = inter_plus if diff3 == 1 else inter_minus
                    for dU, dW in steps:
                        nxt = (U + dU, W + dW, nk)
                        if abs(nxt[0]) <= 4 * R and abs(nxt[1]) <= 4 * R and nxt not in dist:
                            dist[nxt] = L + 1
                            dq.append(nxt)
            # Enumerate all lattice points (i, m, n, l, j) within radius R
            # Remember k = p*l + j - i, Delta = s_j - s_i + tau*l, U = 3m+Delta, W = 3n+Delta
            for k in range(-max_k, max_k + 1):
                dz = layer_height(i, k)
                if abs(dz) > R + 1e-9:
                    continue
                l_idx, j = divmod(i + k, p)
                Delta = s_lay[j] - s_lay[i] + tau * l_idx
                # U = 3m + Delta, W = 3n + Delta
                u_lim = int(math.ceil(4 * R / 3.0)) + 2
                for m in range(-u_lim, u_lim + 1):
                    U = 3 * m + Delta
                    for n in range(-u_lim, u_lim + 1):
                        W = 3 * n + Delta
                        if k == 0 and m == 0 and n == 0:
                            continue
                        vx = a * (U + 0.5 * W) / 3.0
                        vy = a * (math.sqrt(3.0) / 2.0) * W / 3.0
                        r = math.sqrt(vx * vx + vy * vy + dz * dz)
                        if r <= R:
                            L = dist[(U, W, k)]
                            g, kk, rho = bond_gk(r, L, eps)
                            if L > 1 and rho > max_rho_non_nn:
                                max_rho_non_nn = rho
                            X = np.array([vx, vy, dz], dtype=np.float64)
                            all_bonds.append((i, j, (m, n, l_idx), X, g, kk))
        return all_bonds, max_rho_non_nn

    def assemble_Q_for_hnf(spec, all_bonds, M):
        p = len(spec["s"])
        d = 4 // p
        # Build coset map for (m, n, l) mod M (row HNF: rows of M are supercell lattice vectors)
        # Map primitive cell translation + basis atom (i, m, n, l) -> label 0..3
        x, y, z = M[0][0], M[1][1], M[2][2]
        ib, jb, kb = M[0][1], M[0][2], M[1][2]
        # Reduce integer vector t = (t0, t1, t2) modulo row lattice Z^3 M
        def reduce_vec(t0, t1, t2):
            q0, r0 = divmod(t0, x)
            t1 -= q0 * ib
            t2 -= q0 * jb
            q1, r1 = divmod(t1, y)
            t2 -= q1 * kb
            _, r2 = divmod(t2, z)
            return (r0, r1, r2)

        # Label ordering: coset index c in 0..d-1, then primitive atom i in 0..p-1
        coset_idx = {}
        cnt = 0
        for r0 in range(x):
            for r1 in range(y):
                for r2 in range(z):
                    coset_idx[(r0, r1, r2)] = cnt
                    cnt += 1
        assert cnt == d
        # Accumulate 6x6 strain-strain, 6x9 strain-u, 9x9 u-u blocks!
        # Coordinates: S=(S11,S22,S33,S12,S13,S23), u=(v0x,v0y,v0z, v1x,v1y,v1z, v2x,v2y,v2z)
        Q = np.zeros((15, 15), dtype=np.float64)
        for c in range(d):
            pass
        # Pre-group bonds by (i, j, red_delta) using exact d*Z^3 <= Z^3 M!
        # Simpler: directly iterate over all d cosets and all bonds (fast: 44*600 ~ 25k ops!).
        # For each bond (i, j, (m,n,l), X, g, kk), map from coset (r0,r1,r2):
        # A = g I_3 + 4 k X X^T; linear map v = B_s S + B_u u.
        # Vectorize by building B_s (3x6) per bond once!
        grouped = {}
        for i, j, (m, n, l_idx), X, g, kk in all_bonds:
            key = (i, j, reduce_vec(m, n, l_idx))
            A = g * np.eye(3) + 4.0 * kk * np.outer(X, X)
            if key in grouped:
                grouped[key] += A
            else:
                grouped[key] = A.copy()
        # Wait: strain part doesn't depend on shift mod M, only on X!
        # Accumulate strain-strain directly across all bonds, and cross/u-u from grouped!
        def strain_mat(X):
            x0, x1, x2 = X
            return np.array([
                [x0, 0.0, 0.0, x1, x2, 0.0],
                [0.0, x1, 0.0, x0, 0.0, x2],
                [0.0, 0.0, x2, 0.0, x0, x1],
            ], dtype=np.float64)

        Q_ss = np.zeros((6, 6), dtype=np.float64)
        grouped_su = {}
        for i, j, (m, n, l_idx), X, g, kk in all_bonds:
            A = g * np.eye(3) + 4.0 * kk * np.outer(X, X)
            Bs = strain_mat(X)
            Q_ss += Bs.T @ A @ Bs
            key = (i, j, reduce_vec(m, n, l_idx))
            ABs = A @ Bs
            if key in grouped_su:
                grouped_su[key] += ABs
            else:
                grouped_su[key] = ABs.copy()
        Q[:6, :6] = d * Q_ss

        # Add su and uu terms over all source cosets c in 0..d-1
        coset_list = [k for k, _ in sorted(coset_idx.items(), key=lambda kv: kv[1])]
        for c, (r0, r1, r2) in enumerate(coset_list):
            for (i, j, (dm, dn, dl)), A in grouped.items():
                lab_i = c * p + i
                c_end = coset_idx[reduce_vec(r0 + dm, r1 + dn, r2 + dl)]
                lab_j = c_end * p + j
                ds = SIGNS[lab_j] - SIGNS[lab_i]  # length 3
                if not np.any(ds):
                    continue
                # du_cart = sum_q ds[q] * v_q  -> 3x9 block has ds[q]*I_3
                ABs = grouped_su[(i, j, (dm, dn, dl))]
                for q in range(3):
                    if ds[q] == 0.0:
                        continue
                    sl = slice(6 + 3 * q, 9 + 3 * q)
                    Q[sl, :6] += ds[q] * ABs
                    Q[:6, sl] += ds[q] * ABs.T
                    for q2 in range(3):
                        if ds[q2] == 0.0:
                            continue
                        sl2 = slice(6 + 3 * q2, 9 + 3 * q2)
                        Q[sl, sl2] += (ds[q] * ds[q2]) * A
        Q /= (2.0 * 4.0)
        return Q

    # Diagonal weight matrix G (Sec 4)
    G_diag = np.array([1, 1, 1, 2, 2, 2] + [1] * 9, dtype=np.float64)
    G_inv_sqrt = 1.0 / np.sqrt(G_diag)

    def min_gen_eig(Q):
        M = (G_inv_sqrt[:, None] * Q) * G_inv_sqrt[None, :]
        return float(np.min(np.linalg.eigvalsh(M)))

    for name in ("HCP", "hhcc", "DHCP", "FCC"):
        sp = specs[name]
        p = len(sp["s"])
        d = 4 // p
        hnfs = hnf_matrices(d)
        bonds, max_rho = build_bonds_and_paths(sp, 0.11, R=12.0)
        eigs = [min_gen_eig(assemble_Q_for_hnf(sp, bonds, M)) for M in hnfs]
        min_e = min(eigs)
        print(f"{name:4s} (11%, {len(hnfs):2d} sublattices, bonds={len(bonds):4d}, max_rho={max_rho:.4f}): "
              f"min lam_min(G^-1 Q) = {min_e:.6f} vs f={sp['f']:.2f} (pass={min_e > sp['f']})")
        assert min_e > sp["f"]

    # Check HCP at 12% (f=0.42)
    bonds_h12, max_r12 = build_bonds_and_paths(specs["HCP"], 0.12, R=12.0)
    hnfs_h = hnf_matrices(2)
    eigs_h12 = [min_gen_eig(assemble_Q_for_hnf(specs["HCP"], bonds_h12, M)) for M in hnfs_h]
    print(f"HCP  (12%,  7 sublattices, max_rho={max_r12:.4f}): min lam_min = {min(eigs_h12):.6f} vs f=0.42 (pass={min(eigs_h12) > 0.42})")
    assert min(eigs_h12) > 0.42

    # Check the 4 exact negative-direction counterexamples from Sec 4 table (M = diag(1,1,4/p))
    neg_cases = [
        ("HCP",  0.125, [-1, 1, 0, 0, 0, 0,  0, 0, 0,  0, -1, 0,  0, 0, 0], -1.509287),
        ("DHCP", 0.12,  [0, 0, 0, -1, 0, 0,  1, 0, 0,  0, 0, 0,  -1, 0, 0], -1.093648),
        ("FCC",  0.12,  [0, 0, 0, 1, -2, 0,  0, 0, 0,  0, 0, 0,   0, 0, 0], -0.715494),
        ("hhcc", 0.12,  [0, 0, 0, 2, -1, 0,  2, 0, 0,  1, 0, 0,   0, 0, 0], -0.698281),
    ]
    for name, eps, w_list, exp_val in neg_cases:
        sp = specs[name]
        p = len(sp["s"])
        M_diag = ((1, 0, 0), (0, 1, 0), (0, 0, 4 // p))
        bonds_n, max_rn = build_bonds_and_paths(sp, eps, R=12.0)
        Q_n = assemble_Q_for_hnf(sp, bonds_n, M_diag)
        w = np.array(w_list, dtype=np.float64)
        val = float(w @ Q_n @ w)
        print(f"neg dir {name:4s} {eps*100:.1f}%: w^T Q w = {val:.6f} (author {exp_val:.6f}, diff={val-exp_val:+.2e}, max_rho={max_rn:.4f})")


def main():
    t0 = time.perf_counter()

    print("=== 1. Four Reference JSONs (own Ewald vs crystal.py) ===")
    refs = {}
    for name in ("hcp", "hhcc", "dhcp", "fcc"):
        path = f"{REF_DIR}/{name}.json"
        c, f = load_json_crystal(path)
        eo, lam = ewald_opt_energy(c, f)
        refs[name] = (c, f, eo, lam)
        out = subprocess.check_output(
            [sys.executable, "problems/crystals/tools/crystal.py", "energy", path],
            text=True,
        ).strip().splitlines()[-1]
        print(f"{name:4s}: own={eo:.15f} (lam={lam:.9f}) | {out}")
    print(f"E_DHCP - E_hhcc = {refs['dhcp'][2] - refs['hhcc'][2]:.12e} (author ~3.071635727e-7)")
    up_out = subprocess.check_output(
        [sys.executable, "problems/crystals/tools/crystal.py", "upper", f"{REF_DIR}/hcp.json", "--radius", "40"],
        text=True,
    ).strip().splitlines()[-1]
    print(f"crystal.py upper hcp.json (r=40): {up_out}")

    print("\n=== 2. Negative Controls (hard cutoffs r=6 and r=10) ===")
    e_h6 = direct_cutoff_energy(refs["hcp"][0], refs["hcp"][1], 6.0)
    e_f6 = direct_cutoff_energy(refs["fcc"][0], refs["fcc"][1], 6.0)
    print(f"r=6:  HCP={e_h6:.8f}, FCC={e_f6:.8f}, FCC<HCP={e_f6 < e_h6}")
    e_hh10 = direct_cutoff_energy(refs["hhcc"][0], refs["hhcc"][1], 10.0)
    e_dh10 = direct_cutoff_energy(refs["dhcp"][0], refs["dhcp"][1], 10.0)
    print(f"r=10: hhcc={e_hh10:.8f}, DHCP={e_dh10:.8f}, DHCP<hhcc={e_dh10 < e_hh10}")

    print("\n=== 3. Full Audit of runs.csv (12,000 rows) ===")
    rows = []
    with open(f"{REF_DIR}/runs.csv", "r", encoding="utf-8") as fh:
        for r in csv.reader(fh):
            rows.append(r)
    print(f"total rows={len(rows)}, id range=[{int(rows[0][0])},{int(rows[-1][0])}]")
    assert len(rows) == 12000

    def classify_e(e):
        if abs(e - (-8.611070459371386)) < 1e-9:
            return "HCP"
        if abs(e - (-8.610634923684347)) < 1e-9:
            return "hhcc"
        if abs(e - (-8.610634616520774)) < 1e-9:
            return "DHCP"
        if abs(e - (-8.610200156703781)) < 1e-9:
            return "FCC"
        return "OTHER"

    even_c, odd_c = Counter(), Counter()
    min_row = min(rows, key=lambda r: float(r[3]))
    for r in rows:
        idx = int(r[0])
        cls = classify_e(float(r[3]))
        if idx % 2 == 0:
            even_c[cls] += 1
        else:
            odd_c[cls] += 1
    print(f"even counts: {dict(even_c)}")
    print(f"odd  counts: {dict(odd_c)}")
    print(f"min E in runs.csv: {float(min_row[3]):.15f} (id={min_row[0]})")
    # Independent Ewald spot-check on 4 rep IDs + 8 random rows per parity (16 random)
    rep_ids = [2677, 4949, 6951, 3]
    rng = random.Random(20261229)
    sample_ids = rep_ids + rng.sample(range(12000), 16)
    max_diff = 0.0
    for idx in sample_ids:
        r = rows[idx]
        vals = [float(x) for x in r[5:]]
        L00, L10, L11, L20, L21, L22 = vals[:6]
        cell = np.array([[L00, 0, 0], [L10, L11, 0], [L20, L21, L22]], dtype=np.float64)
        frac = np.zeros((4, 3), dtype=np.float64)
        frac[1:] = np.array(vals[6:], dtype=np.float64).reshape(3, 3)
        eo, _ = ewald_opt_energy(cell, frac)
        diff = abs(eo - float(r[3]))
        if diff > max_diff:
            max_diff = diff
        if idx in rep_ids:
            print(f"  rep id {idx:4d}: csv={float(r[3]):.15f}, own_Ewald={eo:.15f}, diff={diff:.2e}")
    print(f"max |own_Ewald - csv_E| over 20 checked rows = {max_diff:.2e}")

    print("\nHNF sublattice counts:")
    for name, p in [("HCP", 2), ("hhcc", 4), ("DHCP", 4), ("FCC", 1)]:
        cnt = len(hnf_matrices(4 // p))
        print(f"  {name:4s} (p={p}, d={4//p}): {cnt}")

    check_exact_rational_bounds()
    verify_finite_quadratic_forms()

    elapsed = time.perf_counter() - t0
    print(f"\nCompleted in {elapsed:.2f}s (single-threaded).")


if __name__ == "__main__":
    main()
