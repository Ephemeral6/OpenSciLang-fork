import json
import math
import sys
import time
from fractions import Fraction as Fr
import numpy as np

t0 = time.perf_counter()
BASE = sys.argv[1] if len(sys.argv) > 1 else "."

A_STR = "0.971273859360120079"
H_STR = "0.792930158304216437"
A_VAL = float(A_STR)
H_VAL = float(H_STR)
AF = Fr(A_STR)
HF = Fr(H_STR)
S3 = math.sqrt(3.0)

# D3h generators on (m1, m2, k) and 3x3 orthogonal matrices
def g_c3(b):
    m1, m2, k = b
    e = k % 2
    return (-m1 - m2 - e, m1, k)

def g_sh(b):
    m1, m2, k = b
    return (m1, m2, -k)

def g_sv(b):
    m1, m2, k = b
    return (m2, m1, k)

R_C3 = np.array([[-0.5, -S3 / 2.0, 0.0], [S3 / 2.0, -0.5, 0.0], [0.0, 0.0, 1.0]])
R_SH = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, -1.0]])
R_SV = np.array([[0.5, S3 / 2.0, 0.0], [S3 / 2.0, -0.5, 0.0], [0.0, 0.0, 1.0]])
GENS = [(g_c3, R_C3), (g_sh, R_SH), (g_sv, R_SV)]

def build_d3h():
    elems = [((), np.eye(3))]
    probe = (3, 1, 1)
    seen = {probe}
    frontier = [((), np.eye(3), probe)]
    while frontier:
        nxt = []
        for word, mat, img in frontier:
            for gi, (gf, rg) in enumerate(GENS):
                img2 = gf(img)
                if img2 not in seen:
                    seen.add(img2)
                    w2 = word + (gi,)
                    m2 = rg @ mat
                    elems.append((w2, m2))
                    nxt.append((w2, m2, img2))
        frontier = nxt
    return elems

def apply_word(word, b):
    for gi in word:
        b = GENS[gi][0](b)
    return b

def bond_vec(m1, m2, k):
    e = k % 2
    i = 2 * m1 + m2 + e
    j = 3 * m2 + e
    return np.array([A_VAL * i / 2.0, S3 * A_VAL * j / 6.0, H_VAL * k])

def q_exact(m1, m2, k):
    e = k % 2
    i = 2 * m1 + m2 + e
    j = 3 * m2 + e
    return AF * AF * (3 * i * i + j * j) / 12 + HF * HF * k * k

def enum_bonds_np(R_max):
    # Vectorized single-threaded enumeration of all (m1, m2, k) with 0 < r <= R_max
    k_max = int(math.floor(R_max / H_VAL)) + 1
    m2_lim = int(math.floor(2.0 * R_max / (S3 * A_VAL))) + 2
    m1_lim = int(math.floor(R_max / A_VAL)) + m2_lim // 2 + 3
    R2 = R_max * R_max + 1e-12
    m1s = np.arange(-m1_lim, m1_lim + 1, dtype=np.int32)
    m2s = np.arange(-m2_lim, m2_lim + 1, dtype=np.int32)
    M1, M2 = np.meshgrid(m1s, m2s, indexing="ij")
    M1 = M1.ravel()
    M2 = M2.ravel()
    out_b = []
    out_x = []
    for k in range(-k_max, k_max + 1):
        e = k % 2
        i = 2 * M1 + M2 + e
        j = 3 * M2 + e
        x = (A_VAL * 0.5) * i
        y = (S3 * A_VAL / 6.0) * j
        z = H_VAL * k
        r2 = x * x + y * y + z * z
        mask = (r2 > 1e-12) & (r2 <= R2)
        if np.any(mask):
            idx = np.nonzero(mask)[0]
            out_b.append(np.column_stack([M1[idx], M2[idx], np.full(idx.size, k, dtype=np.int32)]))
            out_x.append(np.column_stack([x[idx], y[idx], np.full(idx.size, z, dtype=np.float64)]))
    return np.vstack(out_b), np.vstack(out_x)

def V_lj(r):
    inv6 = r ** -6
    return inv6 * inv6 - 2.0 * inv6

def Vp_lj(r):
    return -12.0 * (r ** -13) + 12.0 * (r ** -7)

def Dn(n, q, y):
    return sum((n + 1 - j) / (q ** (n + 2 - j) * y ** j) for j in range(1, n + 1))

def Kf(q, y):
    return Dn(6, q, y) - 2.0 * Dn(3, q, y)

def wp(q):
    return -6.0 / (q ** 7) + 6.0 / (q ** 4)

def analytic_M(X, rho):
    q = float(np.dot(X, X))
    r = math.sqrt(q)
    y_lo = (r - rho) ** 2
    Klo = Kf(q, y_lo)
    eps = rho / (2.0 * r)
    kk = Klo * (1.0 + eps)
    g = wp(q) + Klo * (1.0 + 1.0 / eps) * rho * rho
    return g * np.eye(3) + 4.0 * kk * np.outer(X, X), Klo, y_lo

print("== 1. HCP geometry, w'''(y) threshold, D3h group, and first-order force cancellation ==")
# w(y) = y^-6 - 2y^-3 -> w'''(y) = -336 y^-9 + 120 y^-6 = 0 at y^3 = 336/120 = 14/5
y3_zero = (14.0 / 5.0) ** (1.0 / 3.0)
print(f"w'''(y) >= 0 for y >= (14/5)^(1/3) = {y3_zero:.12f} < 1.41  [EXACT]")
assert y3_zero < 1.41
G = build_d3h()
assert len(G) == 12
print(f"|D3h| = {len(G)}")

b12, x12 = enum_bonds_np(12.0)
r12 = np.linalg.norm(x12, axis=1)
# Force sum for r <= 12
Vp12 = Vp_lj(r12)
fsum = np.sum((Vp12 / r12)[:, None] * x12, axis=0)
print(f"Bonds r<=12: {len(b12)}; |sum V'(r) X_hat| = {np.linalg.norm(fsum):.3e} (cancellation)")
assert np.linalg.norm(fsum) < 1e-13

# Exact free bond count r <= 2.9
b29_mask = r12 <= 2.9 + 1e-9
n_b29 = int(np.sum(b29_mask))
print(f"Bonds r<=2.9: {n_b29} (expected 146)")
assert n_b29 == 146

# Fibonacci sphere directions for pairwise admissibility spot checks
def fib_sphere(n_pts):
    idx = np.arange(n_pts, dtype=np.float64) + 0.5
    phi = np.arccos(1.0 - 2.0 * idx / n_pts)
    theta = math.pi * (1.0 + math.sqrt(5.0)) * idx
    return np.column_stack([np.sin(phi) * np.cos(theta), np.sin(phi) * np.sin(theta), np.cos(phi)])

dirs = fib_sphere(400)
s_fracs = np.linspace(0.05, 1.0, 10)

# Helper for far-tail integral bound r > R_cut with disjoint balls of radius r_ball
# Using author's upper bound formula m_bar(r) <= 12*(2r+rho)^2*(r-rho)^-10 - w'(r^2)
# and L(m1,m2,k) = |k| + max(|m1|,|m2|,|m1+m2|)
def m_bar_np(r, rho):
    q = r * r
    wp_q = -6.0 * (q ** -7) + 6.0 * (q ** -4)
    return 12.0 * ((2.0 * r + rho) ** 2) * ((r - rho) ** -10) - wp_q

def compute_tail_tau(delta_val, R_F, R_cut=40.0):
    rho = 2.0 * delta_val * A_VAL
    k_max = int(math.floor(R_cut / H_VAL)) + 1
    m2_lim = int(math.floor(2.0 * R_cut / (S3 * A_VAL))) + 2
    m1_lim = int(math.floor(R_cut / A_VAL)) + m2_lim // 2 + 3
    m1s = np.arange(-m1_lim, m1_lim + 1, dtype=np.int32)
    m2s = np.arange(-m2_lim, m2_lim + 1, dtype=np.int32)
    M1, M2 = np.meshgrid(m1s, m2s, indexing="ij")
    M1 = M1.ravel()
    M2 = M2.ravel()
    L_xy = np.maximum(np.maximum(np.abs(M1), np.abs(M2)), np.abs(M1 + M2)).astype(np.float64)
    R_F2 = R_F * R_F
    R_c2 = R_cut * R_cut
    sum_in = 0.0
    sum_out = 0.0
    n_tail_bonds = 0
    for k in range(-k_max, k_max + 1):
        e = k % 2
        i = 2 * M1 + M2 + e
        j = 3 * M2 + e
        x = (A_VAL * 0.5) * i
        y = (S3 * A_VAL / 6.0) * j
        z = H_VAL * k
        r2 = x * x + y * y + z * z
        mask = (r2 > R_F2) & (r2 <= R_c2)
        if not np.any(mask):
            continue
        r = np.sqrt(r2[mask])
        mb = m_bar_np(r, rho)
        wp_q = -6.0 * (r ** -14) + 6.0 * (r ** -8)
        g_lo = wp_q - 12.0 * (rho * rho + 2.0 * r * rho) * ((r - rho) ** -10)
        assert np.all(g_lo > 0.0), "transverse coefficient not positive on tail"
        ak = float(abs(k))
        lxy = L_xy[mask]
        lx = ak + lxy
        sum_in += float(np.dot(mb, lx * lxy))
        sum_out += float(np.sum(mb * lx) * ak)
        n_tail_bonds += int(r.size)
    # Rigorous disjoint-ball packing bound for r > R_cut (ball radius r_b = 0.4855 < 0.97118/2)
    rb = 0.4855
    vb = (4.0 / 3.0) * math.pi * (rb ** 3)
    umin = R_cut - 2.0 * rb
    c_mb = 12.0 * ((2.0 + rho / R_cut) ** 2) * ((1.0 - rho / R_cut) ** -10)
    # For |X| = r > R_cut, L_xy <= (2/(sqrt(3)*a))*r + 1, |k| <= r/h -> L_X <= (2/(sqrt(3)*a) + 1/h)*r + 1
    c_in = 2.0 / (S3 * A_VAL)
    c_out = 1.0 / H_VAL
    c_l = c_in + c_out + 1.0 / R_cut
    def tail_int(cx_eff):
        # int_{umin}^inf (4*pi/vb) * u^2 * (1 + rb/umin)^2 * c_mb * c_l * cx_eff * u^-6 du
        return (4.0 * math.pi / vb) * ((1.0 + rb / umin) ** 2) * c_mb * c_l * cx_eff / (3.0 * umin ** 3)
    tail_int_in = tail_int(c_in + 1.0 / R_cut)
    tail_int_out = tail_int(c_out)
    tau_in = (sum_in + tail_int_in) / 6.0
    tau_out = (sum_out + tail_int_out) / 6.0
    return max(tau_in, tau_out), tau_in, tau_out, n_tail_bonds, tail_int_in / 6.0, tail_int_out / 6.0

# Coarse Brillouin zone wedge check: Gamma-K-M x [0, pi/(2h)]
# Reciprocal vectors for planar lattice a*(1,0), a*(1/2, sqrt(3)/2):
# K = (4*pi/(3a), 0), M = (pi/a, pi/(sqrt(3)*a))
def check_case(fname, R_F, c_prime, c_target, exp_analytic):
    d = json.load(open(f"{BASE}/20261228-144232-gavinnull-25d8/{fname}", encoding="utf-8"))
    delta = float(d["delta"])
    rho = 2.0 * delta * A_VAL
    print(f"\n== 2. Case delta={delta}, R_F={R_F}, c'={c_prime} ({fname}) ==")

    # Build equivariant free-bond matrices
    reps = {}
    tot_orb = 0
    min_pair_margin = 1e9
    neg_ctrl_viol = 0.0
    for o in d["orbits"]:
        b0 = tuple(o["rep"])
        mv = [float(Fr(str(v)).limit_denominator(10**12)) for v in o["M"]]
        N = np.array([[mv[0], mv[3], mv[4]], [mv[3], mv[1], mv[5]], [mv[4], mv[5], mv[2]]])
        eta = float(Fr(str(o["eta"])))
        ext = list(G)
        if b0[2] % 2 == 0:
            ext = ext + [(w + ("neg",), R) for w, R in G]
        def act(word, b):
            neg = "neg" in word
            b2 = apply_word(tuple(x for x in word if x != "neg"), b)
            return (-b2[0], -b2[1], -b2[2]) if neg else b2
        stab = [R for w, R in ext if act(w, b0) == b0]
        Ms = sum(R @ N @ R.T for R in stab) / len(stab) - eta * np.eye(3)
        cnt = 0
        for w, R in ext:
            b = act(w, b0)
            if b not in reps:
                reps[b] = R @ Ms @ R.T
                cnt += 1
        assert cnt == o["size"], (b0, cnt, o["size"])
        tot_orb += cnt

        # Pairwise admissibility spot check on representative bond b0
        X0 = bond_vec(*b0)
        r0 = float(np.linalg.norm(X0))
        Xhat = X0 / r0
        V0 = V_lj(r0)
        Vp0 = Vp_lj(r0)
        v_dir = dirs
        quad = np.einsum("ij,jk,ik->i", v_dir, Ms, v_dir)
        for sf in s_fracs:
            s = sf * rho
            vs = s * v_dir
            dists = np.linalg.norm(X0[None, :] + vs, axis=1)
            phi = V_lj(dists) - V0 - Vp0 * (vs @ Xhat)
            margin = float(np.min(phi - (s * s) * quad))
            min_pair_margin = min(min_pair_margin, margin)
            if sf == 1.0:
                neg_margin = float(np.min(phi - (s * s) * 1.15 * quad))
                neg_ctrl_viol = min(neg_ctrl_viol, neg_margin)

    assert tot_orb == 146 and len(reps) == 146
    print(f"Orbit sizes sum = {tot_orb} (17 orbits, exact match)")
    print(f"Sampled pair margin min (400 dirs x 10 radii, 17 reps): {min_pair_margin:+.6e} (neg ctrl 1.15xM: {neg_ctrl_viol:+.6e})")

    # Build all bonds r <= R_F
    mask_rf = r12 <= R_F + 1e-9
    b_rf = b12[mask_rf]
    x_rf = x12[mask_rf]
    n_analytic = 0
    same_X = []
    same_M = []
    cross_X = []
    cross_M = []
    nn_same_X = []
    nn_cross_X = []
    min_y_lo = 1e9
    max_K_lo = -1e9
    for idx in range(len(b_rf)):
        bt = (int(b_rf[idx, 0]), int(b_rf[idx, 1]), int(b_rf[idx, 2]))
        Xv = x_rf[idx]
        if bt in reps:
            Mv = reps[bt]
            if float(np.linalg.norm(Xv)) < 1.0:
                if bt[2] % 2 == 0:
                    nn_same_X.append(Xv)
                else:
                    nn_cross_X.append(Xv)
        else:
            Mv, Klo, ylo = analytic_M(Xv, rho)
            n_analytic += 1
            min_y_lo = min(min_y_lo, ylo)
            max_K_lo = max(max_K_lo, Klo)
        if bt[2] % 2 == 0:
            same_X.append(Xv)
            same_M.append(Mv)
        else:
            cross_X.append(Xv)
            cross_M.append(Mv)
    assert n_analytic == exp_analytic, (n_analytic, exp_analytic)
    assert min_y_lo > 1.41 and max_K_lo < 0.0
    print(f"Analytic bonds (2.9 < r <= {R_F}): {n_analytic} (expected {exp_analytic}), min(r-rho)^2={min_y_lo:.6f} > 1.41, max K_lo={max_K_lo:.3e} < 0")
    print(f"NN counts: same={len(nn_same_X)}, cross={len(nn_cross_X)}")

    same_X = np.array(same_X)
    same_M = np.array(same_M)
    cross_X = np.array(cross_X)
    cross_M = np.array(cross_M)
    nn_same_X = np.array(nn_same_X)
    nn_cross_X = np.array(nn_cross_X)

    # k=0 optical block: sum_cross M_X - 6*c'*I
    opt_blk = np.sum(cross_M, axis=0) - 6.0 * c_prime * np.eye(3)
    opt_min = float(np.min(np.linalg.eigvalsh(opt_blk)))
    print(f"k=0 optical block min eigenvalue (c'={c_prime}): {opt_min:+.9f} > 0")
    assert opt_min > 0.0

    # Coarse Bloch wedge scan on Gamma-K-M x [0, pi/(2h)]
    sum_cross_M = np.sum(cross_M, axis=0)
    K_pt = np.array([4.0 * math.pi / (3.0 * A_VAL), 0.0])
    M_pt = np.array([math.pi / A_VAL, math.pi / (S3 * A_VAL)])
    kzs = np.linspace(0.0, math.pi / (2.0 * H_VAL), 5)
    min_eig = 1e9
    min_k = None
    n_k = 0
    for u_i in np.linspace(0.0, 1.0, 7):
        for v_i in np.linspace(0.0, 1.0 - u_i, 7):
            kxy = u_i * K_pt + v_i * M_pt
            for kz in kzs:
                kv = np.array([kxy[0], kxy[1], kz])
                if float(np.linalg.norm(kv)) < 0.05:
                    continue
                ws = 1.0 - np.cos(same_X @ kv)
                D = np.tensordot(ws, same_M, axes=1) + sum_cross_M
                ph = np.exp(1j * (cross_X @ kv))
                C = np.tensordot(ph, cross_M, axes=1)
                P = np.block([[D, -C], [-C.conj().T, D]])
                gd = (np.sum(1.0 - np.cos(nn_same_X @ kv)) + 6.0) * np.eye(3)
                gc = np.sum(np.exp(1j * (nn_cross_X @ kv))) * np.eye(3)
                Gk = np.block([[gd, -gc], [-gc.conj().T, gd]])
                ev = float(np.min(np.linalg.eigvalsh(P - c_prime * Gk)))
                if ev < min_eig:
                    min_eig = ev
                    min_k = kv
                n_k += 1
    print(f"Coarse Bloch wedge scan ({n_k} pts, |k|>=0.05): min eig(A(k)) = {min_eig:+.6f} at k=({min_k[0]:.3f},{min_k[1]:.3f},{min_k[2]:.3f})")
    assert min_eig > 0.0

    # Far-tail tau
    tau, tau_in, tau_out, nt, tint_in, tint_out = compute_tail_tau(delta, R_F, 40.0)
    print(f"Far-tail (R_F={R_F}<r<=40: {nt} bonds + r>40 ball-int): tau_in={tau_in:.9f} (int={tint_in:.3e}), tau_out={tau_out:.9f} (int={tint_out:.3e}), tau={tau:.9f}")
    print(f"Combined constant c' - tau = {c_prime - tau:.9f} > {c_target}  (ok={c_prime - tau > c_target})")
    assert c_prime - tau > c_target

check_case("fam_0.085.json", 12, 0.115, 0.068, 10980)
check_case("fam_0.08.json", 10, 0.226, 0.150, 6382)
print(f"\nTotal elapsed: {time.perf_counter() - t0:.2f}s")
