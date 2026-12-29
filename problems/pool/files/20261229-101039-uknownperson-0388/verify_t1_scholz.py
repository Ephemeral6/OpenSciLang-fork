"""Independent verification of Scholz et al. (2024, HESS 28, 2401-2419) Table 2 vs Table 4.

Data values in TABLE2 and TABLE4 were extracted directly from the publisher JATS XML
(hess-28-2401-2024.xml, table-wrap Ch1.T2 and Ch1.T4) and cross-checked against the PDF.
PREPRINT_NDVI was extracted from EGUsphere preprint egusphere-2023-1115 Table 2 (pp. 20-21).
"""

import itertools
import math
import time
import numpy as np

# (crop, patch, pos, ndvi_0520, ndvi_0531, ndvi_0706, temp_0531, slope)
TABLE2 = [
    ("Winter barley", 81, "West", 0.874, 0.182, 0.926, 20.57, 2.01),
    ("Winter barley", 81, "East", 0.875, 0.180, 0.927, 20.43, 1.94),
    ("Winter oats", 95, "East", 0.838, 0.208, 0.834, 27.25, 1.36),
    ("Winter oats", 95, "West", 0.838, 0.213, 0.840, 27.85, 1.15),
    ("Winter oats", 115, "West", 0.756, 0.278, 0.845, 23.70, 1.28),
    ("Winter oats", 115, "East", 0.783, 0.281, 0.863, 25.12, 0.43),
    ("Winter rye", 89, "West", 0.796, 0.263, 0.856, 22.39, 1.74),
    ("Winter rye", 89, "East", 0.787, 0.206, 0.822, 24.95, 1.67),
    ("Lupine", 90, "West", 0.185, 0.395, 0.710, 26.31, 1.40),
    ("Lupine", 90, "East", 0.203, 0.391, 0.733, 24.96, 1.27),
    ("Lupine", 110, "West", 0.090, 0.563, 0.635, 26.98, 1.88),
    ("Lupine", 110, "East", 0.090, 0.567, 0.639, 26.76, 2.50),
    ("Maize", 51, "West", -0.099, 0.654, 0.181, 35.44, 0.82),
    ("Maize", 51, "East", -0.096, 0.638, 0.217, 35.29, 0.93),
    ("Maize", 102, "West", -0.077, 0.714, 0.175, 37.88, 0.88),
    ("Maize", 102, "East", -0.058, 0.728, 0.178, 38.03, 0.90),
    ("Soy", 12, "West", -0.107, 0.748, 0.166, 34.87, 1.71),
    ("Soy", 12, "East", -0.108, 0.723, 0.162, 34.44, 1.11),
    ("Soy", 66, "West", -0.115, 0.730, 0.144, 35.09, 2.40),
    ("Soy", 66, "East", -0.114, 0.661, 0.147, 34.39, 2.13),
    ("Sunflower", 96, "West", -0.109, 0.816, 0.211, 33.76, 0.59),
    ("Sunflower", 96, "East", -0.101, 0.827, 0.229, 34.70, 0.69),
    ("Sunflower", 105, "West", 0.178, 0.610, 0.564, 29.79, 1.04),
    ("Sunflower", 105, "East", 0.030, 0.696, 0.399, 34.53, 1.00),
]

# Preprint Table 2 NDVI on 31 May 2021 keyed by (patch, pos)
PREPRINT_NDVI = {
    (81, "West"): 0.93, (81, "East"): 0.93,
    (89, "West"): 0.85, (89, "East"): 0.82,
    (95, "East"): 0.83, (95, "West"): 0.85,
    (115, "West"): 0.88, (115, "East"): 0.84,
    (96, "West"): 0.20, (96, "East"): 0.20,
    (105, "West"): 0.65, (105, "East"): 0.34,
    (90, "West"): 0.71, (90, "East"): 0.72,
    (110, "West"): 0.73, (110, "East"): 0.65,
    (51, "West"): 0.20, (51, "East"): 0.27,
    (102, "West"): 0.19, (102, "East"): 0.18,
    (12, "West"): 0.18, (12, "East"): 0.16,
    (66, "West"): 0.15, (66, "East"): 0.15,
}

# Table 4: variable -> [all, 0.3m, 0.6m, 0.9m]
DEPTHS = ["all", "0.3m", "0.6m", "0.9m"]
TABLE4 = {
    "T":    [-0.853, -0.881, -0.909, -0.916],
    "0520": [0.836,  0.904,  0.837,  0.907],
    "0531": [0.899,  0.945,  0.944,  0.946],
    "0706": [-0.860, -0.898, -0.917, -0.913],
}
VARS = ["T", "0520", "0531", "0706"]
ROUND_EPS = 0.0005

def pair_psd_interval(ra, rb, eps=ROUND_EPS):
    """Widest allowed interval for r_ab given |r_aL - ra| <= eps, |r_bL - rb| <= eps."""
    # Evaluate extremes over the 4 corners and any interior boundary where r_ab_lo/hi is extremal.
    # For fixed r_aL, r_bL: lo = r_aL*r_bL - sqrt((1-r_aL^2)(1-r_bL^2)),
    # hi = r_aL*r_bL + sqrt((1-r_aL^2)(1-r_bL^2)).
    # Using cos(theta_a +/- theta_b), extrema over theta intervals occur at endpoints or theta_a=theta_b.
    ta_lo, ta_hi = math.acos(min(1.0, ra + eps)), math.acos(max(-1.0, ra - eps))
    tb_lo, tb_hi = math.acos(min(1.0, rb + eps)), math.acos(max(-1.0, rb - eps))
    # lo = cos(ta + tb), hi = cos(ta - tb)
    # min of cos(ta + tb) on [ta_lo+tb_lo, ta_hi+tb_hi]
    s_lo, s_hi = ta_lo + tb_lo, ta_hi + tb_hi
    if s_lo <= math.pi <= s_hi:
        min_lo = -1.0
    else:
        min_lo = min(math.cos(s_lo), math.cos(s_hi))
    # max of cos(ta - tb) on [ta_lo-tb_hi, ta_hi-tb_lo]
    d_lo, d_hi = ta_lo - tb_hi, ta_hi - tb_lo
    if d_lo <= 0.0 <= d_hi:
        max_hi = 1.0
    else:
        max_hi = max(math.cos(d_lo), math.cos(d_hi))
    return min_lo, max_hi

def gen_deletions_by_sum(n_pos, max_per_pos, max_total):
    """Return dict: s -> ndarray shape (K, n_pos) of int8 deletion counts summing to s."""
    res = {}
    def rec(idx, rem, cur):
        if idx == n_pos:
            s = max_total - rem
            res.setdefault(s, []).append(cur.copy())
            return
        lim = min(max_per_pos, rem)
        for v in range(lim + 1):
            cur.append(v)
            rec(idx + 1, rem - v, cur)
            cur.pop()
    # More efficient iterative generation
    states = {0: np.zeros((1, n_pos), dtype=np.int8)}
    for i in range(n_pos):
        new_states = {}
        for s, arr in states.items():
            for d in range(min(max_per_pos, max_total - s) + 1):
                ns = s + d
                if d == 0:
                    block = arr
                else:
                    block = arr.copy()
                    block[:, i] = d
                if ns in new_states:
                    new_states[ns].append(block)
                else:
                    new_states[ns] = [block]
        states = {s: np.vstack(blocks) for s, blocks in new_states.items()}
    return states

def build_half_moments(X_half, d_states, base_weight):
    """Precompute additive sums for each deletion-sum bucket.
    X_half shape (12, 4): [T, n0520, n0531, n0706].
    For each deletion state d, weight w = base_weight - d.
    We store: sum_w (scalar), sum_x (K, 4), sum_xx (K, 10) upper triangle of 4x4.
    """
    n_pos = X_half.shape[0]
    pairs = [(i, j) for i in range(4) for j in range(i, 4)]
    XX = np.column_stack([X_half[:, i] * X_half[:, j] for i, j in pairs])  # (12, 10)
    out = {}
    for s, d_arr in d_states.items():
        w = (base_weight - d_arr).astype(np.float64)  # (K, 12)
        sx = w @ X_half   # (K, 4)
        sxx = w @ XX      # (K, 10)
        sw = n_pos * base_weight - s
        out[s] = (sw, sx, sxx)
    return out

def inv4_sym_batch(R):
    """Vectorized symmetric 4x4 inverse via block / numpy.linalg.inv in batch."""
    return np.linalg.inv(R)

def main():
    t0 = time.time()
    X = np.array([[r[6], r[3], r[4], r[5]] for r in TABLE2], dtype=np.float64)  # T, 0520, 0531, 0706
    # Center and scale columns ONLY for numerical conditioning (correlation & q are invariant!).
    mu = X.mean(axis=0)
    sd = X.std(axis=0)
    Xs = (X - mu) / sd

    # 1. Basic descriptive checks
    print("=== 1. Descriptive & Phenology Checks ===")
    winter = TABLE2[:8]
    summer = TABLE2[8:20]
    # Note rows 8..11 are Lupine, 12..19 Maize/Soy, 20..23 Sunflower!
    print("Winter cereals (n=8):")
    print("  Printed 05-20 range:", min(r[3] for r in winter), max(r[3] for r in winter))
    print("  Printed 05-31 range:", min(r[4] for r in winter), max(r[4] for r in winter))
    print("  Printed 07-06 range:", min(r[5] for r in winter), max(r[5] for r in winter))
    print("  Temp 05-31 range:", min(r[6] for r in winter), max(r[6] for r in winter))
    ms_rows = [r for r in TABLE2 if r[0] in ("Maize", "Soy", "Sunflower")]
    print("Maize/Soy/Sunflower (n=12):")
    print("  Printed 05-20 range:", min(r[3] for r in ms_rows), max(r[3] for r in ms_rows))
    print("  Printed 05-31 range:", min(r[4] for r in ms_rows), max(r[4] for r in ms_rows))
    print("  Printed 07-06 range:", min(r[5] for r in ms_rows), max(r[5] for r in ms_rows))
    print("  Temp 05-31 range:", min(r[6] for r in ms_rows), max(r[6] for r in ms_rows))

    R0 = np.corrcoef(X.T)
    print(f"Printed r(T, 0520) = {R0[0,1]:+.6f}, r(T, 0531) = {R0[0,2]:+.6f}, r(T, 0706) = {R0[0,3]:+.6f}")
    print(f"Printed r(0520,0531) = {R0[1,2]:+.6f}, r(0520,0706) = {R0[1,3]:+.6f}, r(0531,0706) = {R0[2,3]:+.6f}")

    # Preprint comparison
    p_vals = np.array([PREPRINT_NDVI[(r[1], r[2])] for r in TABLE2], dtype=np.float64)
    print("\nPreprint 31 May NDVI comparison (n=24):")
    for col_idx, name in [(1, "printed 05-20"), (2, "printed 05-31"), (3, "printed 07-06")]:
        v = X[:, col_idx]
        r = np.corrcoef(p_vals, v)[0, 1]
        mae = np.mean(np.abs(p_vals - v))
        print(f"  vs {name:14s}: r = {r:+.6f}, MAE = {mae:.6f}")

    # All 6 permutations: perm = (i0, i1, i2) means true (0520, 0531, 0706) <- printed (i0, i1, i2)
    perms = list(itertools.permutations([1, 2, 3]))
    perm_names = {
        (1, 2, 3): "printed (0520,0531,0706)",
        (1, 3, 2): "swap 0531<->0706 (0520,0706,0531)",
        (2, 1, 3): "swap 0520<->0531 (0531,0520,0706)",
        (2, 3, 1): "cyc (0531,0706,0520)",
        (3, 1, 2): "cyc (0706,0520,0531)",
        (3, 2, 1): "swap 0520<->0706 (0706,0531,0520)",
    }

    print("\nPhenology counts across 6 permutations:")
    for p in perms:
        w_peak = 0
        w_exc = []
        for r in winter:
            vals = [r[2 + p[0]], r[2 + p[1]], r[2 + p[2]]]
            if vals[1] > vals[0] and vals[1] > vals[2]:
                w_peak += 1
            else:
                w_exc.append((r[0], r[1], r[2], vals))
        s_mono = sum(
            1 for r in ms_rows
            if r[2 + p[0]] < r[2 + p[1]] < r[2 + p[2]]
        )
        print(f"  {perm_names[p]:34s}: winter_peak_0531={w_peak}/8, summer_mono_inc={s_mono}/12")
        if p == (1, 3, 2):
            for e in w_exc:
                print(f"    exception: {e}")
    # Also check winter peak using preprint 31 May NDVI + printed 0520 & 0531 (as 0706)
    w_peak_pre = 0
    for r in winter:
        v0520, v0531, v0706 = r[3], PREPRINT_NDVI[(r[1], r[2])], r[4]
        if v0531 > v0520 and v0531 > v0706:
            w_peak_pre += 1
    print(f"  Using preprint 05-31 NDVI + printed 05-20/05-31(as 07-06): winter_peak_0531={w_peak_pre}/8")

    # 2. Exact pairwise bounds + joint q check
    # Verify pairwise formula with 20,000 random 24x3 matrices
    rng = np.random.default_rng(42)
    viol = 0
    for _ in range(20000):
        Z = rng.standard_normal((24, 3))
        C = np.corrcoef(Z.T)
        lo, hi = pair_psd_interval(C[0, 2], C[1, 2], eps=0.0)
        if C[0, 1] < lo - 1e-12 or C[0, 1] > hi + 1e-12:
            viol += 1
    print(f"\nRandom 24x3 PSD formula control (20,000 trials): violations = {viol}")

    # Precompute pairwise indices in upper triangle 10-vector:
    # (0,0):0, (0,1):1, (0,2):2, (0,3):3, (1,1):4, (1,2):5, (1,3):6, (2,2):7, (2,3):8, (3,3):9
    off_pairs = [(0, 1, 1), (0, 2, 2), (0, 3, 3), (1, 2, 5), (1, 3, 6), (2, 3, 8)]
    diag_idx = [0, 4, 7, 9]

    # Build c vectors for all (depth, perm)
    # In printed coordinates (T, col1, col2, col3), if perm=(p0,p1,p2) puts col p0 in slot 0520,
    # col p1 in slot 0531, col p2 in slot 0706, then c_printed[p0] = TABLE4["0520"], etc.
    c_vecs = np.zeros((4, 6, 4), dtype=np.float64)
    for d_idx in range(4):
        for p_idx, p in enumerate(perms):
            c_vecs[d_idx, p_idx, 0] = TABLE4["T"][d_idx]
            c_vecs[d_idx, p_idx, p[0]] = TABLE4["0520"][d_idx]
            c_vecs[d_idx, p_idx, p[1]] = TABLE4["0531"][d_idx]
            c_vecs[d_idx, p_idx, p[2]] = TABLE4["0706"][d_idx]

    # Also compute no-deletion q for all (depth, perm)
    print("\n=== 2. No-Deletion (n=24) Joint q = c^T R^-1 c ===")
    R0_inv = np.linalg.inv(R0)
    for p_idx, p in enumerate(perms):
        qs = [float(c_vecs[d, p_idx] @ R0_inv @ c_vecs[d, p_idx]) for d in range(4)]
        print(f"  {perm_names[p]:34s}: " + ", ".join(f"{DEPTHS[d]}={qs[d]:.4f}" for d in range(4)))

    # Helper to run exact sweep
    def run_sweep(label, max_per_pos, base_weight, exact_del_only, target_del):
        dL = gen_deletions_by_sum(12, max_per_pos, target_del)
        dR = gen_deletions_by_sum(12, max_per_pos, target_del)
        mL = build_half_moments(Xs[:12], dL, base_weight)
        mR = build_half_moments(Xs[12:], dR, base_weight)
        r_min = np.full(6, np.inf)
        r_max = np.full(6, -np.inf)
        q_min = np.full((4, 6), np.inf)
        total_combos = 0

        # Enumerate pairs of deletion sums (sl, sr)
        sums_pairs = []
        for sl in sorted(mL):
            for sr in sorted(mR):
                tot = sl + sr
                if exact_del_only:
                    if tot == target_del:
                        sums_pairs.append((sl, sr))
                else:
                    if tot <= target_del:
                        sums_pairs.append((sl, sr))

        CHUNK = 25000
        for sl, sr in sums_pairs:
            swL, sxL, sxxL = mL[sl]
            swR, sxR, sxxR = mR[sr]
            n_tot = swL + swR
            kL, kR = sxL.shape[0], sxR.shape[0]
            total_combos += kL * kR
            # Make smaller loop outer
            if kL <= kR:
                outer_x, outer_xx = sxL, sxxL
                inner_x, inner_xx = sxR, sxxR
            else:
                outer_x, outer_xx = sxR, sxxR
                inner_x, inner_xx = sxL, sxxL
            kO, kI = outer_x.shape[0], inner_x.shape[0]
            # Vectorize in chunks of inner_x so (kO_sub * kI) <= CHUNK
            o_step = max(1, CHUNK // kI)
            for oi in range(0, kO, o_step):
                o_end = min(kO, oi + o_step)
                ox = outer_x[oi:o_end]    # (b, 4)
                oxx = outer_xx[oi:o_end]  # (b, 10)
                if o_end - oi == 1:
                    SX = ox + inner_x
                    SXX = oxx + inner_xx
                else:
                    # Wait: keep RAM tiny by looping inner in chunks if needed
                    SX = (ox[:, None, :] + inner_x[None, :, :]).reshape(-1, 4)
                    SXX = (oxx[:, None, :] + inner_xx[None, :, :]).reshape(-1, 10)
                M = SX.shape[0]
                if M > 60000:
                    # Shouldn't happen when o_step = max(1, CHUNK // kI) unless kI > 60000
                    pass
                inv_n = 1.0 / n_tot
                # Variances
                v0 = SXX[:, 0] - SX[:, 0] * SX[:, 0] * inv_n
                v1 = SXX[:, 4] - SX[:, 1] * SX[:, 1] * inv_n
                v2 = SXX[:, 7] - SX[:, 2] * SX[:, 2] * inv_n
                v3 = SXX[:, 9] - SX[:, 3] * SX[:, 3] * inv_n
                s0, s1, s2, s3 = np.sqrt(v0), np.sqrt(v1), np.sqrt(v2), np.sqrt(v3)
                # Correlations (6,)
                r01 = (SXX[:, 1] - SX[:, 0] * SX[:, 1] * inv_n) / (s0 * s1)
                r02 = (SXX[:, 2] - SX[:, 0] * SX[:, 2] * inv_n) / (s0 * s2)
                r03 = (SXX[:, 3] - SX[:, 0] * SX[:, 3] * inv_n) / (s0 * s3)
                r12 = (SXX[:, 5] - SX[:, 1] * SX[:, 2] * inv_n) / (s1 * s2)
                r13 = (SXX[:, 6] - SX[:, 1] * SX[:, 3] * inv_n) / (s1 * s3)
                r23 = (SXX[:, 8] - SX[:, 2] * SX[:, 3] * inv_n) / (s2 * s3)
                rs = (r01, r02, r03, r12, r13, r23)
                for k, rv in enumerate(rs):
                    mn = float(rv.min())
                    mx = float(rv.max())
                    if mn < r_min[k]:
                        r_min[k] = mn
                    if mx > r_max[k]:
                        r_max[k] = mx
                # Build (M, 4, 4) correlation matrix for joint q
                R = np.empty((M, 4, 4), dtype=np.float64)
                R[:, 0, 0] = R[:, 1, 1] = R[:, 2, 2] = R[:, 3, 3] = 1.0
                R[:, 0, 1] = R[:, 1, 0] = r01
                R[:, 0, 2] = R[:, 2, 0] = r02
                R[:, 0, 3] = R[:, 3, 0] = r03
                R[:, 1, 2] = R[:, 2, 1] = r12
                R[:, 1, 3] = R[:, 3, 1] = r13
                R[:, 2, 3] = R[:, 3, 2] = r23
                # Solve R X = C for all 24 RHS vectors at once (reshaped (4, 24))
                # C_all shape (4, 24)
                if label == "all":
                    C_mat = c_vecs[0].T  # (4, 6)
                    sol = np.linalg.solve(R, np.broadcast_to(C_mat, (M, 4, 6)))
                    qvals = np.einsum("ij,mij->mj", C_mat, sol)  # (M, 6)
                    mins = qvals.min(axis=0)
                    q_min[0] = np.minimum(q_min[0], mins)
                else:
                    C_mat = c_vecs[1:].reshape(18, 4).T  # (4, 18)
                    sol = np.linalg.solve(R, np.broadcast_to(C_mat, (M, 4, 18)))
                    qvals = np.einsum("ij,mij->mj", C_mat, sol)  # (M, 18)
                    mins = qvals.min(axis=0).reshape(3, 6)
                    q_min[1:] = np.minimum(q_min[1:], mins)
        return total_combos, r_min, r_max, q_min

    # Check if we should do full exact sweep for q_min with chunking for speed
    t1 = time.time()
    n_all, rmin_all, rmax_all, qmin_all = run_sweep("all", max_per_pos=3, base_weight=3, exact_del_only=True, target_del=8)
    print(f"\n=== 3. Exact Full-Depth Sweep (combos={n_all:,}, elapsed={time.time()-t1:.2f}s) ===")
    t2 = time.time()
    n_one, rmin_one, rmax_one, qmin_one = run_sweep("one", max_per_pos=1, base_weight=1, exact_del_only=False, target_del=8)
    print(f"=== 4. Exact Single-Depth Sweep (combos={n_one:,}, elapsed={time.time()-t2:.2f}s) ===")

    pair_labels = ["(T,0520)", "(T,0531)", "(T,0706)", "(0520,0531)", "(0520,0706)", "(0531,0706)"]
    print("\nExact r_ab ranges (printed column labels):")
    for k, pl in enumerate(pair_labels):
        print(f"  {pl:12s} | all: [{rmin_all[k]:+.4f}, {rmax_all[k]:+.4f}] | single: [{rmin_one[k]:+.4f}, {rmax_one[k]:+.4f}]")

    print("\n=== 5. Pairwise 24-test Compatibility & Gaps ===")
    for p_idx, p in enumerate(perms):
        fail_count = 0
        gaps_all = []
        gaps_one = []
        for d_idx in range(4):
            rmin, rmax = (rmin_all, rmax_all) if d_idx == 0 else (rmin_one, rmax_one)
            c = c_vecs[d_idx, p_idx]
            for k, (i, j, _) in enumerate(off_pairs):
                lo, hi = pair_psd_interval(c[i], c[j])
                gap = max(lo - rmax[k], rmin[k] - hi, 0.0)
                if gap > 0:
                    fail_count += 1
                    if d_idx == 0:
                        gaps_all.append((pair_labels[k], gap))
                    else:
                        gaps_one.append((DEPTHS[d_idx], pair_labels[k], gap))
        print(f"  {perm_names[p]:34s}: incompatible = {fail_count}/24")
        if gaps_all:
            gvals = [g for _, g in gaps_all]
            print(f"    all-depth gap range: {min(gvals):.4f} - {max(gvals):.4f} ({len(gvals)} pairs)")
        if gaps_one:
            gvals = [g for _, _, g in gaps_one]
            print(f"    single-depth gap range: {min(gvals):.4f} - {max(gvals):.4f} ({len(gvals)} tests)")

    print("\n=== 6. Exact Minimum Joint q = c^T R^-1 c ===")
    for p_idx, p in enumerate(perms):
        vals = [qmin_all[0, p_idx], qmin_one[1, p_idx], qmin_one[2, p_idx], qmin_one[3, p_idx]]
        print(f"  {perm_names[p]:34s}: all={vals[0]:.4f}, 0.3m={vals[1]:.4f}, 0.6m={vals[2]:.4f}, 0.9m={vals[3]:.4f}")

    print(f"\nTotal runtime: {time.time()-t0:.2f}s")

if __name__ == "__main__":
    main()
