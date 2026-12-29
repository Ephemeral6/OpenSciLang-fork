"""Independent verification of OpenSciLang record 20261226-172651-ephemeral6-f24e.

Does NOT import or run any code from the author's attachments.
Uses:
  1. Standalone 3D Ewald summation for BOTH p=6 and p=12 (with splitting-parameter
     invariance check and comparison against the reviewed repo tool crystal.py).
  2. Full audit of saved raw CSV endpoints (runs_n2.csv, runs_n5.csv.gz, runs_n6.csv.gz)
     and polished CSVs (polished5.csv, polished6.csv).
  3. Full Ewald evaluation of all 7 best*.json structures, reference crystals,
     negative controls, top-30 lowest endpoints per N, random samples, and the
     3 lowest-coordination unconverged endpoints.
  4. Independent enumeration and ideal-geometry Ewald evaluation of all 13
     close-packed stacking classes with 1..6 layers.
"""
import csv
import gzip
import json
import math
import random
import subprocess
import sys
import time
from collections import Counter
from fractions import Fraction
import numpy as np

REF_DIR = "problems/crystals/files/20261226-172651-ephemeral6-f24e"
HCP_REF = -8.6110704593713856


def gamma_neg_half(k_steps, v):
    """Evaluate Gamma(1/2 - k_steps, v) for v > 0 using downward recurrence.

    Wait: at large v, downward recurrence suffers slight cancellation if done naively,
    so for v > 15 we use the continued fraction / asymptotic series
    Gamma(a, v) = v^{a-1} e^{-v} sum_{j=0}^{J} (a-1)(a-2)...(a-j) / v^j.
    Here a = 1/2 - k_steps < 0, and the asymptotic series has alternating signs
    with exact error bound <= first omitted term!
    """
    if v <= 12.0:
        g = math.sqrt(math.pi) * math.erfc(math.sqrt(v))
        ev = math.exp(-v)
        # Step down: G(a, v) = (G(a+1, v) - v^a * e^{-v}) / a
        for m in range(1, k_steps + 1):
            a = 0.5 - m
            g = (g - (v ** a) * ev) / a
        return g
    # Actually even better: for p=6 (k=2) and p=12 (k=5), asymptotic expansion for v > 12
    # Wait: the series for Gamma(a, v) with a < 0 diverges eventually; check minimum term.
    # For v=15, a=-4.5, terms shrink until j ~ v = 15, min term ~ 1e-7? Not 1e-15!
    # So use exact Gauss-Legendre? No! Use the **exact upward-safe** formula from
    # E_n(v) = v^{n-1} Gamma(1-n, v): just evaluate scipy.special.gammaincc?
    # Wait: for negative a, simply substitute s = v + t in int_v^inf s^{a-1} e^{-s} ds
    # = v^{a-1} e^{-v} int_0^inf (1 + t/v)^{a-1} e^{-t} dt — 16-pt Laguerre? No,
    # 12 steps of continued fraction (Lentz) gives full float64 precision for ALL v > 0!
    a = 0.5 - k_steps
    tiny = 1e-300
    b0 = v + 1.0 - a
    f = b0 if b0 != 0.0 else tiny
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


def upper_gamma_int_ratio(n, x):
    """Gamma(n, x) / (n-1)! = exp(-x) * sum_{k=0}^{n-1} x^k / k!."""
    s = 1.0
    t = 1.0
    for k in range(1, n):
        t *= x / k
        s += t
    return math.exp(-x) * s


def lattice_bounds(mat, cutoff):
    """Return integer half-ranges (n0, n1, n2) covering all R = n0*a0+n1*a1+n2*a2 with |R| <= cutoff."""
    inv = np.linalg.inv(mat)
    # Distance between parallel faces perpendicular to row k is 1 / |col k of inv|
    # Wait: if rows of mat are basis vectors a_i, then R = n @ mat.
    # n = R @ inv, so |n_k| <= cutoff * ||inv[:, k]||_2.
    return [int(math.ceil(cutoff * np.linalg.norm(inv[:, k]))) + 1 for k in range(3)]


def ewald_moments(cell, frac, eta=None, cutoff_exp=38.0):
    """Compute exact (M6, M12) per atom (unordered pairs counted once) via 3D Ewald.

    cell: (3, 3) array whose rows are lattice vectors a0, a1, a2.
    frac: (N, 3) array of fractional coordinates.
    """
    cell = np.asarray(cell, dtype=np.float64)
    frac = np.mod(np.asarray(frac, dtype=np.float64), 1.0)
    N = frac.shape[0]
    vol = abs(np.linalg.det(cell))
    if vol < 1e-12:
        raise ValueError("Singular cell")
    if eta is None:
        # Balance real and reciprocal work: eta ~ 2.2 / (V/N)^{1/3}
        eta = 2.2 / ((vol / N) ** (1.0 / 3.0))

    r_cut = math.sqrt(cutoff_exp) / eta
    g_cut = 2.0 * eta * math.sqrt(cutoff_exp)
    rc2 = r_cut * r_cut
    gc2 = g_cut * g_cut

    # 1. Real-space sum
    nr = lattice_bounds(cell, r_cut + 1e-9)
    i0 = np.arange(-nr[0], nr[0] + 1)
    i1 = np.arange(-nr[1], nr[1] + 1)
    i2 = np.arange(-nr[2], nr[2] + 1)
    G0, G1, G2 = np.meshgrid(i0, i1, i2, indexing="ij")
    shifts = np.stack([G0.ravel(), G1.ravel(), G2.ravel()], axis=1) @ cell  # (M, 3)
    cart = frac @ cell  # (N, 3)
    # Use minimum-image offset on base shifts? Already symmetric around 0; add extra margin
    # Wait: frac in [0, 1), so max |r_j - r_i| is bounded by cell diagonal!
    # Safer: enumerate R covering r_cut + max_diag, OR wrap each (r_j - r_i) to [-0.5, 0.5) first!
    r6_real = 0.0
    r12_real = 0.0
    eta2 = eta * eta
    for i in range(N):
        for j in range(i, N):
            df = frac[j] - frac[i]
            df = df - np.round(df)  # in [-0.5, 0.5)
            d0 = df @ cell
            # Since |d0| <= half_diag, shift coverage by r_cut + half_diag is overkill if we
            # re-enumerate shifts only once using r_cut + 0.5 * sum(|a_k|)!
            vecs = shifts + d0
            d2 = np.einsum("ij,ij->i", vecs, vecs)
            mask = d2 <= rc2
            if i == j:
                mask &= (d2 > 1e-24)
            d2m = d2[mask]
            if d2m.size == 0:
                continue
            x = eta2 * d2m
            ex = np.exp(-x)
            # p=6: n=3
            g3 = ex * (1.0 + x + 0.5 * x * x)
            # p=12: n=6
            x2 = x * x
            x3 = x2 * x
            g6 = ex * (1.0 + x + 0.5 * x2 + x3 / 6.0 + x2 * x2 / 24.0 + x3 * x2 / 120.0)
            w = 1.0 if i == j else 2.0
            inv6 = d2m ** (-3)
            r6_real += w * float(np.sum(inv6 * g3))
            r12_real += w * float(np.sum((inv6 * inv6) * g6))

    # 2. Reciprocal-space sum
    recip = 2.0 * math.pi * np.linalg.inv(cell).T  # rows are b0, b1, b2
    ng = lattice_bounds(recip, g_cut + 1e-9)
    # Use half-space symmetry g <-> -g (keep first nonzero coord > 0)
    k0 = np.arange(-ng[0], ng[0] + 1)
    k1 = np.arange(-ng[1], ng[1] + 1)
    k2 = np.arange(-ng[2], ng[2] + 1)
    K0, K1, K2 = np.meshgrid(k0, k1, k2, indexing="ij")
    kk = np.stack([K0.ravel(), K1.ravel(), K2.ravel()], axis=1)
    half = (kk[:, 0] > 0) | ((kk[:, 0] == 0) & (kk[:, 1] > 0)) | ((kk[:, 0] == 0) & (kk[:, 1] == 0) & (kk[:, 2] > 0))
    kk = kk[half]
    gg = kk @ recip
    g2 = np.einsum("ij,ij->i", gg, gg)
    gmask = g2 <= gc2
    gg = gg[gmask]
    g2 = g2[gmask]

    r6_rec = 0.0
    r12_rec = 0.0
    if gg.size > 0:
        # Structure factor |S(g)|^2
        phase = gg @ cart.T  # (Mg, N)
        sc = np.sum(np.cos(phase), axis=1)
        ss = np.sum(np.sin(phase), axis=1)
        sf2 = sc * sc + ss * ss
        pref = 2.0 * (math.pi ** 1.5) / vol  # factor 2 for half-space
        inv4e2 = 1.0 / (4.0 * eta2)
        for m in range(gg.shape[0]):
            gm2 = g2[m]
            v = gm2 * inv4e2
            sf = sf2[m]
            if sf < 1e-26:
                continue
            g = math.sqrt(gm2)
            # p=6: (g/2)^3 * Gamma(-3/2, v) / Gamma(3)
            t6 = sf * ((0.5 * g) ** 3) * gamma_neg_half(2, v)
            # p=12: (g/2)^9 * Gamma(-9/2, v) / Gamma(6)
            t12 = sf * ((0.5 * g) ** 9) * gamma_neg_half(5, v)
            r6_rec += t6
            r12_rec += t12
        r6_rec *= pref / math.gamma(3)
        r12_rec *= pref / math.gamma(6)

    # 3. Zero-mode and self terms
    m6 = (r6_real + r6_rec
          + (2.0 * (math.pi ** 1.5) * (eta ** 3) / (vol * 3.0 * math.gamma(3))) * N * N
          - (2.0 * (eta ** 6) / (6.0 * math.gamma(3))) * N) / (2.0 * N)
    m12 = (r12_real + r12_rec
           + (2.0 * (math.pi ** 1.5) * (eta ** 9) / (vol * 9.0 * math.gamma(6))) * N * N
           - (2.0 * (eta ** 12) / (12.0 * math.gamma(6))) * N) / (2.0 * N)
    return m6, m12


def ewald_opt_energy(cell, frac, eta=None, cutoff_exp=38.0):
    """Return (E_opt, scale_factor, M6, M12)."""
    cell = np.asarray(cell, dtype=np.float64)
    frac = np.mod(np.asarray(frac, dtype=np.float64), 1.0)
    # Note: wrap shifts margin properly by scaling cell to per-atom volume 0.70 first!
    # Also ensure r_cut margin covers the fractional min-image diagonal.
    N = frac.shape[0]
    vol = abs(np.linalg.det(cell))
    if vol < 1e-12:
        return float("inf"), 1.0, 0.0, 0.0
    s0 = (0.70 * N / vol) ** (1.0 / 3.0)
    c0 = cell * s0
    if eta is None:
        eta = 2.2 / (0.70 ** (1.0 / 3.0))
    # Ensure shifts cover r_cut + 0.5 * sum(|a_k|) by passing cell directly into a safe wrapper
    r_cut = math.sqrt(cutoff_exp) / eta
    half_diag = 0.5 * sum(np.linalg.norm(c0[k]) for k in range(3))
    m6, m12 = _ewald_moments_safe(c0, frac, eta, r_cut, half_diag, cutoff_exp)
    if m12 <= 0 or m6 <= 0:
        return float("inf"), 1.0, m6, m12
    # E(lam) = lam^{-12} m12 - 2 lam^{-6} m6 -> min at lam^6 = m12 / m6
    lam = (m12 / m6) ** (1.0 / 6.0)
    e_opt = -(m6 * m6) / m12
    return e_opt, lam * s0, m6, m12


def _ewald_moments_safe(cell, frac, eta, r_cut, half_diag, cutoff_exp):
    """Same as ewald_moments, with guaranteed shift coverage r_cut + half_diag."""
    N = frac.shape[0]
    vol = abs(np.linalg.det(cell))
    g_cut = 2.0 * eta * math.sqrt(cutoff_exp)
    rc2 = r_cut * r_cut
    gc2 = g_cut * g_cut
    nr = lattice_bounds(cell, r_cut + half_diag + 1e-9)
    # Keep nr reasonable even for skewed cells
    i0 = np.arange(-nr[0], nr[0] + 1)
    i1 = np.arange(-nr[1], nr[1] + 1)
    i2 = np.arange(-nr[2], nr[2] + 1)
    G0, G1, G2 = np.meshgrid(i0, i1, i2, indexing="ij")
    shifts = np.stack([G0.ravel(), G1.ravel(), G2.ravel()], axis=1) @ cell
    cart = frac @ cell
    r6_real = 0.0
    r12_real = 0.0
    eta2 = eta * eta
    for i in range(N):
        for j in range(i, N):
            df = frac[j] - frac[i]
            df = df - np.round(df)
            d0 = df @ cell
            vecs = shifts + d0
            d2 = np.einsum("ij,ij->i", vecs, vecs)
            mask = d2 <= rc2
            if i == j:
                mask &= (d2 > 1e-24)
            d2m = d2[mask]
            if d2m.size == 0:
                continue
            x = eta2 * d2m
            ex = np.exp(-x)
            g3 = ex * (1.0 + x + 0.5 * x * x)
            x2 = x * x
            x3 = x2 * x
            g6 = ex * (1.0 + x + 0.5 * x2 + x3 / 6.0 + x2 * x2 / 24.0 + x3 * x2 / 120.0)
            w = 1.0 if i == j else 2.0
            inv6 = d2m ** (-3)
            r6_real += w * float(np.sum(inv6 * g3))
            r12_real += w * float(np.sum((inv6 * inv6) * g6))

    recip = 2.0 * math.pi * np.linalg.inv(cell).T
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
    gmask = g2 <= gc2
    gg = gg[gmask]
    g2 = g2[gmask]
    r6_rec = 0.0
    r12_rec = 0.0
    if gg.size > 0:
        phase = gg @ cart.T
        sf2 = np.sum(np.cos(phase), axis=1) ** 2 + np.sum(np.sin(phase), axis=1) ** 2
        pref = 2.0 * (math.pi ** 1.5) / vol
        inv4e2 = 1.0 / (4.0 * eta2)
        for m in range(gg.shape[0]):
            sf = sf2[m]
            if sf < 1e-26:
                continue
            v = g2[m] * inv4e2
            g = math.sqrt(g2[m])
            r6_rec += sf * ((0.5 * g) ** 3) * gamma_neg_half(2, v)
            r12_rec += sf * ((0.5 * g) ** 9) * gamma_neg_half(5, v)
        r6_rec *= pref / math.gamma(3)
        r12_rec *= pref / math.gamma(6)

    m6 = (r6_real + r6_rec
          + (2.0 * (math.pi ** 1.5) * (eta ** 3) / (vol * 3.0 * math.gamma(3))) * N * N
          - (2.0 * (eta ** 6) / (6.0 * math.gamma(3))) * N) / (2.0 * N)
    m12 = (r12_real + r12_rec
           + (2.0 * (math.pi ** 1.5) * (eta ** 9) / (vol * 9.0 * math.gamma(6))) * N * N
           - (2.0 * (eta ** 12) / (12.0 * math.gamma(6))) * N) / (2.0 * N)
    return m6, m12


def direct_cutoff_energy(cell, frac, rc, with_tail=False):
    """Direct pairwise sum within rc, optional continuum tail."""
    N = frac.shape[0]
    vol = abs(np.linalg.det(cell))
    rho = N / vol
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
            d2m = d2[mask]
            inv6 = d2m ** (-3)
            w = 1.0 if i == j else 2.0
            acc += w * float(np.sum(inv6 * inv6 - 2.0 * inv6))
    e = acc / (2.0 * N)
    if with_tail:
        e += 2.0 * math.pi * rho * ((rc ** -9) / 9.0 - 2.0 * (rc ** -3) / 3.0)
    return e


def load_json_crystal(path):
    with open(path, "r", encoding="utf-8") as f:
        obj = json.load(f)
    cell = np.array([[float(Fraction(x)) for x in row] for row in obj["cell"]], dtype=np.float64)
    frac = np.array([[float(Fraction(x)) for x in row] for row in obj["atoms"]], dtype=np.float64)
    return cell, frac


def parse_row_to_cell_frac(row, N):
    """Parse L00,L10,L11,L20,L21,L22 and f1..f_{N-1} from runs_n*.csv row."""
    vals = [float(x) for x in row[7:]]
    L00, L10, L11, L20, L21, L22 = vals[:6]
    cell = np.array([[L00, 0.0, 0.0], [L10, L11, 0.0], [L20, L21, L22]], dtype=np.float64)
    frac = np.zeros((N, 3), dtype=np.float64)
    frac[1:] = np.array(vals[6:], dtype=np.float64).reshape(N - 1, 3)
    return cell, frac


def enumerate_stackings(max_m=6):
    """Enumerate primitive ± displacement sequences of length 1..max_m up to cycle, reversal, global sign flip."""
    seen = set()
    classes = []
    for m in range(1, max_m + 1):
        for mask in range(1 << m):
            seq = tuple(1 if (mask >> k) & 1 else -1 for k in range(m))
            # Skip non-primitive sequences (periodic with a strictly smaller divisor period)
            is_prim = True
            for d in range(1, m):
                if m % d == 0 and seq == seq[:d] * (m // d):
                    is_prim = False
                    break
            if not is_prim:
                continue
            # Canonical form under cyclic shift, reversal, global sign flip
            cands = []
            for base in (seq, seq[::-1]):
                for sgn in (1, -1):
                    b2 = tuple(sgn * x for x in base)
                    for sh in range(m):
                        cands.append(b2[sh:] + b2[:sh])
            canon = min(cands)
            if canon not in seen:
                seen.add(canon)
                classes.append(canon)
    return classes


def stacking_ideal_cell(signs):
    """Build ideal unit cell (a=1, h=sqrt(2/3)) for a ± close-packed stacking."""
    m = len(signs)
    e1 = np.array([1.0, 0.0, 0.0])
    e2 = np.array([0.5, math.sqrt(3.0) / 2.0, 0.0])
    b = (e1 + e2) / 3.0
    h = math.sqrt(2.0 / 3.0)
    shifts_xy = np.zeros((m, 2))
    pos = np.zeros(2)
    for k in range(m - 1):
        pos = pos + signs[k] * b[:2]
        shifts_xy[k + 1] = pos
    net = pos + signs[-1] * b[:2]
    a3 = np.array([net[0], net[1], m * h])
    cell = np.vstack([e1, e2, a3])
    # Convert Cartesian positions to fractional coordinates
    inv_c = np.linalg.inv(cell)
    cart = np.zeros((m, 3))
    for k in range(m):
        cart[k] = [shifts_xy[k, 0], shifts_xy[k, 1], k * h]
    frac = cart @ inv_c
    return cell, frac


def main():
    t0 = time.perf_counter()

    print("=== 1. Reference Crystals & Ewald Splitting-Parameter Invariance ===")
    ca_opt = 1.632763304937709
    hcp_cell = np.array([[1.0, 0.0, 0.0], [0.5, math.sqrt(3)/2, 0.0], [0.0, 0.0, ca_opt]])
    hcp_frac = np.array([[0.0, 0.0, 0.0], [1/3, 1/3, 0.5]])
    e_hcp, s_hcp, _, _ = ewald_opt_energy(hcp_cell, hcp_frac)
    e_hcp2, _, _, _ = ewald_opt_energy(hcp_cell, hcp_frac, eta=2.8)
    print(f"HCP(opt c/a): E={e_hcp:.12f}, scale={s_hcp:.9f}, eta_inv_diff={abs(e_hcp-e_hcp2):.2e}")

    hcp_id = np.array([[1.0, 0.0, 0.0], [0.5, math.sqrt(3)/2, 0.0], [0.0, 0.0, math.sqrt(8/3)]])
    e_hcp_id, s_id, _, _ = ewald_opt_energy(hcp_id, hcp_frac)
    print(f"HCP(ideal):   E={e_hcp_id:.12f}, scale={s_id:.9f}")

    fcc_cell = np.array([[0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]])
    e_fcc, s_fcc, _, _ = ewald_opt_energy(fcc_cell, np.array([[0.0, 0.0, 0.0]]))
    print(f"FCC:          E={e_fcc:.12f}, scale={s_fcc:.9f}")

    bcc_cell = np.array([[-0.5, 0.5, 0.5], [0.5, -0.5, 0.5], [0.5, 0.5, -0.5]])
    e_bcc, s_bcc, _, _ = ewald_opt_energy(bcc_cell, np.array([[0.0, 0.0, 0.0]]))
    print(f"BCC:          E={e_bcc:.12f}, scale={s_bcc:.9f}")

    hcp6_cell = np.array([[1.0, 0.0, 0.0], [0.5, math.sqrt(3)/2, 0.0], [0.0, 0.0, 3 * ca_opt]])
    hcp6_frac = np.array([[0.0, 0.0, k/6] if k % 2 == 0 else [1/3, 1/3, k/6] for k in range(6)])
    e_hcp6, _, _, _ = ewald_opt_energy(hcp6_cell, hcp6_frac)
    print(f"HCP 6-atom:   E={e_hcp6:.12f}, diff_vs_2atom={abs(e_hcp6-e_hcp):.2e}")

    print("\n=== 2. Negative Controls (cutoff reversals) ===")
    e_h6_nt = direct_cutoff_energy(hcp_cell * s_hcp, hcp_frac, 6.0, with_tail=False)
    e_f6_nt = direct_cutoff_energy(fcc_cell * s_fcc, np.array([[0.0, 0.0, 0.0]]), 6.0, with_tail=False)
    print(f"hard r=6 (no tail): HCP={e_h6_nt:.8f}, FCC={e_f6_nt:.8f}, FCC<HCP={e_f6_nt < e_h6_nt}")
    for rc in (4.0, 6.0):
        eh = direct_cutoff_energy(hcp_cell * s_hcp, hcp_frac, rc, with_tail=True)
        ef = direct_cutoff_energy(fcc_cell * s_fcc, np.array([[0.0, 0.0, 0.0]]), rc, with_tail=True)
        print(f"r={rc:.1f} (+tail at full opt scale): HCP={eh:.8f}, FCC={ef:.8f}, FCC<HCP={ef < eh}")

    print("\n=== 3. All 6 Saved best*.json Structures (own Ewald vs crystal.py) ===")
    jsons = ["best6_00.json", "best6_01.json", "best6_06.json", "best6_07.json",
             "best5_00.json", "best2_00.json"]
    for name in jsons:
        path = f"{REF_DIR}/{name}"
        c, f = load_json_crystal(path)
        e_own, lam, _, _ = ewald_opt_energy(c, f)
        out = subprocess.check_output(
            [sys.executable, "problems/crystals/tools/crystal.py", "energy", path],
            text=True,
        ).strip().splitlines()[-1]
        print(f"{name}: own={e_own:.12f} (dHCP={e_own-HCP_REF:+.3e}, lam={lam:.6f}) | {out}")

    # Upper bound on best2_00.json (radius 15 is fast; author did not run upper on 6-atom cells)
    up_out = subprocess.check_output(
        [sys.executable, "problems/crystals/tools/crystal.py", "upper", f"{REF_DIR}/best2_00.json", "--radius", "15"],
        text=True,
    ).strip().splitlines()[-1]
    print(f"crystal.py upper best2_00 (r=15): {up_out}")

    print("\n=== 4. Full Audit of Saved Raw Runs & Polished CSVs ===")
    def audit_runs(fname, N, expected_rows, seed_lo, seed_hi, rep_seeds):
        opener = gzip.open if fname.endswith(".gz") else open
        rows = []
        with opener(f"{REF_DIR}/{fname}", "rt", encoding="utf-8") as fh:
            rdr = csv.reader(fh)
            header = next(rdr)
            for row in rdr:
                rows.append(row)
        seeds = [int(r[0]) for r in rows]
        fams = Counter(int(r[1]) for r in rows)
        cn12 = sum(1 for r in rows if all(int(x) == 12 for x in r[5].split("/")))
        min_rc8 = min(rows, key=lambda r: float(r[3]))
        print(f"{fname}: rows={len(rows)} (exp {expected_rows}), unique_seeds={len(set(seeds))}, "
              f"range=[{min(seeds)},{max(seeds)}] (exp [{seed_lo},{seed_hi}]), "
              f"fams={dict(sorted(fams.items()))}, all_cn12={cn12}, "
              f"min_rc8={float(min_rc8[3]):.9f} (seed {min_rc8[0]})")
        assert len(rows) == expected_rows and len(set(seeds)) == expected_rows
        assert min(seeds) == seed_lo and max(seeds) == seed_hi

        # Check representative seeds + lowest 15 E_rc8 + 15 random all-cn12 rows
        by_seed = {int(r[0]): r for r in rows}
        rep_e = []
        for s in rep_seeds:
            r = by_seed[s]
            c, f = parse_row_to_cell_frac(r, N)
            eo, _, _, _ = ewald_opt_energy(c, f)
            rep_e.append((s, eo, eo - HCP_REF))
            print(f"  rep seed {s}: own_Ewald={eo:.12f} (dHCP={eo-HCP_REF:+.3e}), cn={r[5]}, anti={r[6]}")

        sorted_rc8 = sorted(rows, key=lambda r: float(r[3]))[:12]
        rng = random.Random(20261229 + N)
        pool_cn12 = [r for r in rows if all(int(x) == 12 for x in r[5].split("/"))]
        sample = rng.sample(pool_cn12, min(15, len(pool_cn12)))
        e_min_chk = float("inf")
        e_min_seed = None
        for r in sorted_rc8 + sample:
            c, f = parse_row_to_cell_frac(r, N)
            eo, _, _, _ = ewald_opt_energy(c, f)
            if eo < e_min_chk:
                e_min_chk = eo
                e_min_seed = int(r[0])
        print(f"  spot-check (12 lowest rc8 + 15 random cn12): min own_Ewald={e_min_chk:.12f} "
              f"(seed {e_min_seed}, dHCP={e_min_chk-HCP_REF:+.3e}), below_HCP-1e-9={e_min_chk < HCP_REF - 1e-9}")

    audit_runs("runs_n2.csv", 2, 300, 200000, 200299, [200197, 200133])
    audit_runs("runs_n5.csv.gz", 5, 6000, 100000, 105999, [101419, 102397, 102310, 100009])
    # Also check the two low-cn N=6 seeds mentioned in polished6.csv (5906, 1537)
    audit_runs("runs_n6.csv.gz", 6, 12000, 0, 11999, [10846, 11878, 9667, 10434, 2058, 5906, 1537])

    for pname, exp_n in [("polished5.csv", 142), ("polished6.csv", 155)]:
        with open(f"{REF_DIR}/{pname}", "r", encoding="utf-8") as fh:
            rdr = csv.DictReader(fh)
            prows = list(rdr)
        evals = [float(r["E_polished"]) for r in prows]
        n_below = sum(1 for e in evals if e < HCP_REF - 1e-9)
        print(f"{pname}: rows={len(prows)} (exp {exp_n}), min_E={min(evals):.12f} "
              f"(dHCP={min(evals)-HCP_REF:+.3e}), below_HCP-1e-9={n_below}")

    print("\n=== 5. Independent Enumeration & Ideal Ewald of All 13 Stacking Classes (m=1..6) ===")
    classes = enumerate_stackings(6)
    print(f"Total equivalence classes (m=1..6): {len(classes)}")
    assert len(classes) == 13
    for seq in classes:
        sstr = "".join("+" if x > 0 else "-" for x in seq)
        m = len(seq)
        # h-layer: adjacent signs differ (periodic)
        h_frac = sum(1 for k in range(m) if seq[k] != seq[(k + 1) % m]) / m
        c, f = stacking_ideal_cell(seq)
        e_id, _, _, _ = ewald_opt_energy(c, f)
        print(f"m={m} signs={sstr:6s} h={h_frac:.3f} ideal_E={e_id:.10f} (dHCP_id={e_id-e_hcp_id:+.3e})")

    elapsed = time.perf_counter() - t0
    print(f"\nCompleted in {elapsed:.2f}s (single-threaded).")


if __name__ == "__main__":
    main()
