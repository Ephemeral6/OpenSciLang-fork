#!/usr/bin/env python3
"""Independent interval-arithmetic verification of 20261226-151302-gavinnull-b63b
(virial transfer cannot lift the spacing-only local LJ bound to HCP:
for every real lambda, L_lambda(607/625)/2 <= e_low - 1.80829e-4).

Uses mpmath.iv (rigorous interval arithmetic, completely independent of the
author's fixed-point integer shift code) and never runs or imports author scripts.
"""
import math
import sys
import time
from collections import Counter
from fractions import Fraction
from mpmath import iv, mp

iv.dps = 50
mp.dps = 50

D = Fraction(607, 625)
E_LOW = Fraction("-8.6110704593713856049165582681121545903300")


def hcp_ideal_shells(qmax):
    """Exact multiplicities of ideal-HCP shells using a different lattice basis!
    Ideal HCP with nearest-neighbor distance 1:
      Basal triangular lattice A: a1=(1,0,0), a2=(1/2, sqrt(3)/2, 0).
      Layer height h = sqrt(2/3), B-layer offset (1/2, 1/(2*sqrt(3)), sqrt(2/3)).
      For any point p = i*a1 + j*a2 + k*(h*e_z + (k mod 2)*offset):
        |p|^2 = (i + j/2 + e/2)^2 + (3/4)*(j + e/3)^2 + (2/3)*k^2
        12*|p|^2 = 3*(2i+j+e)^2 + (3j+e)^2 + 8*k^2  (exact integer q!).
    Verify independently by checking shell counts for small q: q=12 -> 12, q=24 -> 6, q=32 -> 2.
    """
    cnt = Counter()
    kmax = math.isqrt(qmax // 8) + 1
    for k in range(-kmax, kmax + 1):
        e = k & 1
        rem_k = qmax - 8 * k * k
        if rem_k < 0:
            continue
        # (3j + e)^2 <= rem_k
        jmax = (math.isqrt(rem_k) + 2) // 3 + 2
        for j in range(-jmax, jmax + 1):
            v = 3 * j + e
            rem_v = rem_k - v * v
            if rem_v < 0:
                continue
            # 3*u^2 <= rem_v, u = 2i + j + e
            umax = math.isqrt(rem_v // 3) + 1
            for i in range(-((umax + abs(j) + 2) // 2) - 1, ((umax + abs(j) + 2) // 2) + 2):
                u = 2 * i + j + e
                q = 3 * u * u + v * v + 8 * k * k
                if 0 < q <= qmax:
                    cnt[q] += 1
    return cnt


def eval_line_iv(shells, R, c_frac=Fraction(0)):
    """Rigorous iv enclosure of (S - 2*E_LOW, W) for HCP shells with |x| <= R*D,
    optionally radially shifted outward by c_frac >= 0 (r' = r + c).
    """
    qmax = 12 * R * R
    D_iv = iv.mpf(D.numerator) / iv.mpf(D.denominator)
    c_iv = iv.mpf(c_frac.numerator) / iv.mpf(c_frac.denominator)
    S_iv = iv.mpf(0)
    W_iv = iv.mpf(0)
    n_pts = 0
    for q, m in shells.items():
        if q > qmax:
            continue
        n_pts += m
        if c_frac == 0:
            r2 = D_iv * D_iv * q / 12
            inv_r2 = iv.mpf(1) / r2
            inv_r6 = inv_r2 * inv_r2 * inv_r2
            inv_r12 = inv_r6 * inv_r6
        else:
            r = D_iv * iv.sqrt(iv.mpf(q) / 12) + c_iv
            inv_r = iv.mpf(1) / r
            inv_r2 = inv_r * inv_r
            inv_r6 = inv_r2 * inv_r2 * inv_r2
            inv_r12 = inv_r6 * inv_r6
        # V = r^-12 - 2 r^-6, r V' = -12 r^-12 + 12 r^-6
        S_iv += m * (inv_r12 - 2 * inv_r6)
        W_iv += m * (12 * inv_r6 - 12 * inv_r12)
    e2_low_iv = 2 * iv.mpf(E_LOW.numerator) / iv.mpf(E_LOW.denominator)
    return S_iv - e2_low_iv, W_iv, n_pts


def mpi_endpoint_frac(tup):
    """Exact rational value of an mpmath raw mpf tuple (sign, man, exp, bc)."""
    sign, man, exp, bc = tup
    if man == 0:
        return Fraction(0)
    val = Fraction(man) * (Fraction(2) ** exp) if exp >= 0 else Fraction(man, 1 << (-exp))
    return -val if sign else val


def check_envelope(lines, margin=Fraction(0)):
    """Exact upper-envelope check using exact rational interval endpoints of S-2e_low and W:
      For lambda >= 0: sup_{lam >= 0} min_k (S_k_hi + lam * W_k_hi).
      For lambda <= 0: sup_{lam <= 0} min_k (S_k_hi + lam * W_k_lo).
    Compute exact intersection of upper-bounding half-planes via rational Fractions!
    """
    m2 = 2 * margin
    def solve_half(sign):
        # sign = +1 for lam >= 0 (use u = lam >= 0, slope = W_hi)
        # sign = -1 for lam <= 0 (use u = -lam >= 0, slope = -W_lo)
        planes = []
        for name, dS_iv, W_iv in lines:
            y0 = mpi_endpoint_frac(dS_iv._mpi_[1]) + m2
            if sign == +1:
                slope = mpi_endpoint_frac(W_iv._mpi_[1])
            else:
                slope = -mpi_endpoint_frac(W_iv._mpi_[0])
            planes.append((name, y0, slope))
        # Must have at least one negative slope to bound u -> +inf!
        neg_slopes = [p for p in planes if p[2] < 0]
        if not neg_slopes:
            return None, None, "no line with negative slope"
        # Candidate maximizers of min_k (y0_k + slope_k * u) on u >= 0 occur at u=0
        # or at pairwise intersections u = (y0_j - y0_i) / (slope_i - slope_j) > 0!
        u_cands = [Fraction(0)]
        for i in range(len(planes)):
            for j in range(i + 1, len(planes)):
                ds = planes[i][2] - planes[j][2]
                if ds != 0:
                    u = (planes[j][1] - planes[i][1]) / ds
                    if u > 0:
                        u_cands.append(u)
        best_val = None
        best_u = None
        best_nm = None
        for u in u_cands:
            vals = [(y0 + sl * u, nm) for nm, y0, sl in planes]
            v, nm = min(vals, key=lambda t: t[0])
            if best_val is None or v > best_val:
                best_val, best_u, best_nm = v, u, nm
        return best_val, sign * best_u, best_nm

    pos_val, pos_lam, pos_nm = solve_half(+1)
    neg_val, neg_lam, neg_nm = solve_half(-1)
    return (pos_val, pos_lam, pos_nm), (neg_val, neg_lam, neg_nm)


def main():
    t0 = time.time()
    print("=== INDEPENDENT mpmath.iv VERIFICATION OF 20261226-151302-gavinnull-b63b ===", flush=True)
    # 1. Small shell sanity check
    s_small = hcp_ideal_shells(48)
    print(f"Shell sanity checks: q=12 -> {s_small[12]} (exp 12), q=24 -> {s_small[24]} (exp 6), q=32 -> {s_small[32]} (exp 2), q=36 -> {s_small[36]} (exp 18)")
    assert s_small[12] == 12 and s_small[24] == 6 and s_small[32] == 2 and s_small[36] == 18

    # Check minimum q of differences in a local patch (positive control for spacing >= D)
    pts = []
    for k in range(-2, 3):
        e = k & 1
        for j in range(-3, 4):
            for i in range(-3, 4):
                pts.append((2*i + j + e, 3*j + e, k))
    min_dq = min(3*(a[0]-b[0])**2 + (a[1]-b[1])**2 + 8*(a[2]-b[2])**2 for a in pts for b in pts if a != b)
    print(f"Min q over HCP differences: {min_dq} (expected 12)")
    assert min_dq == 12

    # 2. Build R=80 shells once
    shells = hcp_ideal_shells(12 * 80 * 80)
    print(f"Built {len(shells)} shells for q <= {12*80*80}", flush=True)

    # 3. Evaluate ideal R=80 and 12 radial shifts at R=40
    shifts = ["0.0005", "0.001", "0.0015", "0.002", "0.003", "0.004", "0.006", "0.008", "0.010", "0.012", "0.016", "0.020"]
    lines = []
    dS, W, n_pts = eval_line_iv(shells, 80, Fraction(0))
    print(f"  ideal R=80 (pts={n_pts}): dS in [{float(mpi_endpoint_frac(dS._mpi_[0])):.12e}, {float(mpi_endpoint_frac(dS._mpi_[1])):.12e}], W in [{float(mpi_endpoint_frac(W._mpi_[0])):.8f}, {float(mpi_endpoint_frac(W._mpi_[1])):.8f}]", flush=True)
    lines.append(("ideal R=80", dS, W))

    for cs in shifts:
        dS, W, n_pts = eval_line_iv(shells, 40, Fraction(cs))
        print(f"  shift c={cs:6s} R=40: dS in [{float(mpi_endpoint_frac(dS._mpi_[0])):.12e}, {float(mpi_endpoint_frac(dS._mpi_[1])):.12e}], W in [{float(mpi_endpoint_frac(W._mpi_[0])):.8f}, {float(mpi_endpoint_frac(W._mpi_[1])):.8f}]", flush=True)
        lines.append((f"shift c={cs} R=40", dS, W))

    # 4. Envelope proof
    pos, neg = check_envelope(lines)
    print(f"\nlam >= 0: max min_k(S_k+lam*W_k-2e_low) <= {float(pos[0]):.12e} at lam={float(pos[1]):.9f} ({pos[2]})")
    print(f"lam <= 0: max min_k(S_k+lam*W_k-2e_low) <= {float(neg[0]):.12e} at lam={float(neg[1]):.9f} ({neg[2]})")
    per_atom = max(pos[0], neg[0]) / 2
    print(f"PROVED: for EVERY real lambda, L_lambda(607/625)/2 <= e_low {float(per_atom):.12e}")
    assert per_atom < 0

    # 5. Negative controls
    print("\n=== NEGATIVE CONTROLS ===")
    p_m, n_m = check_envelope(lines, margin=Fraction(181, 10**6))
    print(f"  (a) margin=0.000181: lam>=0 -> {float(p_m[0]):.6e} (>0 rejected: {p_m[0] >= 0})")
    assert p_m[0] >= 0
    p_i, n_i = check_envelope([lines[0]])
    print(f"  (b) only ideal: lam<=0 -> {n_i[2]} (rejected: {n_i[0] is None})")
    assert n_i[0] is None
    p_s, n_s = check_envelope(lines[1:])
    print(f"  (c) only shift: lam>=0 -> {p_s[2]} (rejected: {p_s[0] is None})")
    assert p_s[0] is None

    # 6. Analytic check of Lemma 1 algebraic identity
    import sympy as sp
    r, lam = sp.symbols("r lam", positive=True)
    V = r**-12 - 2 * r**-6
    V_lam = sp.expand(V + lam * r * sp.diff(V, r))
    assert sp.simplify(V_lam - ((1 - 12 * lam) * r**-12 - (2 - 12 * lam) * r**-6)) == 0
    print(f"  [SymPy] V_lam(r) = {V_lam} [EXACT]")
    print(f"\nALL CHECKS & CONTROLS PASSED in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
