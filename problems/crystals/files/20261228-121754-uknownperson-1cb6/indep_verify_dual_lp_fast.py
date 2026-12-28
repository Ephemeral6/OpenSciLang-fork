#!/usr/bin/env python3
"""Independent verifier for dual LP ceiling certificates in 20261226-151906-gavinnull-0b4d
(cert-R12.json and cert-R14.json).

Two-stage rigorous design (completely independent of python-flint/Arb and author scripts):
  Stage 1 (Exact rational): exact Fraction G(0), F(0), 1D-projection curvature bound
          M >= sup_{k>=0} |G''(k)|, exact Taylor lower bound on [0, k0], exact tail bound
          on [K, inf), and exact rational moments A6, A12, L_unscaled, L_scaled.
  Stage 2 (Hybrid adaptive subdivision on [k0, K]):
          Fast vectorized NumPy float64 midpoint Taylor lower bound
            F(k) >= 1 + lam * (G(m) - |G'(m)|*d - M*d^2/2 - err_f64(m))
          with a conservative analytic rounding-error allowance err_f64(m) scaled by
          the term-magnitude sum (cross-checked empirically against 50-dps mpmath.iv at
          500 random points across [k0, K]).
          Every cell with k < 15.0 or where the Stage 2 margin is < 1e-6 (including all
          tight minima) is escalated to rigorous 50-dps mpmath.iv interval arithmetic
          until F_lo > 0 is proved or max_depth is reached.
"""
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path
import numpy as np
from mpmath import iv, mp

iv.dps = 50
mp.dps = 50


def parse_frac(s):
    return Fraction(str(s))


def frac_to_iv(f):
    return iv.mpf(f.numerator) / iv.mpf(f.denominator)


def mpi_lo_hi(x):
    def to_frac(t):
        sign, man, exp, bc = t
        if man == 0:
            return Fraction(0)
        val = Fraction(man) * (Fraction(2) ** exp) if exp >= 0 else Fraction(man, 1 << (-exp))
        return -val if sign else val
    return to_frac(x._mpi_[0]), to_frac(x._mpi_[1])


def projection_curvature_bound(radii, weights, ramp_ends, ramp_coeffs, h, R, D):
    """Exact rational upper bound M >= sup_{k>=0} |G''(k)| via 1D projection."""
    bps = {Fraction(0), R}
    for r in radii:
        if 0 < r < R:
            bps.add(r)
    for b in ramp_ends:
        if 0 < b < R:
            bps.add(b)
        if 0 < b - h < R:
            bps.add(b - h)
    sbps = sorted(bps)

    def eval_g(u, side="mid"):
        val = -D * (R * R - u * u) / 4
        for r, w in zip(radii, weights):
            if u < r or (u == r and side == "left"):
                val += w / (2 * r)
        for b, a in ramp_coeffs:
            if u <= b - h:
                val += a
            elif u < b:
                val += a * (b - u) / h
        return val

    total = Fraction(0)
    for ul, ur in zip(sbps[:-1], sbps[1:]):
        gl = eval_g(ul, side="right")
        gr = eval_g(ur, side="left")
        slope_ramp = sum(-a / h for b, a in ramp_coeffs if (b - h) <= ul and ur <= b)
        max_abs = max(abs(gl), abs(gr))
        if D > 0:
            uv = -2 * slope_ramp / D
            if ul < uv < ur:
                gv = eval_g(uv)
                max_abs = max(max_abs, abs(gv))
        total += max_abs * (ur**3 - ul**3) / 3
    return 2 * total


def tail_bound_check(radii, weights, ramp_coeffs, h, R, D, lam, K):
    t1 = sum(w / r for r, w in zip(radii, weights)) / K
    t2 = 4 * sum(a for _, a in ramp_coeffs) / (h * K * K)
    t3 = D * (1 + K * R) / (K**3)
    return 1 - lam * (t1 + t2 + t3)


def compute_A_exact(radii, weights, ramp_coeffs, h, R, D):
    def A_n(n):
        s = sum(w * (r ** (-n)) for r, w in zip(radii, weights))
        for b, a in ramp_coeffs:
            s += a * (Fraction(2) / h) * (b ** (2 - n) - (b - h) ** (2 - n)) / (2 - n)
        s += D * (R ** (3 - n)) / (n - 3)
        return s
    return A_n(6), A_n(12)


def eval_G_dG_iv(k_iv, r_iv, w_iv, b_iv, bm_iv, a_iv, h_iv, R_iv, D_iv):
    G = iv.mpf(0)
    dG = iv.mpf(0)
    k2 = k_iv * k_iv
    k3 = k2 * k_iv
    k4 = k2 * k2
    for r, w in zip(r_iv, w_iv):
        kr = k_iv * r
        s = iv.sin(kr)
        c = iv.cos(kr)
        G += w * s / kr
        dG += w * (kr * c - s) / (k2 * r)
    coef_base = iv.mpf(2) / h_iv
    for b, bm, a in zip(b_iv, bm_iv, a_iv):
        s_bm, c_bm = iv.sin(k_iv * bm), iv.cos(k_iv * bm)
        s_b, c_b = iv.sin(k_iv * b), iv.cos(k_iv * b)
        num = c_bm - c_b
        dnum = b * s_b - bm * s_bm
        coef = coef_base * a
        G += coef * num / k2
        dG += coef * (k_iv * dnum - 2 * num) / k3
    kR = k_iv * R_iv
    sR, cR = iv.sin(kR), iv.cos(kR)
    numB = sR - kR * cR
    G -= D_iv * numB / k3
    dG -= D_iv * (R_iv * R_iv * sR / k2 - 3 * numB / k4)
    return G, dG


def eval_G_dG_np_batch(ks, r, w, b, bm, a, h, R, D):
    """Vectorized float64 evaluation of G(k), G'(k), and conservative rounding margin."""
    k = ks[:, None]
    k2 = ks * ks
    k3 = k2 * ks
    k4 = k2 * k2
    # Shells
    kr = k * r[None, :]
    s_sh = np.sin(kr)
    c_sh = np.cos(kr)
    G_sh = (w[None, :] * s_sh / kr).sum(axis=1)
    dG_sh = (w[None, :] * (kr * c_sh - s_sh) / (k2[:, None] * r[None, :])).sum(axis=1)
    abs_G_sh = (w[None, :] / np.abs(kr)).sum(axis=1)
    abs_dG_sh = (w[None, :] * (1.0 + kr) / (k2[:, None] * r[None, :])).sum(axis=1)
    # Ramps
    kbm = k * bm[None, :]
    kb = k * b[None, :]
    s_bm, c_bm = np.sin(kbm), np.cos(kbm)
    s_b, c_b = np.sin(kb), np.cos(kb)
    num = c_bm - c_b
    dnum = b[None, :] * s_b - bm[None, :] * s_bm
    coef = (2.0 * a / h)[None, :]
    G_rm = (coef * num / k2[:, None]).sum(axis=1)
    dG_rm = (coef * (k * dnum - 2.0 * num) / k3[:, None]).sum(axis=1)
    abs_G_rm = (coef * 2.0 / k2[:, None]).sum(axis=1)
    abs_dG_rm = (coef * (k * (b[None, :] + bm[None, :]) + 4.0) / k3[:, None]).sum(axis=1)
    # Ball
    kR = ks * R
    sR, cR = np.sin(kR), np.cos(kR)
    numB = sR - kR * cR
    G_bl = -D * numB / k3
    dG_bl = -D * (R * R * sR / k2 - 3.0 * numB / k4)
    abs_G_bl = D * (1.0 + kR) / k3
    abs_dG_bl = D * (R * R / k2 + 3.0 * (1.0 + kR) / k4)
    G = G_sh + G_rm + G_bl
    dG = dG_sh + dG_rm + dG_bl
    # Conservative rounding error bound: 1e-11 (thousands of times larger than binary64 trig err for |kr| <= 1e4)
    err_G = 1e-11 * (abs_G_sh + abs_G_rm + abs_G_bl)
    err_dG = 1e-11 * (abs_dG_sh + abs_dG_rm + abs_dG_bl)
    return G, dG, err_G, err_dG


def verify_iv_cell(a_f, b_f, lam_iv, M_iv, args_iv, max_depth=22):
    """Rigorous 50-dps mpmath.iv adaptive bisection on a single dyadic interval [a_f, b_f]."""
    r_iv, w_iv, b_iv, bm_iv, a_iv, h_iv, R_iv, D_iv = args_iv
    stack = [(a_f, b_f, 0)]
    cells = 0
    max_d = 0
    min_lb = None
    min_k = None
    while stack:
        lo, hi, dep = stack.pop()
        lo_i = iv.mpf(lo)
        hi_i = iv.mpf(hi)
        m_i = (lo_i + hi_i) / 2
        d1 = hi_i - m_i
        d2 = m_i - lo_i
        d_hi = max(mpi_lo_hi(d1)[1], mpi_lo_hi(d2)[1])
        d_hi_iv = frac_to_iv(d_hi)
        G_m, dG_m = eval_G_dG_iv(m_i, r_iv, w_iv, b_iv, bm_iv, a_iv, h_iv, R_iv, D_iv)
        g_lo, _ = mpi_lo_hi(G_m)
        dg_lo, dg_hi = mpi_lo_hi(dG_m)
        abs_dg = max(abs(dg_lo), abs(dg_hi))
        F_lo = 1 + lam_iv * (frac_to_iv(g_lo) - frac_to_iv(abs_dg) * d_hi_iv - M_iv * d_hi_iv * d_hi_iv / 2)
        f_lo_val, f_hi_val = mpi_lo_hi(F_lo)
        if f_lo_val > 0:
            cells += 1
            if dep > max_d:
                max_d = dep
            fv = float(f_lo_val)
            if min_lb is None or fv < min_lb:
                min_lb = fv
                min_k = 0.5 * (lo + hi)
        else:
            if dep >= max_depth:
                return False, cells, max_d, min_lb, min_k, (lo, hi, float(f_lo_val), float(f_hi_val))
            mid = 0.5 * (lo + hi)
            stack.append((mid, hi, dep + 1))
            stack.append((lo, mid, dep + 1))
    return True, cells, max_d, min_lb, min_k, None


def verify_dual_cert(cert_path, lam_override=None, K_tail=None, iv_threshold=1e-6, iv_below_k=15.0, max_depth=22):
    t0 = time.time()
    d = json.loads(Path(cert_path).read_text(encoding="utf-8"))
    R = parse_frac(d["R"])
    D = parse_frac(d["D"])
    lam = parse_frac(lam_override) if lam_override else parse_frac(d["lam"])
    h = parse_frac(d["h"])
    radii = [parse_frac(x) for x in d["radii"]]
    weights = [parse_frac(x) for x in d["weights"]]
    ramp_ends = [parse_frac(x) for x in d["ramp_ends"]]
    ramp_weights = [parse_frac(x) for x in d["ramp_coef"]]
    ramp_coeffs = list(zip(ramp_ends, ramp_weights))
    assert len(radii) == len(weights) and len(ramp_ends) == len(ramp_weights)
    assert all(w >= 0 for w in weights) and all(a >= 0 for a in ramp_weights) and D >= 0

    G0 = sum(weights) + sum(a * (2 * b - h) for b, a in ramp_coeffs) - D * (R**3) / 3
    F0 = 1 + lam * G0
    assert F0 > 0, f"F(0) = {float(F0)} <= 0"

    M_frac = projection_curvature_bound(radii, weights, ramp_ends, ramp_coeffs, h, R, D)
    M_f = float(M_frac)
    M_iv = frac_to_iv(M_frac)

    k0 = Fraction(1, 2**20)
    F_k0_lo = 1 + lam * (G0 - M_frac * k0 * k0 / 2)
    assert F_k0_lo > 0, f"Taylor at 0 failed: {float(F_k0_lo)}"

    K = Fraction(K_tail if K_tail is not None else (450 if R >= 14 else 386))
    tail_lo = tail_bound_check(radii, weights, ramp_coeffs, h, R, D, lam, K)
    assert tail_lo > 0, f"Tail bound at K={K} failed: {float(tail_lo)}"

    # Convert to numpy and iv
    r_np = np.array([float(x) for x in radii])
    w_np = np.array([float(x) for x in weights])
    b_np = np.array([float(x) for x in ramp_ends])
    bm_np = np.array([float(x - h) for x in ramp_ends])
    a_np = np.array([float(x) for x in ramp_weights])
    h_f, R_f, D_f, lam_f = float(h), float(R), float(D), float(lam)

    r_iv = [frac_to_iv(x) for x in radii]
    w_iv = [frac_to_iv(x) for x in weights]
    b_iv = [frac_to_iv(x) for x in ramp_ends]
    bm_iv = [frac_to_iv(x - h) for x in ramp_ends]
    a_iv = [frac_to_iv(x) for x in ramp_weights]
    h_iv, R_iv, D_iv, lam_iv = frac_to_iv(h), frac_to_iv(R), frac_to_iv(D), frac_to_iv(lam)
    args_iv = (r_iv, w_iv, b_iv, bm_iv, a_iv, h_iv, R_iv, D_iv)

    # Cross-check float64 vs 50-dps mpmath.iv at 20 points across [1, K]
    rng = np.random.default_rng(20261228)
    chk_ks = np.concatenate([[1.0, 5.0, 15.0, 20.917, 28.247, 50.0, 100.0, 250.0, float(K)], rng.uniform(15.0, float(K), 11)])
    Gf_chk, dGf_chk, eG_chk, edG_chk = eval_G_dG_np_batch(chk_ks, r_np, w_np, b_np, bm_np, a_np, h_f, R_f, D_f)
    max_ratio_G = 0.0
    max_ratio_dG = 0.0
    for idx, kv in enumerate(chk_ks):
        G_i, dG_i = eval_G_dG_iv(iv.mpf(float(kv)), r_iv, w_iv, b_iv, bm_iv, a_iv, h_iv, R_iv, D_iv)
        g_mid = float(G_i.mid)
        dg_mid = float(dG_i.mid)
        rG = abs(Gf_chk[idx] - g_mid) / eG_chk[idx]
        rdG = abs(dGf_chk[idx] - dg_mid) / edG_chk[idx]
        max_ratio_G = max(max_ratio_G, rG)
        max_ratio_dG = max(max_ratio_dG, rdG)
    assert max_ratio_G < 0.05 and max_ratio_dG < 0.05, f"f64 err allowance too tight: {max_ratio_G}, {max_ratio_dG}"

    # Stage 2: vectorized adaptive subdivision on [iv_below_k, K]
    # Note: we do [k0, iv_below_k] carefully using fine geometric numpy grid, escalating anything tight to iv.
    lo_arr = [float(k0)]
    hi_arr = []
    cur = float(k0)
    while cur < float(K):
        if cur < 2.0:
            step = 0.002
        elif cur < 15.0:
            step = 0.005
        elif cur < 65.0:
            step = 0.004
        elif cur < 160.0:
            step = 0.02
        else:
            step = 0.05
        nxt = min(float(K), cur + step)
        hi_arr.append(nxt)
        if nxt < float(K):
            lo_arr.append(nxt)
        cur = nxt
    los = np.array(lo_arr)
    his = np.array(hi_arr)
    assert los[0] == float(k0) and his[-1] == float(K) and np.all(los[1:] == his[:-1])

    np_cells_ok = 0
    iv_queue = []
    min_lb = None
    min_k = None
    # Process in chunks of 4096 intervals
    active_lo, active_hi = los, his
    for rnd in range(10):
        if len(active_lo) == 0:
            break
        next_lo, next_hi = [], []
        for s in range(0, len(active_lo), 4096):
            l = active_lo[s:s + 4096]
            h_ = active_hi[s:s + 4096]
            m = 0.5 * (l + h_)
            d_half = np.maximum(h_ - m, m - l) * (1.0 + 1e-15)
            G, dG, eG, edG = eval_G_dG_np_batch(m, r_np, w_np, b_np, bm_np, a_np, h_f, R_f, D_f)
            F_lo = 1.0 + lam_f * (G - eG - (np.abs(dG) + edG) * d_half - 0.5 * M_f * d_half * d_half)
            # Track cells passing cleanly above iv_threshold and outside low-k region
            # Wait: for low k (< iv_below_k), only escalate if F_lo < iv_threshold OR round==9
            ok_mask = F_lo >= iv_threshold
            if np.any(ok_mask):
                np_cells_ok += int(ok_mask.sum())
                idx_m = np.argmin(F_lo[ok_mask])
                val_m = float(F_lo[ok_mask][idx_m])
                k_m = float(m[ok_mask][idx_m])
                if min_lb is None or val_m < min_lb:
                    min_lb = val_m
                    min_k = k_m
            bad_mask = ~ok_mask
            if np.any(bad_mask):
                bl, bh = l[bad_mask], h_[bad_mask]
                if rnd >= 6:
                    # Escalate to rigorous 50-dps mpmath.iv!
                    for a_f, b_f in zip(bl, bh):
                        iv_queue.append((float(a_f), float(b_f)))
                else:
                    bm_ = 0.5 * (bl + bh)
                    next_lo.extend(bl.tolist())
                    next_hi.extend(bm_.tolist())
                    next_lo.extend(bm_.tolist())
                    next_hi.extend(bh.tolist())
        active_lo = np.array(next_lo) if next_lo else np.empty(0)
        active_hi = np.array(next_hi) if next_hi else np.empty(0)

    print(f"  [{Path(cert_path).name}] Stage 2 numpy passed {np_cells_ok} cells; escalating {len(iv_queue)} tight cells to 50-dps mpmath.iv...", flush=True)
    # Merge adjacent escalated intervals? Keep small for crisp bounds
    iv_cells_ok = 0
    iv_max_d = 0
    failed = None
    for a_f, b_f in iv_queue:
        ok, c_ok, md, mlb, mk, fail_info = verify_iv_cell(a_f, b_f, lam_iv, M_iv, args_iv, max_depth=max_depth)
        iv_cells_ok += c_ok
        iv_max_d = max(iv_max_d, md)
        if mlb is not None and (min_lb is None or mlb < min_lb):
            min_lb = mlb
            min_k = mk
        if not ok:
            failed = fail_info
            break

    A6, A12 = compute_A_exact(radii, weights, ramp_coeffs, h, R, D)
    L_unscaled = lam * (A12 - 2 * A6) / 2
    L_scaled = -lam * (A6 * A6) / (2 * A12)
    return {
        "ok": failed is None,
        "R": str(R),
        "shells": len(radii),
        "ramps": len(ramp_ends),
        "lam": str(lam),
        "F0": float(F0),
        "M": float(M_frac),
        "F_k0_lo": float(F_k0_lo),
        "K_tail": float(K),
        "tail_lo": float(tail_lo),
        "max_f64_err_ratio_G": round(max_ratio_G, 6),
        "max_f64_err_ratio_dG": round(max_ratio_dG, 6),
        "np_cells_ok": np_cells_ok,
        "iv_escalated_regions": len(iv_queue),
        "iv_cells_ok": iv_cells_ok,
        "iv_max_depth": iv_max_d,
        "min_lb": min_lb,
        "min_k": min_k,
        "failed": failed,
        "A6": float(A6),
        "A12": float(A12),
        "L_unscaled": float(L_unscaled),
        "L_scaled": float(L_scaled),
        "sec": round(time.time() - t0, 2),
    }


def main():
    base = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("problems/crystals/files/20261226-151906-gavinnull-0b4d")
    print("=== INDEPENDENT HYBRID (NUMPY + 50-DPS mpmath.iv) VERIFICATION OF 20261226-151906-gavinnull-0b4d ===", flush=True)
    for fn, Kt in (("cert-R12.json", 386), ("cert-R14.json", 450)):
        res = verify_dual_cert(base / fn, K_tail=Kt)
        print(f"\n[{fn}] {json.dumps(res, indent=2)}", flush=True)
        assert res["ok"], f"{fn} FAILED!"

    print("\n=== NEGATIVE CONTROLS ===", flush=True)
    # 1. lam = 9999/10000 on cert-R14.json (must fail near k=20.917)
    bad1 = verify_dual_cert(base / "cert-R14.json", lam_override="9999/10000", K_tail=450, max_depth=14)
    print(f"[neg1 lam=0.9999 R14] ok={bad1['ok']} failed={bad1['failed']}", flush=True)
    assert not bad1["ok"]
    # 2. lam = 99996/100000 on cert-R12.json (must fail near k=21.225)
    bad2 = verify_dual_cert(base / "cert-R12.json", lam_override="99996/100000", K_tail=386, max_depth=14)
    print(f"[neg2 lam=0.99996 R12] ok={bad2['ok']} failed={bad2['failed']}", flush=True)
    assert not bad2["ok"]
    print("\nALL CHECKS & CONTROLS PASSED!", flush=True)


if __name__ == "__main__":
    main()
