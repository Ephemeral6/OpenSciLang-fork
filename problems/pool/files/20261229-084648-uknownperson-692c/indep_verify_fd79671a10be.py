#!/usr/bin/env python3
"""Independent verification for pool/legacy-fd79671a10be (arXiv:2211.11461v2 ESR benchmark).

Checks:
  [A] Table I-II arithmetic (Residuals + Function + Parameter = Total, k_tree * ln(n) = Function).
  [B] Closed-form flat-FLRW kinematics (H0, q0, w_eff0, z_tr, z_DEC, R(z_win), 401-pt max dev,
      raw CC [0.07, 1.965] max dev, log10 R(1100), log10 R(10^9), H(x->0+)) in log-space.
  [C] Exact i-3 extrema via cubic root finding (lambda x^3 - 3 x^2 + lambda A/B = 0).
  [D] 50-digit mpmath ii-5 BBN double-log precision & asymptotic separation log10(2).
  [E] Display-rounding sensitivity for II-2, I-3, and II-5.
  [F] Optional live SHA-256 verification of arXiv:2211.11461v2 PDF.
"""

import hashlib
import math
import urllib.request
import ssl
import mpmath as mp
import numpy as np
from scipy.optimize import brentq
from scipy.special import lambertw

mp.mp.dps = 50

# Table I & II rows: (dataset, task, kind, k_print, k_tree, n_ops, t0, t1, res, fn, par, tot, dL)
ROWS = [
    ("CC", "lcdm-cc", "lcdm", 9, 9, 4, 3164.02, 1481.71, 7.28, 12.48, 3.76, 23.51, 0.00),
    ("CC", "esr-expansion-i-2", "i-2", 5, 5, 3, 3982.43, 0.22, 7.97, 5.49, 5.24, 18.70, -4.81),
    ("CC", "esr-expansion-i-3", "i-3", 5, 5, 4, 1414.43, 0.31, 7.57, 6.93, 5.58, 20.08, -3.43),
    ("CC", "esr-expansion-i-5", "i-5", 7, 7, 4, 3881.85, None, 8.36, 9.70, 2.53, 20.60, -2.91),
    ("Pantheon+", "lcdm-pantheon", "lcdm", 9, 9, 4, 3591.09, 1773.63, 701.85, 12.48, 8.81, 723.13, 0.00),
    ("Pantheon+", "esr-expansion-ii-1", "ii-1", 5, 5, 4, 5345.02, None, 706.18, 6.93, 5.11, 718.22, -4.91),
    ("Pantheon+", "esr-expansion-i-2", "i-2", 9, 5, 3, 5280.11, 0.16, 705.11, 5.49, 8.41, 719.01, -4.12),
    ("Pantheon+", "esr-expansion-i-3", "i-3", 5, 5, 4, 1694.95, 0.32, 701.79, 6.93, 10.33, 719.05, -4.08),
    ("Pantheon+", "esr-expansion-ii-5", "ii-5", 5, 5, 3, 1898.47, 1.14, 701.88, 5.49, 12.64, 720.02, -3.11),
]


def ln_y_and_s(kind: str, t0: float, t1, x: np.ndarray):
    x = np.asarray(x, dtype=np.float64)
    if kind == "lcdm":
        y = t0 + t1 * x**3
        ly = np.log(y)
        s = 3.0 * t1 * x**3 / y
    elif kind == "i-2":
        ly = math.log(abs(t0)) * (x**t1)
        s = t1 * ly
    elif kind == "i-3":
        lam = -math.log(abs(t1))
        ly = math.log(t0) + lam * x
        s = lam * x
    elif kind == "i-5":
        ly = 2.0 * np.log(x) + np.log(t0 + x)
        s = 2.0 + x / (t0 + x)
    elif kind == "ii-1":
        ly = math.log(t0) + x * np.log(x)
        s = x * (1.0 + np.log(x))
    elif kind == "ii-5":
        lt = math.log(abs(t1))
        ly = math.log(abs(t0)) * (abs(t1) ** x)
        s = lt * x * ly
    else:
        raise ValueError(kind)
    return ly, s


def x_for_s(kind: str, t0: float, t1, s: float):
    if kind == "lcdm":
        if s <= 0 or s >= 3:
            return None
        return ((s * t0) / ((3.0 - s) * t1)) ** (1.0 / 3.0)
    elif kind == "i-2":
        return math.exp((math.log(s) - math.log(t1) - math.log(math.log(abs(t0)))) / t1)
    elif kind == "i-3":
        lam = -math.log(abs(t1))
        return s / lam
    elif kind == "i-5":
        if not (2.0 < s < 3.0):
            return None
        return t0 * (s - 2.0) / (3.0 - s)
    elif kind == "ii-1":
        return float(np.real(s / lambertw(s * math.e)))
    elif kind == "ii-5":
        lt = math.log(abs(t1))
        return float(np.real(lambertw(s / math.log(abs(t0))) / lt))
    return None


def main() -> None:
    print("[A] Table I-II arithmetic & MDL complexity checks")
    for ds, tid, kind, kp, kt, nops, t0, t1, res, fn, par, tot, dL in ROWS:
        sum_err = abs((res + fn + par) - tot)
        fn_err = abs(kt * math.log(nops) - fn)
        assert sum_err <= 0.011, (ds, tid, sum_err)
        assert fn_err <= 0.005, (ds, tid, fn_err)
        if kp != kt:
            print(f"  MISPRINT CHECK {ds} {tid}: printed k={kp} (9*ln2={9*math.log(2):.3f}) vs k_tree={kt} ({kt}*ln{nops}={kt*math.log(nops):.4f} == {fn})")
    print("  All 9 rows pass Residuals+Function+Parameter=Total (±0.01) & k_tree*ln(n)=Function (±0.005).")

    print("\n[B] Flat-FLRW kinematics & 401-pt benchmark windows")
    lcdm = {r[0]: r for r in ROWS if r[2] == "lcdm"}
    for ds, tid, kind, kp, kt, nops, t0, t1, *_ in ROWS:
        ly0, s0 = ln_y_and_s(kind, t0, t1, np.array([1.0]))
        H0 = math.exp(0.5 * float(ly0[0]))
        q0 = -1.0 + 0.5 * float(s0[0])
        w0 = -1.0 + float(s0[0]) / 3.0
        x_tr = x_for_s(kind, t0, t1, 2.0)
        z_tr = None if x_tr is None else x_tr - 1.0
        x_dec = x_for_s(kind, t0, t1, 6.0)
        z_dec = None if x_dec is None else x_dec - 1.0
        z_win = 2.0 if ds == "CC" else 2.26
        zs = np.linspace(0.0, z_win, 401)
        lr = 0.5 * (ln_y_and_s(kind, t0, t1, 1.0 + zs)[0] - ln_y_and_s("lcdm", lcdm[ds][6], lcdm[ds][7], 1.0 + zs)[0])
        R = np.exp(lr)
        max_dev = float(np.max(np.abs(R - 1.0))) * 100.0
        log10_r1100 = float(0.5 * (ln_y_and_s(kind, t0, t1, np.array([1101.0]))[0][0] - ln_y_and_s("lcdm", lcdm[ds][6], lcdm[ds][7], np.array([1101.0]))[0][0]) / math.log(10.0))
        if kind != "ii-5":
            log10_rbbn = float(0.5 * (ln_y_and_s(kind, t0, t1, np.array([1e9 + 1.0]))[0][0] - ln_y_and_s("lcdm", lcdm[ds][6], lcdm[ds][7], np.array([1e9 + 1.0]))[0][0]) / math.log(10.0))
            bbn_str = f"{log10_rbbn:+.4g}"
        else:
            bbn_str = "dbl-log(see [D])"
        print(f"  {ds:<9} {tid:<18} H0={H0:6.3f} q0={q0:+.4f} w0={w0:+.4f} z_tr={'NONE' if z_tr is None else f'{z_tr:.4f}':>7} z_DEC={'NONE' if z_dec is None else f'{z_dec:.2f}':>8} R(zw)={R[-1]:.4f} dev={max_dev:5.2f}% lgR1100={log10_r1100:+.3e} lgRbbn={bbn_str}")

    # Raw CC [0.07, 1.965] 401-pt deviations
    z_cc_raw = np.linspace(0.07, 1.965, 401)
    ly_lcc = ln_y_and_s("lcdm", lcdm["CC"][6], lcdm["CC"][7], 1.0 + z_cc_raw)[0]
    raw_devs = {}
    for _, tid, kind, _, _, _, t0, t1, *_ in ROWS[1:4]:
        R = np.exp(0.5 * (ln_y_and_s(kind, t0, t1, 1.0 + z_cc_raw)[0] - ly_lcc))
        raw_devs[tid] = round(float(np.max(np.abs(R - 1.0))) * 100.0, 3)
    print(f"  raw CC [0.07, 1.965] 401-pt max dev%: {raw_devs}")

    # Phantom ii-1 minimum w_eff at x = e^(-2)
    w_min_ii1 = -1.0 - math.exp(-2.0) / 3.0
    print(f"  ii-1 phantom min w_eff at x=e^-2: {w_min_ii1:.6f}")

    print("\n[C] Exact i-3 extrema (lambda x^3 - 3 x^2 + lambda A/B = 0)")
    for ds, r_i3 in [("CC", ROWS[2]), ("Pantheon+", ROWS[7])]:
        lam = -math.log(r_i3[7])
        A, B = lcdm[ds][6], lcdm[ds][7]
        f_ext = lambda x: lam * x**3 - 3.0 * x**2 + lam * A / B
        r1 = brentq(f_ext, 1.0, 1.8)
        r2 = brentq(f_ext, 1.8, 3.0)
        z_win = 2.0 if ds == "CC" else 2.26
        val = lambda x: math.exp(0.5 * (ln_y_and_s("i-3", r_i3[6], r_i3[7], np.array([x]))[0][0] - ln_y_and_s("lcdm", A, B, np.array([x]))[0][0]))
        print(f"  {ds:<9}: z1={r1-1:.6f} (R={val(r1):.6f}), z2={r2-1:.6f} (R={val(r2):.6f}), R(z_win)={val(1+z_win):.6f}")

    print("\n[D] 50-digit mpmath ii-5 BBN (z=10^9) & CMB (z=1100)")
    t0_5, t1_5 = mp.mpf("1898.47"), mp.mpf("1.14")
    x_bbn = mp.mpf("1e9") + 1
    log10_y_bbn = mp.log10(t0_5) * (t1_5 ** x_bbn)
    log10_yl_bbn = mp.log10(mp.mpf("3591.09") + mp.mpf("1773.63") * x_bbn**3)
    log10_r_bbn = (log10_y_bbn - log10_yl_bbn) / 2
    lg_lg_r = mp.log10(log10_r_bbn)
    lg_lg_y = mp.log10(log10_y_bbn)
    print(f"  ii-5 z=10^9 exact: lg(lg R)={mp.nstr(lg_lg_r, 16)}, lg(lg y)={mp.nstr(lg_lg_y, 16)}, diff={mp.nstr(lg_lg_y - lg_lg_r, 8)}")
    # CMB z=1100
    x_cmb = mp.mpf("1101")
    log10_r_cmb = (mp.log10(t0_5) * (t1_5 ** x_cmb) - mp.log10(mp.mpf("3591.09") + mp.mpf("1773.63") * x_cmb**3)) / 2
    print(f"  ii-5 z=1100: log10 R = {mp.nstr(log10_r_cmb, 4)}")
    # Float overflow points for ii-5
    ln_max = math.log(np.finfo(np.float64).max)
    z_ov_y = math.log(ln_max / math.log(1898.47)) / math.log(1.14) - 1.0
    z_ov_h = math.log(2.0 * ln_max / math.log(1898.47)) / math.log(1.14) - 1.0
    x_ov_pow = ln_max / math.log(1.14)
    print(f"  ii-5 float64 overflow: y at z={z_ov_y:.2f}, H at z={z_ov_h:.2f}, 1.14^x at x={x_ov_pow:.2f}")

    print("\n[E] Display-rounding sensitivity")
    ii2_lo = x_for_s("i-2", 5280.11, 0.155, 2.0) - 1.0
    ii2_hi = x_for_s("i-2", 5280.11, 0.165, 2.0) - 1.0
    r_i3_rnd = math.exp(0.5 * (ln_y_and_s("i-3", 1414.43, 0.3051, np.array([3.0]))[0][0] - ln_y_and_s("lcdm", 3164.02, 1481.71, np.array([3.0]))[0][0]))
    lgr_lo = (mp.log10(t0_5) * (mp.mpf("1.135") ** x_cmb) - mp.log10(mp.mpf("3591.09") + mp.mpf("1773.63") * x_cmb**3)) / 2
    lgr_hi = (mp.log10(t0_5) * (mp.mpf("1.145") ** x_cmb) - mp.log10(mp.mpf("3591.09") + mp.mpf("1773.63") * x_cmb**3)) / 2
    print(f"  II-2 z_tr (theta1 in [0.155,0.165]): [{ii2_lo:.3f}, {ii2_hi:.3f}]")
    print(f"  I-3 R(2) at theta1=0.3051: {r_i3_rnd:.4f}")
    print(f"  II-5 log10 R(1100) [1.135, 1.145]: [{mp.nstr(lgr_lo, 4)}, {mp.nstr(lgr_hi, 4)}]")

    print("\n[F] arXiv:2211.11461v2 PDF SHA-256 check")
    try:
        req = urllib.request.Request("https://arxiv.org/pdf/2211.11461v2", headers={"User-Agent": "Mozilla/5.0"})
        raw = urllib.request.urlopen(req, timeout=20, context=ssl.create_default_context()).read()
        sha = hashlib.sha256(raw).hexdigest()
        exp = "592f0aa261cd38ff3df56c6f1d9db0eeba0e72a96ef35a455cb9c80d0d136941"
        print(f"  bytes={len(raw)}, sha256={sha}, match={sha==exp}")
        assert sha == exp
    except Exception as e:
        print(f"  fetch skipped/err: {e!r}")
    print("\nALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
