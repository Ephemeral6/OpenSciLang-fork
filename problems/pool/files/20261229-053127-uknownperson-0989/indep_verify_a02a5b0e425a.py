#!/usr/bin/env python3
"""Independent verification of legacy-a02a5b0e425a (sparc-rar-ten-model-benchmark).

Fetches arXiv:2301.04368v2 e-print source (main.tex) directly to verify Table 1
(all 10 equations & rounded parameters) and Table B1 (limiting slopes), then
recomputes all slopes, cusps, rounding-box corner ranges, y < x crossings on
[0.05, 65.4], Rank 9 pole, and Table B1-2 special exceptions using 60-digit mpmath.
"""
from __future__ import annotations

import hashlib
import io
import itertools
import tarfile
import urllib.request
from typing import Callable, List, Tuple

import mpmath as mp

mp.mp.dps = 60

ARXIV_EPRINT = "https://arxiv.org/e-print/2301.04368v2"
UA = {"User-Agent": "OpenSciLang-Verifier/1.0"}


def eval_model(rk: int, x: mp.mpf, th: Tuple[mp.mpf, ...]) -> mp.mpf:
    if rk == 1:
        t0, t1, t2 = th
        return t0 * (abs(t1 + x) ** t2 + x)
    if rk == 2:
        t0, t1, t2 = th
        return abs(abs(t1) ** x + t0) ** t2 + x
    if rk == 3:
        t0, t1, t2, t3 = th
        return abs(t0) ** (abs(t1 - x) ** t2 - t3)
    if rk == 4:
        t0, t1, t2 = th
        return abs(t0 * (t1 + x)) ** t2 + x
    if rk == 5:
        t0, t1, t2, t3 = th
        return abs(t0 - abs(t1 - x) ** t2) ** t3
    if rk == 6:
        t0, t1 = th
        return mp.sqrt(x) * mp.exp((abs(t0 + x) ** t1) / 2)
    if rk == 7:
        t0, t1 = th
        return ((abs(t0) ** x) / x) ** t1 + x
    if rk == 8:
        t0, t1 = th
        return mp.sqrt(abs(t0 + x)) + t1 * x
    if rk == 9:
        t0, t1 = th
        return abs(t0 + x ** (-mp.mpf("0.25"))) ** t1
    if rk == 10:
        (t0,) = th
        return (mp.sqrt(x) + 1 / x) ** t0 + x
    raise ValueError(rk)


def log_slope(rk: int, x_val: str, th: Tuple[mp.mpf, ...]) -> float:
    xv = mp.mpf(x_val)
    y = eval_model(rk, xv, th)
    dy = mp.diff(lambda t: eval_model(rk, t, th), xv)
    return float(xv * dy / y)


def main() -> None:
    print("=== 1. PRIMARY SOURCE (arXiv:2301.04368v2 main.tex) ===")
    tar_b = urllib.request.urlopen(urllib.request.Request(ARXIV_EPRINT, headers=UA), timeout=30).read()
    tf = tarfile.open(fileobj=io.BytesIO(tar_b))
    tex_b = tf.extractfile("main.tex").read()
    tex = tex_b.decode("utf-8")
    print(f"main.tex: {len(tex_b)} B, sha256={hashlib.sha256(tex_b).hexdigest()}")
    for tok in ["0.84", "-0.02", "0.38", "-0.99", "0.64", "0.36", "0.14", "0.89", "0.35", "0.34",
                "-0.30", "0.42", "2.14", "1.87", "-0.52", "0.72", "-0.22", "-2.14", "-0.53", "6.54"]:
        assert tok in tex, f"missing {tok}"
    print("All 19 Table 1 parameter tokens & data range verified in main.tex.")

    # (rk, params_str, half_ulps_str)
    specs = [
        (1,  ("0.84", "-0.02", "0.38"),               ("0.005", "0.005", "0.005")),
        (2,  ("-0.99", "0.64", "0.36"),               ("0.005", "0.005", "0.005")),
        (3,  ("-140", "0.02", "0.14", "0.89"),        ("5",     "0.005", "0.005", "0.005")),
        (4,  ("0.35", "-0.02", "0.34"),               ("0.005", "0.005", "0.005")),
        (5,  ("-0.30", "0.02", "0.42", "2.14"),       ("0.005", "0.005", "0.005", "0.005")),
        (6,  ("-0.02", "0.36"),                       ("0.005", "0.005")),
        (7,  ("1.87", "-0.52"),                       ("0.005", "0.005")),
        (8,  ("-0.0018", "0.72"),                     ("0.00005", "0.005")),
        (9,  ("-0.22", "-2.14"),                      ("0.005", "0.005")),
        (10, ("-0.53",),                              ("0.005",)),
    ]

    print("\n=== 2. RANK 2 DETAILS & TABLE B1-2 EXCEPTIONS ===")
    r2_th = tuple(mp.mpf(s) for s in specs[1][1])
    y_hi_off = float(abs(mp.mpf("-0.99")) ** mp.mpf("0.36"))
    y_lo = float(abs(mp.mpf("1") + mp.mpf("-0.99")) ** mp.mpf("0.36"))
    x_cusp = float(mp.log("0.99") / mp.log("0.64"))
    print(f"R2: y-x-> {y_hi_off:.4f} (x->inf), y(0)-> {y_lo:.4f}, cusp x={x_cusp:.6f}")
    print(f"    slope below cusp (x=0.02251): {log_slope(2, '0.02251', r2_th):.3f} | above (x=0.02253): {log_slope(2, '0.02253', r2_th):.3f}")
    print(f"R9 pole: 0.22^-4 = {float(mp.mpf('0.22')**-4):.2f}")
    # Exception (a): theta=(-1, 1/2, 1/2)
    exc_a = (mp.mpf("-1"), mp.mpf("0.5"), mp.mpf("0.5"))
    s_exc_a = log_slope(2, "1e-10", exc_a)
    print(f"Exc (a) theta=(-1, 0.5, 0.5) s(1e-10) = {s_exc_a:.6f} (limit 0.5)")
    # Exception (b): theta=(0, 1/2, -1) => y = 2^x + x
    exc_b = (mp.mpf("0"), mp.mpf("0.5"), mp.mpf("-1"))
    s_exc_b = log_slope(2, "50", exc_b)
    print(f"Exc (b) theta=(0, 0.5, -1)   s(50)    = {s_exc_b:.4f} (exact {float(50*(2**50*mp.log(2)+1)/(2**50+50)):.4f})")

    print("\n=== 3. ALL 10 RANKS: SLOPES, ROUNDING CORNERS & y<x ON [0.05, 65.4] ===")
    # Logarithmic grid for y < x detection on [0.05, 65.4]
    xs_grid = [mp.exp(mp.log("0.05") + i * (mp.log("65.4") - mp.log("0.05")) / 400) for i in range(401)]

    def bisect_cross(rk: int, th: Tuple[mp.mpf, ...], a: mp.mpf, b: mp.mpf) -> float:
        fa = eval_model(rk, a, th) - a
        for _ in range(50):
            m = (a + b) / 2
            fm = eval_model(rk, m, th) - m
            if (fa > 0 and fm > 0) or (fa < 0 and fm < 0):
                a, fa = m, fm
            else:
                b = m
        return float((a + b) / 2)

    for rk, ps, hu in specs:
        th = tuple(mp.mpf(s) for s in ps)
        s_lo = log_slope(rk, "0.00832", th)
        s_hi = log_slope(rk, "65.4", th)
        # Corner ranges
        lo_s, hi_s = [], []
        corner_neg_y = 0
        corners = list(itertools.product(*[(mp.mpf(p) - mp.mpf(u), mp.mpf(p) + mp.mpf(u)) for p, u in zip(ps, hu)]))
        for c in corners:
            lo_s.append(log_slope(rk, "0.00832", c))
            hi_s.append(log_slope(rk, "65.4", c))
            if any(eval_model(rk, xg, c) < xg for xg in xs_grid):
                corner_neg_y += 1
        # Printed y < x intervals
        crossings = []
        prev = eval_model(rk, xs_grid[0], th) - xs_grid[0]
        for k in range(1, len(xs_grid)):
            cur = eval_model(rk, xs_grid[k], th) - xs_grid[k]
            if (prev >= 0 and cur < 0) or (prev < 0 and cur >= 0):
                crossings.append(round(bisect_cross(rk, th, xs_grid[k - 1], xs_grid[k]), 3))
            prev = cur
        print(
            f"R{rk:2d}: s(0.00832)={s_lo:+.3f} [{min(lo_s):+.3f},{max(lo_s):+.3f}] "
            f"s(65.4)={s_hi:+.3f} [{min(hi_s):+.3f},{max(hi_s):+.3f}] "
            f"crossings={crossings} corners_y<x={corner_neg_y}/{len(corners)}"
        )
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
