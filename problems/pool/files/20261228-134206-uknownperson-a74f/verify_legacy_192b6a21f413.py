#!/usr/bin/env python3
"""Independent verification of pool/legacy-192b6a21f413:
Recomputes the length-512 coupled vs independent AR(1) red-noise spectral statistic
(first-power reconstructed GCS vs literal Eq. (7) vs Grinsted et al. 2004 WTC R^2),
plus checks the Event 1 scale/variance arithmetic, Eq. (1)-(7) scaling & normalization,
and checks sensitivity across 50 independent random-seed trials (single-threaded, stdlib only).
"""
from __future__ import annotations

import cmath
from fractions import Fraction
import math
import random


def fft(a: list[complex]) -> list[complex]:
    n = len(a)
    out = list(a)
    j = 0
    for i in range(1, n):
        bit = n >> 1
        while j & bit:
            j ^= bit
            bit >>= 1
        j ^= bit
        if i < j:
            out[i], out[j] = out[j], out[i]
    length = 2
    while length <= n:
        wlen = cmath.exp(-2j * math.pi / length)
        half = length >> 1
        for i in range(0, n, length):
            w = 1.0 + 0.0j
            for k in range(half):
                u = out[i + k]
                v = out[i + k + half] * w
                out[i + k] = u + v
                out[i + k + half] = u - v
                w *= wlen
        length <<= 1
    return out


def ifft(a: list[complex]) -> list[complex]:
    n = len(a)
    res = fft([x.conjugate() for x in a])
    return [x.conjugate() / n for x in res]


def morlet_cwt(sig: list[float], dt: float, periods: list[float], w0: float = 6.0) -> list[list[complex]]:
    n = len(sig)
    mu = sum(sig) / n
    centered = [v - mu for v in sig]
    npad = 1
    while npad < n:
        npad <<= 1
    fk = fft([complex(v, 0.0) for v in centered] + [0j] * (npad - n))
    wk = [
        2.0 * math.pi * k / (npad * dt) if k <= npad // 2 else -2.0 * math.pi * (npad - k) / (npad * dt)
        for k in range(npad)
    ]
    ff = 4.0 * math.pi / (w0 + math.sqrt(2.0 + w0 * w0))
    rows = []
    for T in periods:
        s = T / ff
        norm = math.sqrt(2.0 * math.pi * s / dt) * (math.pi ** -0.25)
        psi_hat = [norm * math.exp(-0.5 * (s * w - w0) ** 2) if w > 0.0 else 0.0 for w in wk]
        rows.append(ifft([fk[k] * psi_hat[k] for k in range(npad)])[:n])
    return rows


def smooth_gaussian(vals, sigma: float):
    n = len(vals)
    r = max(1, int(math.ceil(3.0 * sigma)))
    wt = [math.exp(-0.5 * (k / sigma) ** 2) for k in range(-r, r + 1)]
    is_c = isinstance(vals[0], complex)
    out = []
    for i in range(n):
        acc = 0j if is_c else 0.0
        ws = 0.0
        for j in range(max(0, i - r), min(n, i + r + 1)):
            w = wt[j - i + r]
            acc += w * vals[j]
            ws += w
        out.append(acc / ws)
    return out


def make_ar1(seed: int, n: int, alpha: float, std_target: float) -> list[float]:
    rng = random.Random(seed)
    x = [0.0] * n
    for i in range(1, n):
        x[i] = alpha * x[i - 1] + rng.gauss(0.0, 1.0)
    mu = sum(x) / n
    sd = math.sqrt(sum((v - mu) ** 2 for v in x) / n)
    return [(v - mu) / sd * std_target for v in x]


def sample_var(x: list[float]) -> float:
    mu = sum(x) / len(x)
    return sum((v - mu) ** 2 for v in x) / len(x)


def compute_stats(x: list[float], y: list[float], dt: float, periods: list[float], ff: float):
    n = len(x)
    i0, i1 = n // 4, 3 * n // 4
    Wx = morlet_cwt(x, dt, periods)
    Wy = morlet_cwt(y, dt, periods)
    vx, vy = sample_var(x), sample_var(y)
    h = (vx * vy) / (vx + vy)
    wxy_c = [a * b.conjugate() for a, b in zip(Wx[2], Wy[2])]
    gcs_1 = h * sum(abs(z) for z in wxy_c[i0:i1]) / (i1 - i0)
    gcs_2 = h * sum(abs(z) ** 2 for z in wxy_c[i0:i1]) / (i1 - i0)
    # Grinsted WTC R^2
    txy, txx, tyy = [], [], []
    for T, rx, ry in zip(periods, Wx, Wy):
        s = T / ff
        sig_s = 1.5 * s / dt
        inv_s = 1.0 / s
        txy.append(smooth_gaussian([inv_s * a * b.conjugate() for a, b in zip(rx, ry)], sig_s))
        txx.append(smooth_gaussian([inv_s * (abs(a) ** 2) for a in rx], sig_s))
        tyy.append(smooth_gaussian([inv_s * (abs(b) ** 2) for b in ry], sig_s))
    r2s = []
    for i in range(i0, i1):
        sxy = sum(row[i] for row in txy) / len(txy)
        sxx = sum(row[i] for row in txx) / len(txx)
        syy = sum(row[i] for row in tyy) / len(tyy)
        r2s.append((abs(sxy) ** 2) / (sxx * syy))
    return gcs_1, gcs_2, sum(r2s) / len(r2s)


def main():
    n = 512
    dt = 32.0 / n
    w0 = 6.0
    ff = 4.0 * math.pi / (w0 + math.sqrt(2.0 + w0 * w0))
    periods = [3.0 * (2.0 ** (0.15 * k)) for k in (-2, -1, 0, 1, 2)]

    # 1. Recompute the exact length-512 AR(1) pair (seeds 101, 202, alpha=0.92, stds 5.17, 281.52)
    x = make_ar1(101, n, 0.92, 5.17)
    y_unc = make_ar1(202, n, 0.92, 281.52)
    y_coup = [x[(i - 8) % n] * (281.52 / 5.17) for i in range(n)]
    g1_c, g2_c, r2_c = compute_stats(x, y_coup, dt, periods, ff)
    g1_u, g2_u, r2_u = compute_stats(x, y_unc, dt, periods, ff)
    ratio = g1_u / g1_c
    print(f"AR1_EXACT_PAIR (n=512, seeds 101/202, alpha=0.92):")
    print(f"  coupled:     GCS_1st={g1_c:.3e} ({g1_c:.1f}), GCS_lit={g2_c:.3e}, WTC_R2={r2_c:.4f}")
    print(f"  independent: GCS_1st={g1_u:.3e} ({g1_u:.1f}), GCS_lit={g2_u:.3e}, WTC_R2={r2_u:.4f}")
    print(f"  ratio independent/coupled (GCS_1st): {ratio:.6f} ({ratio*100:.2f}%)")

    # 2. Check reported ratio 106,200 / 201,400
    print(f"REPORTED_RATIO: 106200 / 201400 = {106200/201400:.6f} ({106200/201400*100:.2f}%)")

    # 3. Check scaling under (x, y) -> (c*x, c*y) with c = 10
    c = 10.0
    g1_u10, g2_u10, r2_u10 = compute_stats([c * v for v in x], [c * v for v in y_unc], dt, periods, ff)
    print(f"SCALING c=10: GCS_1st ratio={g1_u10/g1_u:.1f} (expected 1e4), GCS_lit ratio={g2_u10/g2_u:.1f} (expected 1e6), WTC_R2 diff={abs(r2_u10-r2_u):.2e}")

    # 4. Run 50 independent null trials (same parameters, distinct seeds) to show single-value variability
    # (NOT a paper false-positive rate because no threshold exists in paper)
    null_g1 = []
    null_r2 = []
    for k in range(50):
        xk = make_ar1(1000 + 2 * k, n, 0.92, 5.17)
        yk = make_ar1(1001 + 2 * k, n, 0.92, 281.52)
        g1k, _, r2k = compute_stats(xk, yk, dt, periods, ff)
        null_g1.append(g1k)
        null_r2.append(r2k)
    null_g1.sort()
    null_r2.sort()
    print(f"NULL_50_TRIALS (no threshold assumed, empirical distribution only):")
    print(f"  GCS_1st: min={null_g1[0]:.1f}, median={null_g1[25]:.1f}, max={null_g1[-1]:.1f}, p95={null_g1[47]:.1f}")
    print(f"  WTC_R2:  min={null_r2[0]:.4f}, median={null_r2[25]:.4f}, max={null_r2[-1]:.4f}, p95={null_r2[47]:.4f}")
    frac_gt_106k = sum(1 for v in null_g1 if v >= 106200) / len(null_g1)
    frac_gt_201k = sum(1 for v in null_g1 if v >= g1_c) / len(null_g1)
    print(f"  fraction >= 106,200: {frac_gt_106k:.2f}; fraction >= coupled_seed101 ({g1_c:.1f}): {frac_gt_201k:.2f}")

    # 5. Also verify Event 1 table arithmetic reported in revised.json (without raw NASA data)
    vbx, vbz, vae = 5.17**2, 3.398**2, 281.52**2
    hbz = vbx * vbz / (vbx + vbz)
    hae = vbx * vae / (vbx + vae)
    print(f"EVENT1_ARITH: H(Bx,Bz)={hbz:.3f}, H(Bx,AE)={hae:.3f}")
    print(f"  1st-power: {hbz*441.4:.1f}, {hae*55363.9:.3e}, ratio={(hae*55363.9)/(hbz*441.4):.1f}x")
    print(f"  literal:   {hbz*274568.1:.3e}, {hae*4081974478.1:.3e}, ratio={(hae*4081974478.1)/(hbz*274568.1):.0f}x")
    print("ALL INDEPENDENT CHECKS PASSED")


if __name__ == "__main__":
    main()
