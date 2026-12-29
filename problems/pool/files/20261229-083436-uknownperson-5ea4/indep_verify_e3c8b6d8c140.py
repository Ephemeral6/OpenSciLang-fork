#!/usr/bin/env python3
"""Independent verification for pool/legacy-e3c8b6d8c140 (dual-beacon HTS).

Uses the exact Gauss hypergeometric reduction for the azimuthal integral:
  (1/2pi) int_0^{2pi} (a^2 + c^2 +/- 2ac cos th)^(5/6) dth
    = max(a, c)^(5/3) * 2F1(-5/6, -5/6; 1; (min(a,c)/max(a,c))^2)
evaluated via scipy.special.hyp2f1 with 128-point Gauss-Legendre radial quadrature
(completely independent of the author's 96x128 tensor-product loop, much faster,
and < 15 MB peak RAM).
"""

import math
import numpy as np
from scipy.special import hyp2f1

L = 511.0
b = 0.11
step = 0.0167
dz = 0.5
z = np.linspace(0.0, L, 1023)
s_cross = step * np.arange(22)
s_non = step * np.arange(1, 22)

# 128-point Gauss-Legendre on [0, 1]
ug, uw = np.polynomial.legendre.leggauss(128)
u = 0.5 * (ug + 1.0)
uw = 0.5 * uw
K = u * np.arccos(u) - (u ** 2) * (3.0 - 2.0 * u ** 2) * np.sqrt(1.0 - u ** 2)
KW = K * uw  # shape (128,)


def azim_avg_56(a: np.ndarray, c: np.ndarray) -> np.ndarray:
    """Exact azimuthal average of (a^2 + c^2 + 2ac cos th)^(5/6)."""
    aa = np.abs(a)
    cc = np.abs(c)
    mx = np.maximum(aa, cc)
    mn = np.minimum(aa, cc)
    out = np.zeros_like(mx, dtype=np.float64)
    pos = mx > 0.0
    ratio_sq = np.zeros_like(mx, dtype=np.float64)
    ratio_sq[pos] = (mn[pos] / mx[pos]) ** 2
    # Note: 2F1(-5/6, -5/6; 1; 1) converges because 1 - (-5/6) - (-5/6) = 8/3 > 0
    out[pos] = (mx[pos] ** (5.0 / 3.0)) * np.asarray(hyp2f1(-5.0 / 6.0, -5.0 / 6.0, 1.0, ratio_sq[pos]), dtype=np.float64)
    return out


def wf_row(sep: np.ndarray, D: float) -> np.ndarray:
    a = (1.0 - z / L)[:, None] * u[None, :]  # (1023, 128)
    c = (sep / D)[:, None] * np.ones((1, u.size), dtype=np.float64)
    # Note both +2ac cos th and -2ac cos th have the same azimuthal average
    br = np.abs(a) ** (5.0 / 3.0) - azim_avg_56(a, c)
    # Original integral is over theta in [0, 2*pi], so multiply average by 2*pi
    val = (br @ KW) * (2.0 * math.pi)
    return -2.91 * ((16.0 / math.pi) ** 2) * (D ** (-1.0 / 3.0)) * val


def build_matrix(D: float, reading: str) -> np.ndarray:
    dth = b / L
    rows = []
    for s in s_cross:
        sep = (s - z * dth) if reading == "A" else (s * (1.0 - z / L) - b * z / L)
        rows.append(wf_row(sep, D))
    for s in s_non:
        sep = (s + z * dth) if reading == "A" else (s * (1.0 - z / L) + b * z / L)
        rows.append(wf_row(sep, D))
    return np.vstack(rows)


def fwhm(row: np.ndarray) -> tuple[float, float]:
    pk = int(np.argmax(row))
    half = row[pk] / 2.0
    lo = pk
    while lo > 0 and row[lo] > half:
        lo -= 1
    hi = pk
    while hi < row.size - 1 and row[hi] > half:
        hi += 1
    return float(z[pk]), float((hi - lo) * dz)


def main() -> None:
    print("[A] Geometry and scaling sensitivity checks")
    print(f"  grid points={z.size}, dz={z[1]-z[0]:.4f}, cross_max_cm={100*s_cross[-1]:.2f}, rows={s_cross.size+s_non.size}")
    print(f"  threshold 35 / 0.026 -> implied sigma_max={35/0.026:.2f}")
    f43 = (2.64 / 1.5) ** (4.0 / 3.0)
    f23 = (2.64 / 1.5) ** (2.0 / 3.0)
    print(f"  height factor h^(-4/3)={f43:.4f}, h^(-2/3)={f23:.4f}, ratio={f43/f23:.4f} (+{(f43/f23-1)*100:.2f}%)")
    dth = b / L
    lit = [s / dth for s in s_cross[1:] if s / dth <= L]
    geo = [s * L / (s + b) for s in s_cross[1:]]
    b_350 = s_cross[-1] * (L - 350.0) / 350.0
    print(f"  reading A notches inside path: {len(lit)}, last={lit[-1]:.2f} m")
    print(f"  reading B last notch: {geo[-1]:.2f} m; b needed for 350 m: {b_350:.4f} m")

    print("\n[B] SVD resolution matrices (exact 2F1 azimuthal avg + 128-pt GL)")
    ripples_200 = []
    ripples_300 = []
    slopes_511 = []
    for D in (0.0118, 0.0167):
        for reading in ("B", "A"):
            M = build_matrix(D, reading)
            U, S, Vt = np.linalg.svd(M, full_matrices=False)
            keep = S >= 0.026 * S[0]
            k = int(np.sum(keep))
            # Resolution matrix R = V_k V_k^T (since P M = V_k S_k^-1 U_k^T U S V^T = V_k V_k^T)
            Vk = Vt[keep]  # (k, 1023)
            flat = Vk.T @ (Vk @ np.ones(z.size))
            r200 = float(np.max(np.abs(flat[z <= 200.0] - 1.0)))
            r300 = float(np.max(np.abs(flat[z <= 300.0] - 1.0)))
            r511 = float(np.max(np.abs(flat - 1.0)))
            ripples_200.append(r200)
            ripples_300.append(r300)

            true = np.where(z < L / 2.0, 1.0, 2.0)
            rec = Vk.T @ (Vk @ true)
            pts = [round(float(rec[int(q / dz)]), 3) for q in (100, 200, 300, 400)]
            m200 = (z >= 20.0) & (z <= 200.0)
            m300 = (z >= 20.0) & (z <= 300.0)
            m350 = (z >= 20.0) & (z <= 350.0)
            m511 = (z >= 20.0) & (z <= 511.0)
            sl = {}
            for name, msk in (("200", m200), ("300", m300), ("350", m350), ("511", m511)):
                sl[name] = (
                    100.0 * float(np.polyfit(z[msk], true[msk], 1)[0]),
                    100.0 * float(np.polyfit(z[msk], rec[msk], 1)[0]),
                )
            slopes_511.append(sl["511"][1])
            print(f"\n  D={D:.4f} m, reading {reading}: sigma_max={S[0]:.4g} (x dz={S[0]*dz:.4g}), kept={k}/43, S/S0[:6]={np.round(S[:6]/S[0], 4).tolist()}")
            if D == 0.0167 and reading == "B":
                for zq in (50, 125, 200, 275):
                    idx = int(round(zq / dz))
                    row = Vk.T @ Vk[:, idx]
                    pz, w = fwhm(row)
                    print(f"    influence z={zq} m: peak={pz:.1f} m, FWHM={w:.1f} m")
            print(f"    ripple max|dev|: [0,200]={r200:.5f}, [0,300]={r300:.5f}, [0,511]={r511:.5f}")
            print(f"    step rec at 100/200/300/400 m: {pts}")
            print(
                f"    slope /100m (true, rec): [20,200]={sl['200'][0]:+.3f},{sl['200'][1]:+.3f} | "
                f"[20,300]={sl['300'][0]:+.3f},{sl['300'][1]:+.3f} | "
                f"[20,350]={sl['350'][0]:+.3f},{sl['350'][1]:+.3f} | "
                f"[20,511]={sl['511'][0]:+.5f},{sl['511'][1]:+.5f}"
            )

    print(f"\n[C] Envelope summary across 4 settings")
    print(f"  [0,200] m max|dev|: [{min(ripples_200):.5f}, {max(ripples_200):.5f}]")
    print(f"  [0,300] m max|dev|: [{min(ripples_300):.5f}, {max(ripples_300):.5f}]")
    print(f"  [20,511] m rec slope /100m: [{min(slopes_511):.5f}, {max(slopes_511):.5f}] (all negative: {all(x < 0 for x in slopes_511)})")
    print("\nALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
