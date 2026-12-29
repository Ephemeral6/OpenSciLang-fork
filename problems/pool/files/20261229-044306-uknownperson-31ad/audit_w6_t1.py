#!/usr/bin/env python3
"""Independent verification script for Schenzinger & Kreuter (2021),
Atmos. Meas. Tech. 14, 2787-2798 (doi:10.5194/amt-14-2787-2021),
and OpenSciLang legacy-5f2f0f89070b.

Pure Python 3.12 stdlib only. Zero bare asserts.
"""

from fractions import Fraction as F
import math


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise SystemExit(f"CHECK FAILED: {msg}")


def dist4(a, b):
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))


def knn_mean(pts, idx, k):
    p0 = pts[idx]
    ds = sorted(dist4(p0, p) for j, p in enumerate(pts) if j != idx)
    return sum(ds[:k]) / k


def c_ratio(dim: int, k: int, k_ref: int = 20) -> float:
    num = sum(math.gamma(i + 1.0 / dim) / math.gamma(i) for i in range(1, k_ref + 1)) / k_ref
    den = sum(math.gamma(i + 1.0 / dim) / math.gamma(i) for i in range(1, k + 1)) / k
    return num / den


def ols_angstrom(lams, taus):
    n = len(lams)
    xs = [math.log(x) for x in lams]
    ys = [math.log(y) for y in taus]
    xm, ym = sum(xs) / n, sum(ys) / n
    sxx = sum((x - xm) ** 2 for x in xs)
    sxy = sum((x - xm) * (y - ym) for x, y in zip(xs, ys))
    alpha_l = -sxy / sxx
    beta_l = math.exp(ym + alpha_l * xm)
    us = [x - xm for x in xs]
    mat = [
        [sum(u ** (i + j) for u in us) for j in range(3)] + [sum((u ** i) * y for u, y in zip(us, ys))]
        for i in range(3)
    ]
    for col in range(3):
        piv = max(range(col, 3), key=lambda r: abs(mat[r][col]))
        mat[col], mat[piv] = mat[piv], mat[col]
        dv = mat[col][col]
        mat[col] = [v / dv for v in mat[col]]
        for r in range(3):
            if r != col:
                fc = mat[r][col]
                mat[r] = [mat[r][c] - fc * mat[col][c] for c in range(4)]
    b0, b1, b2 = mat[0][3], mat[1][3], mat[2][3]
    alpha_q = -(b1 - 2.0 * b2 * xm)
    gamma_q = b2
    beta_q = math.exp(b0 - b1 * xm + b2 * xm * xm)
    return alpha_l, beta_l, alpha_q, gamma_q, beta_q


def main() -> None:
    th = 0.012
    print("=== [1] CE1a: Adaptive-k (5 <= k < 20) monotonicity failure ===")
    r_clr = F(1, 400)
    d5_lit = F(20, 5) * r_clr
    d6_mild = F(20, 6) * (5 * r_clr + F(1, 100)) / 6
    check(float(d5_lit) < th and float(d6_mild) > th, "mild arrival flip")
    p0 = (0.130, 0.0, 0.150, -0.060)
    pts = [
        p0,
        (0.1325, 0.0, 0.150, -0.060),
        (0.1275, 0.0, 0.150, -0.060),
        (0.130, 0.0, 0.1525, -0.060),
        (0.130, 0.0, 0.1475, -0.060),
        (0.130, 0.0, 0.150, -0.0575),
    ]
    p_cld = (0.142, 0.060, 0.130, -0.040)
    m6 = knn_mean(pts + [p_cld], 0, 6)
    c4_5, c4_6 = c_ratio(4, 5), c_ratio(4, 6)
    print(f"  k=5 clear: lit={float(d5_lit):.5f}, C4={c4_5*0.0025:.5f}, raw=0.00250")
    print(f"  mild R=0.010 -> lit(k=6)={float(d6_mild):.5f} (>0.012 CLOUDY)")
    print(f"  thin cloud R={dist4(p0,p_cld):.5f} -> lit={20/6*m6:.5f}, C4={c4_6*m6:.5f}, raw={m6:.5f} (ALL > 0.012)")
    check(20 / 6 * m6 > th and c4_6 * m6 > th and m6 > th, "all 3 scalings flip")

    print("\n=== [2] CE1b: Central vs causal backward diff at k=20 (N=25) ===")
    taus0 = [0.130 + (0.0005 if i % 2 == 0 else -0.0005) for i in range(25)]
    taus1 = taus0 + [0.150]
    def make_pts(ts, mode):
        n = len(ts); out = []
        for i in range(n):
            if mode == "back":
                dt = 0.0 if i == 0 else (ts[i] - ts[i - 1]) * 5.0
            else:
                dt = (ts[1] - ts[0]) * 5.0 if i == 0 else ((ts[i] - ts[i - 1]) * 5.0 if i == n - 1 else 0.5 * (ts[i + 1] - ts[i - 1]) * 5.0)
            out.append((ts[i], dt, 0.150, -0.060))
        return out
    cb = knn_mean(make_pts(taus0, "cent"), 24, 20)
    ca = knn_mean(make_pts(taus1, "cent"), 24, 20)
    pb0, pb1 = make_pts(taus0, "back"), make_pts(taus1, "back")
    max_db = max(knn_mean(pb1, i, 20) - knn_mean(pb0, i, 20) for i in range(25))
    check(cb < th < ca and max_db <= 1e-15, "stencil check")
    print(f"  central diff idx=24: {cb:.5f} -> {ca:.5f}; causal backward max delta={max_db:+.2e}")

    print("\n=== [3] CE2: 20/k rescaling, k=10 reversal & Fig. 7 scaling ===")
    w_d20 = (F(8, 1000) + F(14, 1000)) / 2
    w_t10 = F(20, 10) * F(8, 1000)
    check(float(w_d20) < th < float(w_t10), "k=10 reversal")
    print(f"  witness (0.008, 0.014): d20={float(w_d20):.4f} vs 2*d10={float(w_t10):.4f}")
    for d in (1, 2, 3, 4):
        c5, c10 = c_ratio(d, 5), c_ratio(d, 10)
        print(f"  Poisson D={d}: C(5)={c5:.4f} (4/C={4/c5:.2f}x), C(10)={c10:.4f} (2/C={2/c10:.2f}x), E[d11..20]/E[d10]={2*c10-1:.4f}")
    for fac, val in ((5, 0.019), (10, 0.027), (15, 0.042)):
        print(f"  Fig.7 {fac:2d} min: emp={val/0.012:.3f}x vs {fac}^(1/4)={fac**0.25:.3f}x (linear={fac}x)")

    print("\n=== [4] CE3: 864 vs 862 nm, Eqs. (1)-(3) units & Fig. 5 control ===")
    taus = [0.19, 0.16, 0.13, 0.05]
    al_u, bl_u, aq_u, gq_u, bq_u = ols_angstrom([0.368, 0.412, 0.501, 0.864], taus)
    al_n, bl_n, aq_n, gq_n, bq_n = ols_angstrom([368.0, 412.0, 501.0, 864.0], taus)
    al_2, _, _, gq_2, _ = ols_angstrom([0.368, 0.412, 0.501, 0.862], taus)
    check(abs(al_u - al_n) < 1e-12 and abs(gq_u - gq_n) < 1e-12, "invariance")
    check(abs(aq_n - (aq_u + 2 * gq_u * math.log(1000))) < 1e-11, "gauge shift")
    print(f"  invariant: alpha_l={al_u:.6f}, gamma_q={gq_u:.6f}")
    print(f"  alpha_q: {aq_u:+.6f} (um) -> {aq_n:+.6f} (nm); 864->862 4D shift={math.hypot((al_2-al_u)/10,(gq_2-gq_u)/10):.5f}")
    v_m = (1000.0 / (1.01 ** 2)) * math.exp(-(2.0 * 0.13 + 2.0 * 0.15))
    tau_au = (math.log(1000.0 / (v_m * 1.01 ** 2)) - 2.0 * 0.15) / 2.0
    tau_km = (math.log(1000.0 / (v_m * (1.01 * 1.495978707e8) ** 2)) - 2.0 * 0.15) / 2.0
    print(f"  Eq.(1): R_AU->{tau_au:.6f}, R_km->{tau_km:.3f}")
    m1, c1 = F(4755, 10000), F(5045, 10000)
    p10 = F(4754, 100000)
    p01 = p10 + (c1 - m1)
    p11, p00 = m1 - p10, (1 - m1) - p01
    check(p00 + p01 + p10 + p11 == 1 and F(875, 1000) <= p00 + p11 <= F(885, 1000), "Fig 5 feasible")
    print(f"  Fig.5 witness: agree={float(p00+p11)*100:.2f}%, left=({float(p10/m1)*100:.2f}%,{float(p01/(1-m1))*100:.2f}%), right=({float(p10/(1-c1))*100:.2f}%,{float(p01/c1)*100:.2f}%)")
    print("ALL W6-T1 CHECKS PASSED.")


if __name__ == "__main__":
    main()
