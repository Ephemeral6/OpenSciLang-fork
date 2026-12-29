#!/usr/bin/env python3
"""Independently verify Grinsted & Christensen (2021, Ocean Sci. 17, 181-186)
expert-elicitation TSLS sensitivity and balance temperature against Bamber et al.
(2019, PNAS 116, 11195-11200, Table 2).

Pure Python standard library (fractions only for exact interval bounds).
Does NOT execute any author-supplied code.
"""

from fractions import Fraction as F


def dt_interval(diff_m: F, target: F, half_ulp: F = F(1, 200)) -> tuple[F, F]:
    """Exact interval of dT > 0 such that target - half_ulp <= diff_m / dT <= target + half_ulp."""
    lo = diff_m / (target + half_ulp)
    hi = diff_m / (target - half_ulp)
    return lo, hi


def intersect(intervals: list[tuple[F, F]]) -> tuple[F, F] | None:
    lo = max(a for a, _ in intervals)
    hi = min(b for _, b in intervals)
    return (lo, hi) if lo <= hi else None


def fmt(iv: tuple[F, F]) -> str:
    return f"{float(iv[0]):.4f}-{float(iv[1]):.4f}"


def main() -> int:
    # Bamber et al. (2019) Table 2, 2100 CE global-mean SLR (cm above 2000 CE) -> m/century
    L = {"p17": F(49, 100), "p50": F(69, 100), "p83": F(98, 100)}
    H = {"p17": F(79, 100), "p50": F(111, 100), "p83": F(174, 100)}
    D = {k: H[k] - L[k] for k in ("p17", "p50", "p83")}
    print("Bamber 2019 Table 2 diffs H-L (m/century):", {k: float(v) for k, v in D.items()})

    # 1. Table 1: 0.47 [0.33, 0.85]
    t1 = {"p17": F(33, 100), "p50": F(47, 100), "p83": F(85, 100)}
    t1_ivs = {k: dt_interval(D[k], t1[k]) for k in ("p50", "p17", "p83")}
    t1_common = intersect(list(t1_ivs.values()))
    print("Table 1 dT intervals:", {k: fmt(v) for k, v in t1_ivs.items()}, "| common:", fmt(t1_common) if t1_common else "NONE")

    # 2. Section 5: 0.42 (+0.31 / -0.09) -> [0.33, 0.73]
    s5 = {"p17": F(33, 100), "p50": F(42, 100), "p83": F(73, 100)}
    s5_ivs = {k: dt_interval(D[k], s5[k]) for k in ("p50", "p17", "p83")}
    s5_common = intersect(list(s5_ivs.values()))
    print("Sect. 5 dT intervals:", {k: fmt(v) for k, v in s5_ivs.items()}, "| common:", fmt(s5_common) if s5_common else "NONE")

    # 3. Section 5 centre & deviations: 0.42, -0.09, +0.31
    s5_dev = {
        "centre": dt_interval(D["p50"], F(42, 100)),
        "minus": dt_interval(D["p50"] - D["p17"], F(9, 100)),
        "plus": dt_interval(D["p83"] - D["p50"], F(31, 100)),
    }
    s5_dev_common = intersect(list(s5_dev.values()))
    print("Sect. 5 centre/dev dT intervals:", {k: fmt(v) for k, v in s5_dev.items()}, "| common:", fmt(s5_dev_common) if s5_dev_common else "NONE")

    # 4. At dT = 1 K
    print("At dT=1 K:", {k: float(D[k]) for k in ("p17", "p50", "p83")})

    # 5. Table 1 differences vs Section 5
    print("Table 1 - Sect. 5:", {k: round(float(t1[k] - s5[k]), 2) for k in ("p50", "p17", "p83")})

    # 6. Joint slope + balance temperature check: T0 = T_L - L / slope = T_L - L * dT / D
    # Target balance temps: p50=-0.37, p17=-0.36, p83=-0.05 (half_ulp=0.005)
    bt = {"p17": F(-36, 100), "p50": F(-37, 100), "p83": F(-5, 100)}
    half = F(1, 200)
    # Test grid over dT in t1_common (step 0.0001) to find valid (dT, T_L)
    valid_dts = []
    lo_dt = t1_common[0]
    hi_dt = t1_common[1]
    tl_first = tl_last = None
    step = F(1, 10000)
    dt = F(int(lo_dt / step) + 1, 10000)
    while dt <= hi_dt:
        tl_ivs = [(bt[k] - half + L[k] * dt / D[k], bt[k] + half + L[k] * dt / D[k]) for k in ("p17", "p50", "p83")]
        tl_common = intersect(tl_ivs)
        if tl_common is not None:
            valid_dts.append(dt)
            if tl_first is None:
                tl_first = tl_common
            tl_last = tl_common
        dt += step
    print(f"Joint slope+balance dT range (step 0.0001): {float(valid_dts[0]):.4f}-{float(valid_dts[-1]):.4f} (n={len(valid_dts)})")
    print(f"  T_L range at first dT: {float(tl_first[0]):.3f}-{float(tl_first[1]):.3f}")
    print(f"  T_L range at last  dT: {float(tl_last[0]):.3f}-{float(tl_last[1]):.3f}")

    # Sample checks at dT=0.897 with T_L=1.104 and T_L=1.110
    dt_ex = F(897, 1000)
    for tl_ex in (F(1104, 1000), F(1110, 1000)):
        print(f"Sample dT={float(dt_ex):.3f}, T_L={float(tl_ex):.3f}:")
        for k in ("p17", "p50", "p83"):
            slope = D[k] / dt_ex
            bal = tl_ex - L[k] / slope
            print(f"  {k}: slope={float(slope):.4f}, balance={float(bal):.4f}")

    # 7. Peer comparisons on same page
    print("AR5: 0.27 +0.03/-0.01 -> [0.26, 0.30]")
    print("SROCC: 0.39 +0.04/-0.03 -> [0.36, 0.43]")
    print("Observations: 0.40 +- 0.05 -> [0.35, 0.45]")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
