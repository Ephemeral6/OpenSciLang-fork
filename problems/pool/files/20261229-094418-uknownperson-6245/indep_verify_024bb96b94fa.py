"""Independent verification of legacy-024bb96b94fa (Zhou et al. 2019, ISPRS Annals IV-2/W5, 601-606).

Pure Python standard library; single-threaded; no author code executed.
Uses exact Fractions to verify Table 3 Eq. (5), quadrature uncertainties,
regional means and gaps, independent-error SEs, Fig. 5 correlations & OLS slope,
and epoch-matching contract controls.
"""
from fractions import Fraction
import math

def pearson(xs, ys):
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    sxx = sum((x - mx) ** 2 for x in xs)
    syy = sum((y - my) ** 2 for y in ys)
    return sxy / math.sqrt(sxx * syy), sxy / sxx

def ranks(vals):
    order = sorted(vals)
    return [order.index(v) + 1 for v in vals]

def absolute_contract(u: int, r: int, u0: int, u1: int, r0: int, r1: int) -> int:
    if not (u0 == r0 and u1 == r1 and u0 < u1 and -100000 <= u <= 100000 and -100000 <= r <= 100000):
        raise ValueError("epoch mismatch or out of domain")
    return u + r

def main():
    # Table 3 (mm/yr): U, dU, R, dR, A, dA, S, dS
    raw = {
        "BXCS": ("-1.28", "1.33", "3.3", "1.7", "2.02", "2.16", "3.52", "2.04"),
        "BLHT": ("-0.14", "0.95", "4.0", "1.4", "3.86", "1.69", "3.90", "1.87"),
        "BBYQ": ("-1.78", "1.53", "0.0", "2.5", "-1.78", "2.93", "3.19", "2.28"),
        "BHLD": ("0.15", "1.14", "3.6", "2.1", "3.75", "2.39", "3.16", "2.32"),
        "BQHD": ("1.01", "1.83", "2.3", "1.4", "3.31", "2.30", "3.18", "2.14"),
        "BTGU": ("-11.47", "1.33", "5.3", "2.4", "-6.17", "2.73", "3.04", "2.66"),
        "BLKO": ("-0.70", "1.79", "5.7", "1.6", "5.00", "2.40", "3.66", "2.25"),
        "BZFD": ("0.08", "1.14", "3.5", "1.5", "3.58", "1.88", "3.88", "1.94"),
        "BCST": ("-0.52", "1.15", "4.3", "1.6", "3.78", "1.97", "3.89", "1.76"),
    }
    T = {k: tuple(Fraction(s) for s in v) for k, v in raw.items()}

    print("=== [1] Row-by-row Eq. (5) & quadrature error checks ===")
    for k, (U, dU, R, dR, A, dA, S, dS) in T.items():
        assert A == U + R, f"A!=U+R at {k}"
        quad = math.hypot(float(dU), float(dR))
        diff = quad - float(dA)
        flag = " <-- diff > 0.01" if abs(diff) > 0.01 else ""
        print(f"{k}: U+R={float(A):+6.2f} (exact), hypot(dU,dR)={quad:.4f} vs printed {float(dA):.2f} (diff={diff:+.4f}){flag}")

    print("\n=== [2] 7-station mean (excl BTGU, BBYQ) & regional means ===")
    seven = [k for k in T if k not in ("BTGU", "BBYQ")]
    for idx, label in [(0, "U"), (2, "R"), (4, "A"), (6, "S")]:
        m = sum(T[k][idx] for k in seven) / len(seven)
        print(f"7-station mean {label} = {m} = {float(m):.4f} mm/yr")

    NW = ["BHLD", "BQHD"]
    EDGE = ["BLKO", "BZFD", "BLHT", "BCST", "BXCS"]
    for idx, label in [(0, "U (GNSS)"), (2, "R (TG)"), (4, "A (U+R)"), (6, "S (Alt)")]:
        mnw = sum(T[k][idx] for k in NW) / len(NW)
        med = sum(T[k][idx] for k in EDGE) / len(EDGE)
        gap = med - mnw
        print(f"{label:8s}: NW={float(mnw):+.4f}, EDGE={float(med):+.4f}, EDGE-NW={gap} ({float(gap):+.4f})")
    sr_nw = sum(T[k][6] - T[k][2] for k in NW) / len(NW)
    sr_ed = sum(T[k][6] - T[k][2] for k in EDGE) / len(EDGE)
    print(f"S-R     : NW={float(sr_nw):+.4f}, EDGE={float(sr_ed):+.4f}, EDGE-NW={sr_ed-sr_nw} ({float(sr_ed-sr_nw):+.4f})")

    print("\n=== [3] Independent-error SE of regional gaps ===")
    def reg_se(err_idx, stations):
        return math.hypot(*(float(T[k][err_idx]) for k in stations)) / len(stations)
    for err_idx, label in [(3, "R"), (5, "A"), (7, "S")]:
        se_nw = reg_se(err_idx, NW)
        se_ed = reg_se(err_idx, EDGE)
        se_gap = math.hypot(se_nw, se_ed)
        print(f"{label}: SE_NW={se_nw:.4f}, SE_EDGE={se_ed:.4f}, SE_gap={se_gap:.4f} mm/yr")

    print("\n=== [4] Fig. 5: |U| vs |A-S| correlations & OLS slope ===")
    x_all = [abs(float(T[k][0])) for k in T]
    y_all = [abs(float(T[k][4] - T[k][6])) for k in T]
    assert all((T[k][4] - T[k][6]) == (T[k][0] - (T[k][6] - T[k][2])) for k in T)
    r9, slope9 = pearson(x_all, y_all)
    rho_sp, _ = pearson(ranks(x_all), ranks(y_all))
    keys8 = [k for k in T if k != "BTGU"]
    r8, slope8 = pearson([abs(float(T[k][0])) for k in keys8], [abs(float(T[k][4] - T[k][6])) for k in keys8])
    print(f"9-station Pearson r = {r9:.6f}, OLS slope = {slope9:.6f}")
    print(f"9-station Spearman rho = {rho_sp:.6f}")
    print(f"8-station (excl BTGU) Pearson r = {r8:.6f}, OLS slope = {slope8:.6f}")

    print("\n=== [5] Epoch-matching contract controls ===")
    assert absolute_contract(88, 230, 1993, 2012, 1993, 2012) == 318
    try:
        absolute_contract(101, 230, 2013, 2017, 1993, 2012)
        raise AssertionError("Should reject mismatched epochs")
    except ValueError:
        print("Matched epoch (BQHD S-R + R = 318): PASS; mismatched epoch (2013-2017 vs 1993-2012): REJECTED (PASS)")

if __name__ == "__main__":
    main()
