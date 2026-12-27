"""Consistency check of Table 3 in Lolli et al., ACP 26, 411-426 (2026), p. 421.

Standard library only. Run: python -I table3_check.py
Values below were transcribed by hand from the published PDF (Table 3, p. 421).
"""
import random
from math import erfc, sqrt

# name, printed p, decimals of p, Z, S
TABLE3 = [
    ("TOA20sr", "0.012", -2.44, -118),
    ("TOA30sr", "0.020", -2.31, -111),
    ("SFC20sr", "0.031", -2.15, -104),
    ("SFC30sr", "0.042", -2.05, -99),
    ("COD20sr", "0.22", -1.24, -60),
    ("COD30sr", "0.19", -1.31, -63),
    ("albedo", "0.035", -2.15, -104),
    ("CTT", "0.55", 0.61, 29),
    ("CBT", "0.35", -0.94, -45),
    ("CTH", "0.43", 0.80, 38),
    ("CBH", "0.39", 0.86, 41),
    ("SZA", "0.021", 2.26, 109),
    ("Counts", "0.048", 1.90, 92),
]

HZ = 0.005  # Z printed to two decimals


def p2(z):
    """Two-sided standard normal p value."""
    return erfc(abs(z) / sqrt(2.0))


def p_interval(ptxt):
    dec = len(ptxt.split(".")[1])
    h = 0.5 * 10 ** (-dec)
    v = float(ptxt)
    return v - h, v + h


def z_for_p(p):
    lo, hi = 0.0, 10.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if p2(mid) > p:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def check_rows(rows, label):
    print(f"--- {label} ---")
    print(f"{'row':8s} {'Z':>6s} {'p(Z)':>8s} {'p range from Z+-0.005':>22s} "
          f"{'printed p range':>18s} {'|Z| needed':>11s} verdict")
    bad = []
    for name, ptxt, z, s in rows:
        a = abs(z)
        lo_p, hi_p = p2(a + HZ), p2(a - HZ)
        plo, phi = p_interval(ptxt)
        ok = not (hi_p < plo or lo_p > phi)
        zneed = (z_for_p(phi), z_for_p(plo))
        print(f"{name:8s} {z:6.2f} {p2(z):8.5f} [{lo_p:.5f},{hi_p:.5f}]   "
              f"[{plo:.5f},{phi:.5f}]  {zneed[0]:.3f}-{zneed[1]:.3f} "
              f"{'compatible' if ok else 'INCOMPATIBLE'}")
        if not ok:
            bad.append(name)
    print("incompatible rows:", bad)
    return bad


def sigma_intervals(rows):
    print("--- implied sigma of S: (|S|-1)/|Z| with continuity correction, |S|/|Z| without ---")
    cc, nc = [], []
    for name, ptxt, z, s in rows:
        a = abs(z)
        c = ((abs(s) - 1) / (a + HZ), (abs(s) - 1) / (a - HZ))
        n = (abs(s) / (a + HZ), abs(s) / (a - HZ))
        cc.append((name, c))
        nc.append((name, n))
        print(f"{name:8s} cc [{c[0]:7.3f},{c[1]:7.3f}]  no-cc [{n[0]:7.3f},{n[1]:7.3f}]")
    for lab, iv in (("with cc", cc), ("without cc", nc)):
        lo = max(x[1][0] for x in iv)
        hi = min(x[1][1] for x in iv)
        argl = max(iv, key=lambda x: x[1][0])[0]
        argh = min(iv, key=lambda x: x[1][1])[0]
        print(f"common intersection {lab}: [{lo:.3f},{hi:.3f}] "
              f"({'non-empty' if lo <= hi else 'EMPTY'}; binding rows {argl} low, {argh} high)")
    return cc, nc


def var_mk(n):
    return n * (n - 1) * (2 * n + 5) / 18.0


def designs():
    print("--- theoretical sd of S (no ties) for candidate designs ---")
    out = {}
    out["seasonal 12 months, 212 values (8x18 + 4x17)"] = sqrt(8 * var_mk(18) + 4 * var_mk(17))
    out["seasonal 12 months, 240 values (12x20)"] = sqrt(12 * var_mk(20))
    out["plain MK, n=212"] = sqrt(var_mk(212))
    out["plain MK, n=240"] = sqrt(var_mk(240))
    out["plain MK, n=20 (annual)"] = sqrt(var_mk(20))
    out["seasonal 4 seasons, 4x17"] = sqrt(4 * var_mk(17))
    out["seasonal 4 seasons, 4x18"] = sqrt(4 * var_mk(18))
    for k, v in out.items():
        print(f"{k:48s} sd = {v:9.3f}")
    # which plain-MK n and which equal-n 12-month design give sd near 47-48.5
    for n in range(20, 31):
        print(f"plain MK n={n:2d}: sd={sqrt(var_mk(n)):7.3f}   "
              f"12-month equal n={n - 14:2d}: sd={sqrt(12 * var_mk(n - 14)):7.3f}")
    return out


def smk(x, months):
    """Seasonal Mann-Kendall (Hirsch et al. 1982), no ties, continuity corrected."""
    S, V = 0, 0.0
    for m in sorted(set(months)):
        v = [xi for xi, mi in zip(x, months) if mi == m]
        n = len(v)
        for i in range(n):
            for j in range(i + 1, n):
                d = v[j] - v[i]
                S += (d > 0) - (d < 0)
        V += var_mk(n)
    sd = sqrt(V)
    z = (S - 1) / sd if S > 0 else ((S + 1) / sd if S < 0 else 0.0)
    return S, z, p2(z), sd


def positive_control():
    print("--- positive control: own seasonal MK on synthetic 212-month series ---")
    rng = random.Random(20261227)
    months = [i % 12 for i in range(240)]
    keep = sorted(rng.sample(range(240), 212))
    mo = [months[i] for i in keep]
    counts = [mo.count(m) for m in range(12)]
    print("values per calendar month:", counts)
    sd_theory = sqrt(sum(var_mk(c) for c in counts))
    for trend in (0.0, 0.002, 0.004):
        x = [trend * i + rng.gauss(0, 1) for i in keep]
        S, z, p, sd = smk(x, mo)
        assert abs(sd - sd_theory) < 1e-9
        assert abs(p - erfc(abs(z) / sqrt(2))) < 1e-15
        print(f"trend {trend}: S={S}, sd={sd:.3f} (theory {sd_theory:.3f}), Z={z:.3f}, p={p:.4f}")
    # Monte Carlo: null SD of S equals theory
    sims = []
    for _ in range(3000):
        x = [rng.gauss(0, 1) for _ in keep]
        sims.append(smk(x, mo)[0])
    m = sum(sims) / len(sims)
    sdm = sqrt(sum((s - m) ** 2 for s in sims) / (len(sims) - 1))
    print(f"null Monte Carlo (3000 runs): mean S={m:.2f}, sd S={sdm:.2f}, theory sd={sd_theory:.2f}")


def negative_controls():
    print("--- negative controls (error injection) ---")
    base = [r for r in TABLE3 if r[0] == "COD30sr"][0]
    inj = [
        ("COD30sr p one-sided", f"{p2(base[2]) / 2:.3f}", base[2], base[3]),
        ("COD30sr Z+0.05", base[1], base[2] - 0.05, base[3]),
        ("Counts Z->1.98", "0.048", 1.98, 92),   # should become compatible
    ]
    return check_rows(inj, "injected rows")


if __name__ == "__main__":
    bad = check_rows(TABLE3, "Table 3, two-sided normal")
    print("--- same printed Z and S, different printed p ---")
    seen = {}
    for name, ptxt, z, s in TABLE3:
        seen.setdefault((z, s), []).append((name, ptxt))
    for k, v in seen.items():
        if len(v) > 1:
            print(k, v)
    order_z = [r[0] for r in sorted(TABLE3, key=lambda r: -abs(r[2]))]
    order_p = [r[0] for r in sorted(TABLE3, key=lambda r: (float(r[1]), r[0]))]
    print("rank by |Z| desc:", order_z)
    print("rank by p asc   :", order_p)
    a = abs(1.90)
    print(f"Counts: one-sided p = {p2(a) / 2:.5f}; two-sided p range "
          f"[{p2(a + HZ):.6f},{p2(a - HZ):.6f}]; truncation upper Z=1.91 -> {p2(1.91):.6f}")
    print("--- Var(S) scale factor needed to turn printed Z into printed p: (|Z|/|Z_needed|)^2 ---")
    print("    (>1: variance must grow, as an autocorrelation correction with phi>0 would do; <1: must shrink)")
    for name, ptxt, z, s in TABLE3:
        plo, phi = p_interval(ptxt)
        f_lo = (abs(z) / z_for_p(plo)) ** 2
        f_hi = (abs(z) / z_for_p(phi)) ** 2
        print(f"{name:8s} factor in [{f_lo:.4f},{f_hi:.4f}] (central Z only)")
    sigma_intervals(TABLE3)
    designs()
    positive_control()
    nb = negative_controls()
    assert nb == ["COD30sr p one-sided", "COD30sr Z+0.05"], nb
    print("negative controls behaved as expected")
