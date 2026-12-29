"""Independent primary-data verification for legacy-f757617442c7 (Lecci et al. 2026).
Reads freshly downloaded PSMSL .rlrdata files and NOAA STAR CSV from DATA_DIR (default: '.').
Does NOT import or execute any code from the original record's attachment.
"""
import os, math, datetime
import numpy as np
from scipy import stats

BASE = os.environ.get("DATA_DIR", ".")

STATIONS = [
    ("Port Sudan", 1690), ("Mina Sulman", 1494), ("Mormugao", 1249),
    ("Masira", 1887), ("Paradip", 1161), ("Sabang", 2195),
    ("Xisha", 1745), ("Nansha", 1730), ("Kanmen", 934),
    ("Lusi", 979), ("Dalian", 723),
]

def load_psmsl(path):
    rows = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            parts = [p.strip() for p in line.strip().split(";")]
            if len(parts) < 4:
                continue
            t, val, flag = float(parts[0]), float(parts[1]), parts[3]
            if val <= -99990:
                continue
            rows.append((t, val, flag))
    return rows

def ols_full(x, y, step=None):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    n = len(x)
    res = stats.linregress(x, y)
    slope, se, intercept = res.slope, res.stderr, res.intercept
    t_stat = abs(slope) / se
    p_ols = 2.0 * stats.t.sf(t_stat, n - 2)
    resid = y - (intercept + slope * x)
    sse = float(np.sum(resid ** 2))
    r1_idx = float(np.sum(resid[:-1] * resid[1:]) / sse) if sse > 0 else 0.0
    r1_idx_p = float(np.corrcoef(resid[:-1], resid[1:])[0, 1]) if n > 2 else 0.0
    r1_con = 0.0
    if step is not None:
        u, v = [], []
        for i in range(n - 1):
            if abs((x[i + 1] - x[i]) - step) < 1e-3:
                u.append(resid[i]); v.append(resid[i + 1])
        if len(u) >= 2:
            ua, va = np.array(u), np.array(v)
            r1_con = float(np.sum(ua * va) / np.sqrt(np.sum(ua ** 2) * np.sum(va ** 2)))
    def santer(r1):
        neff = n * (1 - r1) / (1 + r1) if r1 > 0 else float(n)
        if neff <= 2:
            return neff, float("inf"), 1.0
        se_eff = se * math.sqrt((n - 2) / (neff - 2))
        return neff, se_eff, 2.0 * stats.t.sf(abs(slope) / se_eff, neff - 2)
    return {"n": n, "slope": slope, "se": se, "t": t_stat, "p": p_ols,
            "r1_idx": r1_idx, "r1_idx_p": r1_idx_p, "r1_con": r1_con,
            "s_idx": santer(r1_idx), "s_idx_p": santer(r1_idx_p), "s_con": santer(r1_con)}

def main():
    periods = [(1993, 2022), (1993, 2002), (2003, 2012), (2013, 2022)]
    print("=== PSMSL ANNUAL RLR CHECK ===")
    has_2023 = []
    for name, sid in STATIONS:
        rows = load_psmsl(os.path.join(BASE, f"ann_{sid}.rlrdata"))
        by_yr = {int(round(t)): v for t, v, _ in rows}
        if 2023 in by_yr:
            has_2023.append(name)
        for y0, y1 in periods:
            ny = y1 - y0 + 1
            pts = [(y, by_yr[y]) for y in range(y0, y1 + 1) if y in by_yr]
            if len(pts) / ny >= 0.70:
                r = ols_full([p[0] for p in pts], [p[1] for p in pts], step=1.0)
                print(f"{name:11s} {y0}-{y1} n={r['n']:2d}/{ny}: {r['slope']:6.2f}+/-{r['se']:4.2f} p={r['p']:.4f} "
                      f"| idx_SEe={r['s_idx'][1]:.3f} con_SEe={r['s_con'][1]:.3f}")
    print("Stations with 2023 annual data:", len(has_2023), has_2023)

    print("\n=== NOAA STAR GMSL ===")
    with open(os.path.join(BASE, "noaa_gmsl.csv"), "r", encoding="utf-8") as f:
        lines = [l.strip() for l in f if l.strip() and not l.startswith("#")]
    by_yr = {}
    for l in lines[1:]:
        parts = l.split(",")
        vals = [float(p) for p in parts[1:] if p.strip() != ""]
        if not vals:
            continue
        yr = int(math.floor(float(parts[0])))
        if 1993 <= yr <= 2023:
            by_yr.setdefault(yr, []).append(vals[-1])
    ann_noaa = [(y, float(np.mean(by_yr[y]))) for y in sorted(by_yr)]
    for y0, y1 in [(1993, 2023), (1993, 2003), (2003, 2013), (2013, 2023)]:
        sub = [(y, v) for y, v in ann_noaa if y0 <= y <= y1]
        r = ols_full([p[0] for p in sub], [p[1] for p in sub], step=1.0)
        print(f"NOAA {y0}-{y1}: noGIA={r['slope']:.3f}+/-{r['se']:.3f}, +0.3GIA={r['slope']+0.3:.3f}")

    print("\n=== UPDATE DATE GAP TO 2026-04-09 ===")
    access = datetime.date(2026, 4, 9)
    for name, dstr in [
        ("Mormugao (1249)", "2025-03-03"), ("Xisha (1745)", "2025-03-27"),
        ("Nansha (1730)", "2025-03-27"), ("Kanmen (934)", "2025-03-27"),
        ("Dalian (723)", "2025-03-27"), ("Paradip (1161)", "2026-02-02"),
        ("Sabang (2195)", "2026-07-21"),
    ]:
        diff = (access - datetime.date.fromisoformat(dstr)).days
        print(f"  {name:16s}: {dstr} -> {diff:+d} days (~{diff/30.44:+.1f} months)")

if __name__ == "__main__":
    main()
