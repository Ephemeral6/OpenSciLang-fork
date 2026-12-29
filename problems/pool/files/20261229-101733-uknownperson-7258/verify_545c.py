"""Independent verification of Koikkalainen et al. (2025) HVG Table 1, permutation complexity, and BM bias.

Requires: numpy, and the extracted Zenodo 15688614 directory passed as argv[1]
(containing solarwind_data/ and Analysis/fbm_curve100_shannonjensen*.txt).
Optional argv[2]: path to npg-32-309-2025.xml to cross-check all 48 Table 1 values.
"""

import csv
import itertools
import math
import pathlib
import re
import sys
import urllib.request
from typing import Dict, List, Tuple
import numpy as np


SERIES_FILES = [
    ("fast1", "fast/fast1/WI_H0_MFI_202381.csv"),
    ("fast2", "fast/fast2/WI_H0_MFI_169281.csv"),
    ("fast3", "fast/fast3/WI_H0_MFI_169836.csv"),
    ("slow1", "slow/slow1/WI_H0_MFI_163551.csv"),
    ("slow2", "slow/slow2/WI_H0_MFI_166070.csv"),
    ("slow3", "slow/slow3/WI_H0_MFI_166897.csv"),
    ("sheath1", "sheath/sheath1/WI_H0_MFI_171155.csv"),
    ("sheath2", "sheath/sheath2/WI_H0_MFI_172112.csv"),
    ("sheath3", "sheath/sheath3/WI_H0_MFI_185674.csv"),
    ("MC1", "mc/mc1/WI_H0_MFI_69501.csv"),
    ("MC2", "mc/mc2/WI_H0_MFI_67301.csv"),
    ("MC3", "mc/mc3/WI_H0_MFI_65025.csv"),
]

VAR_COLS = {
    "B": "B__nT_(3sec)",
    "Bx": "BX_(GSE)_(@_x-component_)_nT_(3sec)",
    "By": "BY_(GSE)_(@_y-component_)_nT_(3sec)",
    "Bz": "BZ_(GSE)_(@_z-component_)_nT_(3sec)",
}


def hvg_degrees_strict(x: np.ndarray) -> np.ndarray:
    """Exact O(N) strict HVG degree distribution: visible iff max(x[i+1:j]) < min(x[i], x[j])."""
    n = len(x)
    deg = np.zeros(n, dtype=np.int64)
    st: List[int] = []
    for j in range(n):
        xj = x[j]
        while st and x[st[-1]] < xj:
            i = st.pop()
            deg[i] += 1
            deg[j] += 1
        if st:
            i = st[-1]
            deg[i] += 1
            deg[j] += 1
            if x[i] == xj:
                st.pop()
        st.append(j)
    return deg


def hvg_degrees_nonstrict(x: np.ndarray) -> np.ndarray:
    """Exact non-strict HVG degree distribution: visible iff max(x[i+1:j]) <= min(x[i], x[j])."""
    n = len(x)
    deg = np.zeros(n, dtype=np.int64)
    st: List[int] = []
    for j in range(n):
        xj = x[j]
        # Walk down stack while elements are <= xj (plus first element > xj)
        k = len(st) - 1
        while k >= 0:
            i = st[k]
            deg[i] += 1
            deg[j] += 1
            if x[i] > xj:
                break
            k -= 1
        # Pop strictly smaller elements; keep equal elements because they stay visible to future >= xj
        while st and x[st[-1]] < xj:
            st.pop()
        st.append(j)
    return deg


def hvg_degrees_brute(x: np.ndarray, strict: bool) -> np.ndarray:
    n = len(x)
    deg = np.zeros(n, dtype=np.int64)
    for i in range(n - 1):
        deg[i] += 1
        deg[i + 1] += 1
        mx = x[i + 1]
        xi = x[i]
        for j in range(i + 2, n):
            xj = x[j]
            m = xi if xi < xj else xj
            if (mx < m) if strict else (mx <= m):
                deg[i] += 1
                deg[j] += 1
            if xj > mx:
                mx = xj
    return deg


def verify_hvg_algorithms() -> None:
    rng = np.random.default_rng(42)
    tie_cases = 0
    for _ in range(300):
        n = int(rng.integers(2, 35))
        if rng.random() < 0.5:
            x = rng.integers(0, 6, size=n).astype(np.float64)
        else:
            x = rng.normal(size=n)
        if len(np.unique(x)) < n:
            tie_cases += 1
        assert np.array_equal(hvg_degrees_strict(x), hvg_degrees_brute(x, strict=True))
        assert np.array_equal(hvg_degrees_nonstrict(x), hvg_degrees_brute(x, strict=False))
    # Positive control: 200k i.i.d. uniform -> theoretical lambda = ln(3/2)
    u = rng.random(200000)
    deg = hvg_degrees_strict(u)
    freq = np.bincount(deg)
    k = np.arange(4, 14, dtype=float)
    y = np.log(freq[4:14].astype(float))
    lam, sd = ols_neg_slope(k, y)
    print(f"HVG stack vs brute: 300/300 PASS ({tie_cases} with ties)")
    print(f"Positive control (200k uniform, k=4..13): lambda={lam:.4f} +/- {sd:.4f} vs ln(3/2)={math.log(1.5):.4f}")


def ols_neg_slope(x: np.ndarray, y: np.ndarray) -> Tuple[float, float]:
    """Return (-slope, standard error of slope) for OLS line y = a + b*x."""
    n = len(x)
    xm = x.mean()
    ym = y.mean()
    dx = x - xm
    sxx = float(np.sum(dx * dx))
    slope = float(np.sum(dx * (y - ym)) / sxx)
    intercept = float(ym - slope * xm)
    resid = y - (intercept + slope * x)
    s2 = float(np.sum(resid * resid) / (n - 2))
    se_slope = math.sqrt(s2 / sxx)
    return -slope, se_slope


def load_wind_series(csv_path: pathlib.Path, col_name: str, filter_missing: bool = True) -> np.ndarray:
    vals: List[float] = []
    with csv_path.open("r", encoding="utf-8") as f:
        header = None
        col_idx = -1
        for line in f:
            if line.startswith("#"):
                continue
            if header is None:
                header = [h.strip() for h in line.strip().split(",")]
                col_idx = header.index(col_name)
                continue
            parts = line.strip().split(",")
            if len(parts) <= col_idx:
                continue
            v = float(parts[col_idx])
            if filter_missing and abs(v) > 1e10:
                continue
            vals.append(v)
    return np.array(vals, dtype=np.float64)


def parse_table1_from_xml(xml_text: str) -> Dict[Tuple[str, str], Tuple[float, float]]:
    """Extract all 48 (series, var) -> (lambda, SD) from NPG JATS XML Table 1."""
    def clean(s: str) -> str:
        return " ".join(re.sub(r"<[^>]+>", " ", s).split())

    out: Dict[Tuple[str, str], Tuple[float, float]] = {}
    for m in re.finditer(r"<table-wrap[^>]*>.*?</table-wrap>", xml_text, re.S):
        blk = m.group(0)
        if "0.617" not in blk:
            continue
        rows = re.findall(r"<(?:oasis:row|tr)\b[^>]*>.*?</(?:oasis:row|tr)>", blk, re.S)
        left_var = right_var = None
        for r in rows:
            cells = [clean(c) for c in re.findall(r"<(?:oasis:entry|td|th)\b[^>]*>.*?</(?:oasis:entry|td|th)>", r, re.S)]
            if not cells:
                continue
            if "sw type" in cells[0]:
                def _ext_var(txt: str):
                    t = re.sub(r"\s+", "", txt)
                    mv = re.search(r"swtype,(Bx|By|Bz|B)", t)
                    return mv.group(1) if mv else None
                left_var = _ext_var(cells[0])
                right_var = None
                for c in cells[1:]:
                    rv = _ext_var(c)
                    if rv:
                        right_var = rv
                        break
                continue
            if len(cells) >= 3 and left_var and re.fullmatch(r"(?:fast|slow|sheath)[123]|MC[123]", cells[0]):
                out[(cells[0], left_var)] = (float(cells[1]), float(cells[2]))
            if len(cells) >= 6 and right_var and re.fullmatch(r"(?:fast|slow|sheath)[123]|MC[123]", cells[3]):
                out[(cells[3], right_var)] = (float(cells[4]), float(cells[5]))
    return out


# Permutation entropy helpers (d = 5)
PERMS = list(itertools.permutations([1, 2, 3, 4, 5]))
PERM_TO_IDX = {p: i for i, p in enumerate(PERMS)}
D_FACT = 120


def perm_metrics(x: np.ndarray, r: int, exclude_thresh: float = 1e30) -> Dict:
    """Compute d=5 permutation entropy (log2), C_js (log2), and FIM (Eq. 8-9)."""
    n_win = len(x) - 4 * r
    # Build window matrix (n_win, 5)
    idx = np.arange(n_win)[:, None] + r * np.arange(5)[None, :]
    w = x[idx]
    missing_mask = np.any(np.abs(w) > exclude_thresh, axis=1)
    n_missing = int(np.sum(missing_mask))
    valid = w[~missing_mask]
    # Detect ties
    vs = np.sort(valid, axis=1)
    tie_mask = np.any(np.diff(vs, axis=1) == 0, axis=1)
    n_ties = int(np.sum(tie_mask))
    notie = valid[~tie_mask]
    # Exact rank vector (1..5) matching lexicographic permutation order
    order = np.argsort(notie, axis=1)
    ranks = np.empty_like(order)
    rows = np.arange(len(notie))[:, None]
    ranks[rows, order] = np.arange(1, 6)[None, :]
    # Encode rank vector in base 6 for fast bincount
    powers = np.array([6**4, 6**3, 6**2, 6, 1], dtype=np.int64)
    codes = ranks @ powers
    counts_raw: Dict[int, int] = {}
    uniq, cnts = np.unique(codes, return_counts=True)
    for c, k in zip(uniq, cnts):
        counts_raw[int(c)] = int(k)
    dist = np.zeros(D_FACT, dtype=np.float64)
    for i, p in enumerate(PERMS):
        code = int(np.array(p, dtype=np.int64) @ powers)
        dist[i] = counts_raw.get(code, 0)
    total = float(np.sum(dist))
    probs = dist / total
    nz = probs[probs > 0]
    s_p = float(-np.sum(nz * np.log2(nz)))
    h = s_p / math.log2(D_FACT)
    # Jensen-Shannon complexity (log2 consistent)
    pe = 1.0 / D_FACT
    pm = 0.5 * (probs + pe)
    s_pm = float(-np.sum(pm * np.log2(pm)))
    js = s_pm - 0.5 * s_p - 0.5 * math.log2(D_FACT)
    c_max_denom = -0.5 * (((D_FACT + 1) / D_FACT) * math.log2(D_FACT + 1) - 2.0 * math.log2(2 * D_FACT) + math.log2(D_FACT))
    c_js = (js / c_max_denom) * h
    # FIM Eq. (8)-(9)
    f0 = 1.0 if (probs[0] == 1.0 or probs[-1] == 1.0) else 0.5
    fim = float(f0 * np.sum((np.sqrt(probs[1:]) - np.sqrt(probs[:-1])) ** 2))
    # Top patterns
    top_idx = np.argsort(dist)[::-1][:5]
    top = [(int(ti) + 1, PERMS[int(ti)], int(dist[int(ti)])) for ti in top_idx if dist[int(ti)] > 0]
    return {
        "n_win": n_win,
        "n_missing": n_missing,
        "pct_missing": 100.0 * n_missing / n_win,
        "n_ties": n_ties,
        "pct_ties_of_total": 100.0 * n_ties / n_win,
        "n_valid_notie": int(total),
        "H": h,
        "C_js": c_js,
        "FIM": fim,
        "top": top,
    }


def cjs_peak_check() -> None:
    """Compare peak C_js for log2-consistent vs mixed log2/ln Eq. (7)."""
    d = D_FACT
    c_max_denom = -0.5 * (((d + 1) / d) * math.log2(d + 1) - 2.0 * math.log2(2 * d) + math.log2(d))
    best_c = 0.0
    best_m = 0
    for m in range(1, d + 1):
        p = np.zeros(d, dtype=float)
        p[:m] = 1.0 / m
        sp = math.log2(m)
        h = sp / math.log2(d)
        pm = 0.5 * (p + 1.0 / d)
        spm = float(-np.sum(pm * np.log2(pm)))
        js = spm - 0.5 * sp - 0.5 * math.log2(d)
        c = (js / c_max_denom) * h
        if c > best_c:
            best_c = c
            best_m = m
    print(f"C_max peak (log2 consistent): {best_c:.6f} at m={best_m} equiprobable states")
    print(f"C_max peak (mixed log2/ln):   {best_c / math.log(2):.6f} (= peak / ln 2)")


def bm_bias_check(analysis_dir: pathlib.Path) -> None:
    """100 Brownian motion paths of 14,301 points (Hurst = 0.5), r = 1, 20, 300."""
    rng = np.random.default_rng(20261229)
    n_paths = 100
    steps = 14300
    print("\n=== Brownian motion (H=0.5) finite-sample bias (100 paths, 14301 pts) ===")
    results: Dict[int, Tuple[List[float], List[float]]] = {1: ([], []), 20: ([], []), 300: ([], [])}
    for _ in range(n_paths):
        path = np.concatenate(([0.0], np.cumsum(rng.standard_normal(steps))))
        for r in (1, 20, 300):
            m = perm_metrics(path, r)
            results[r][0].append(m["H"])
            results[r][1].append(m["C_js"])
    for r in (1, 20, 300):
        hs = np.array(results[r][0])
        cs = np.array(results[r][1])
        print(
            f"r={r:3d}: H={hs.mean():.4f} (sd={hs.std(ddof=1):.4f}, se={hs.std(ddof=1)/math.sqrt(n_paths):.4f}), "
            f"C_js={cs.mean():.4f} (se={cs.std(ddof=1)/math.sqrt(n_paths):.4f})"
        )
    # Compare with archived fbm_curve100_shannonjensen{20,300}.txt at H=0.5
    for r in (20, 300):
        fp = analysis_dir / f"fbm_curve100_shannonjensen{r}.txt"
        if fp.exists():
            for line in fp.read_text(encoding="utf-8").splitlines():
                if line.startswith("0.5,"):
                    _, hs, cs = line.split(",")
                    print(f"Archived fBm H=0.5 r={r:3d}: H={float(hs):.4f}, C_js={float(cs):.4f}")


def main() -> None:
    if len(sys.argv) < 2:
        print("Usage: python verify_545c.py <extracted_NPG_Paper_dir> [xml_path]")
        sys.exit(1)
    root = pathlib.Path(sys.argv[1])
    sw_dir = root / "solarwind_data"
    an_dir = root / "Analysis"

    print("=== 1. HVG algorithm validation ===")
    verify_hvg_algorithms()

    # Load Table 1 from XML (local path or live fetch)
    table1: Dict[Tuple[str, str], Tuple[float, float]] = {}
    if len(sys.argv) >= 3 and pathlib.Path(sys.argv[2]).exists():
        xml_text = pathlib.Path(sys.argv[2]).read_text(encoding="utf-8")
        table1 = parse_table1_from_xml(xml_text)
    print(f"\nParsed Table 1 entries from XML: {len(table1)}/48")

    print("\n=== 2. Table 1 HVG lambda (48 series) ===")
    match_lam = 0
    match_sd = 0
    ratios_ab: List[float] = []
    ratios_d_t1: List[float] = []
    total_extra_f32 = 0
    total_extra_f64 = 0
    x_a = np.linspace(4.0, 14.0, 10)
    x_b = np.arange(4, 14, dtype=float)
    x_d = np.arange(4, 15, dtype=float)
    lam_a_all: List[float] = []
    lam_b_all: List[float] = []

    for name, rel in SERIES_FILES:
        csv_p = sw_dir / rel
        for var in ("B", "Bx", "By", "Bz"):
            arr64 = load_wind_series(csv_p, VAR_COLS[var], filter_missing=True)
            arr32 = arr64.astype(np.float32)

            deg_ns32 = hvg_degrees_nonstrict(arr32)
            deg_s32 = hvg_degrees_strict(arr32)
            deg_ns64 = hvg_degrees_nonstrict(arr64)
            deg_s64 = hvg_degrees_strict(arr64)
            total_extra_f32 += int((np.sum(deg_ns32) - np.sum(deg_s32)) // 2)
            total_extra_f64 += int((np.sum(deg_ns64) - np.sum(deg_s64)) // 2)

            f_ns32 = np.bincount(deg_ns32)
            f_s64 = np.bincount(deg_s64)
            y_a = np.log(f_ns32[4:14].astype(float))
            y_c = np.log(f_s64[4:14].astype(float))
            f_d = f_s64[4:15].astype(float)
            mask_d = f_d > 0
            x_d_eff = x_d[mask_d]
            y_d = np.log(f_d[mask_d])

            la, sda = ols_neg_slope(x_a, y_a)
            lb, sdb = ols_neg_slope(x_b, y_a)
            lc, sdc = ols_neg_slope(x_b, y_c)
            ld, sdd = ols_neg_slope(x_d_eff, y_d)
            lam_a_all.append(la)
            lam_b_all.append(lb)
            ratios_ab.append(la / lb)

            t1 = table1.get((name, var))
            if t1 is not None:
                if abs(round(la, 3) - t1[0]) < 1e-9:
                    match_lam += 1
                if abs(round(sda, 3) - t1[1]) < 1e-9:
                    match_sd += 1
                ratios_d_t1.append(ld / t1[0])
            if name in ("fast1", "fast3", "MC1", "MC2", "MC3") and var == "B":
                t1_s = f"{t1[0]:.3f}+/-{t1[1]:.3f}" if t1 else "N/A"
                print(
                    f"  {name:7s} {var:2s}: T1={t1_s:13s} | A={la:.4f}+/-{sda:.4f} | "
                    f"B={lb:.4f}+/-{sdb:.4f} | C={lc:.4f}+/-{sdc:.4f} | D={ld:.4f}+/-{sdd:.4f}"
                )

    print(f"Table 1 exact rounded match (3 dec): lambda={match_lam}/48, SD={match_sd}/48")
    print(f"A/B ratio min={min(ratios_ab):.12f}, max={max(ratios_ab):.12f}")
    print(f"A range: [{min(lam_a_all):.3f}, {max(lam_a_all):.3f}]; B range: [{min(lam_b_all):.3f}, {max(lam_b_all):.3f}]")
    if ratios_d_t1:
        print(f"D/Table1 ratio: min={min(ratios_d_t1):.4f}, max={max(ratios_d_t1):.4f}, median={float(np.median(ratios_d_t1)):.4f}")
    print(f"Extra edges (<= minus <): float32={total_extra_f32}, float64={total_extra_f64}")

    print("\n=== 3. C_max peak check ===")
    cjs_peak_check()

    print("\n=== 4. Permutation entropy / complexity / FIM (12 B series) ===")
    for name, rel in SERIES_FILES:
        arr = load_wind_series(sw_dir / rel, VAR_COLS["B"], filter_missing=False)
        m20 = perm_metrics(arr, 20)
        m300 = perm_metrics(arr, 300)
        if name in ("MC1", "MC2", "MC3", "fast3", "slow2", "sheath1"):
            print(
                f"  {name:7s} r= 20: H={m20['H']:.5f}, C={m20['C_js']:.5f}, FIM={m20['FIM']:.5f}, "
                f"miss={m20['n_missing']}/{m20['n_win']} ({m20['pct_missing']:.2f}%), ties={m20['pct_ties_of_total']:.2f}%"
            )
            print(
                f"  {name:7s} r=300: H={m300['H']:.5f}, C={m300['C_js']:.5f}, FIM={m300['FIM']:.5f}, "
                f"miss={m300['n_missing']}/{m300['n_win']} ({m300['pct_missing']:.2f}%), ties={m300['pct_ties_of_total']:.2f}%"
            )
            if name == "MC1":
                print(f"    MC1 r=300 top patterns: {m300['top']}")
        else:
            dH = m300["H"] - m20["H"]
            dC = m300["C_js"] - m20["C_js"]
            print(f"  {name:7s}: dH={dH:+.5f}, dC={dC:+.5f}")

    bm_bias_check(an_dir)


if __name__ == "__main__":
    main()
