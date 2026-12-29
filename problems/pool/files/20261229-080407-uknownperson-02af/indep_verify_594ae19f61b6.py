import csv
import io
import itertools
import math
import os
import pathlib
import random
import re
import time
import zipfile
import numpy as np


def hvg_deg_strict(x):
    """Exact O(N) HVG degrees for strict Eq. (1): all interior x_k < min(x_i, x_j)."""
    n = len(x)
    deg = [0] * n
    edges = 0
    st = []
    for i in range(n):
        xi = x[i]
        while st and x[st[-1]] < xi:
            p = st.pop()
            deg[p] += 1
            deg[i] += 1
            edges += 1
        if st:
            p = st[-1]
            deg[p] += 1
            deg[i] += 1
            edges += 1
            if x[p] == xi:
                st.pop()
        st.append(i)
    return deg, edges


def hvg_deg_nonstrict(x):
    """Exact O(N) HVG degrees for non-strict '<=': all interior x_k <= min(x_i, x_j)."""
    n = len(x)
    deg = [0] * n
    edges = 0
    st = []
    for i in range(n):
        xi = x[i]
        while st and x[st[-1]] < xi:
            p = st.pop()
            deg[p] += 1
            deg[i] += 1
            edges += 1
        # Link to every remaining element equal to xi (none of them block each other under <=),
        # plus the single nearest element strictly greater than xi (if any).
        k = len(st) - 1
        while k >= 0 and x[st[k]] == xi:
            p = st[k]
            deg[p] += 1
            deg[i] += 1
            edges += 1
            k -= 1
        if k >= 0:
            p = st[k]
            deg[p] += 1
            deg[i] += 1
            edges += 1
        st.append(i)
    return deg, edges


def hvg_brute(x, strict):
    n = len(x)
    deg = [0] * n
    edges = 0
    for i in range(n - 1):
        deg[i] += 1
        deg[i + 1] += 1
        edges += 1
        for j in range(i + 2, n):
            b = x[i] if x[i] < x[j] else x[j]
            if strict:
                ok = all(x[k] < b for k in range(i + 1, j))
            else:
                ok = all(x[k] <= b for k in range(i + 1, j))
            if ok:
                deg[i] += 1
                deg[j] += 1
                edges += 1
    return deg, edges


def ols_decay(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((a - mx) ** 2 for a in xs)
    sxy = sum((a - mx) * (b - my) for a, b in zip(xs, ys))
    slope = sxy / sxx
    icpt = my - slope * mx
    sse = sum((b - (icpt + slope * a)) ** 2 for a, b in zip(xs, ys))
    se = math.sqrt((sse / (n - 2)) / sxx)
    return -slope, se


def pe_metrics(probs):
    m = len(probs)
    pe = 1.0 / m
    sp = -sum(p * math.log2(p) for p in probs if p > 0.0)
    spe = math.log2(m)
    smid = -sum(0.5 * (p + pe) * math.log2(0.5 * (p + pe)) for p in probs)
    jdiv = smid - 0.5 * sp - 0.5 * spe
    den_log2 = -0.5 * (((m + 1) / m) * math.log2(m + 1) - 2.0 * math.log2(2 * m) + math.log2(m))
    den_ln = -0.5 * (((m + 1) / m) * math.log(m + 1) - 2.0 * math.log(2 * m) + math.log(m))
    h_pos = sp / spe
    q_same = jdiv / den_log2
    return h_pos, -h_pos, q_same, q_same * h_pos, jdiv / den_ln, (jdiv / den_ln) * h_pos


def fim_eq89(probs):
    fsum = sum((math.sqrt(probs[i + 1]) - math.sqrt(probs[i])) ** 2 for i in range(len(probs) - 1))
    is_bdelta = (
        (probs[0] == 1.0 and all(p == 0.0 for p in probs[1:]))
        or (probs[-1] == 1.0 and all(p == 0.0 for p in probs[:-1]))
    )
    return (1.0 if is_bdelta else 0.5) * fsum, 0.5 * fsum


def parse_xml_table1(xml_text):
    m = re.search(r'<table-wrap[^>]*id="Ch1\.T1"[\s\S]*?</table-wrap>', xml_text)
    if not m:
        m = re.search(r'<table-wrap[\s\S]*?</table-wrap>', xml_text)
    txt = re.sub(r"<[^>]+>", " ", m.group(0))
    txt = re.sub(r"\s+", " ", txt)
    # Match rows: e.g. fast1 0.433 0.008 fast1 0.477 0.005 ...
    rows = re.findall(r"(fast[123]|slow[123]|sheath[123]|MC[123])\s+(\d+\.\d+)\s+(\d+\.\d+)", txt)
    assert len(rows) == 48, f"Expected 48 XML Table 1 entries, got {len(rows)}"
    # First 24 alternate (B, Bx); next 24 alternate (By, Bz)
    out = {}
    for idx in range(0, 24, 2):
        nm, lam, sd = rows[idx]
        out[(nm, "B")] = (float(lam), float(sd))
        nm2, lam2, sd2 = rows[idx + 1]
        out[(nm2, "Bx")] = (float(lam2), float(sd2))
    for idx in range(24, 48, 2):
        nm, lam, sd = rows[idx]
        out[(nm, "By")] = (float(lam), float(sd))
        nm2, lam2, sd2 = rows[idx + 1]
        out[(nm2, "Bz")] = (float(lam2), float(sd2))
    return out


def ord_patterns(arr, r=20, drop_ties=True):
    d = 5
    perms = list(itertools.permutations(range(d)))
    pidx = {p: i for i, p in enumerate(perms)}
    n = len(arr)
    all_cnt = 0
    gap_cnt = 0
    tie_cnt = 0
    counts = [0] * 120
    for i in range(n - (d - 1) * r):
        all_cnt += 1
        tup = (arr[i], arr[i + r], arr[i + 2 * r], arr[i + 3 * r], arr[i + 4 * r])
        if any(abs(v) > 1e10 for v in tup):
            gap_cnt += 1
            continue
        if len(set(tup)) < d:
            tie_cnt += 1
            if drop_ties:
                continue
        s = sorted(tup)
        p = (s.index(tup[0]), s.index(tup[1]), s.index(tup[2]), s.index(tup[3]), s.index(tup[4]))
        counts[pidx[p]] += 1
    valid = sum(counts)
    probs = [c / valid for c in counts]
    return all_cnt, gap_cnt, tie_cnt, valid, counts, probs


def main():
    t0 = time.perf_counter()
    # 0. Unit-test O(N) HVG stack against O(N^2) brute force on tie-heavy cases
    rng = random.Random(42)
    tests = [[3, 1, 1, 1, 3], [1, 2, 3, 4, 5], [2, 2, 2, 2, 2]] + [
        [rng.randint(0, 4) for _ in range(18)] for _ in range(100)
    ]
    for arr in tests:
        assert hvg_deg_strict(arr) == hvg_brute(arr, True)
        assert hvg_deg_nonstrict(arr) == hvg_brute(arr, False)
    print("UNIT TEST: O(N) strict & non-strict HVG matched brute force on 103/103 tie-heavy arrays")

    cache = pathlib.Path(os.environ.get("NPG_CACHE", ""))
    if not cache.exists():
        raise SystemExit("Set NPG_CACHE to directory containing NPG_Paper_v2.zip and npg-32-309-2025.xml")

    xml_text = (cache / "npg-32-309-2025.xml").read_text(encoding="utf-8", errors="replace")
    t1_xml = parse_xml_table1(xml_text)

    csv_map = [
        ("fast1", "NPG_Paper/solarwind_data/fast/fast1/WI_H0_MFI_202381.csv"),
        ("fast2", "NPG_Paper/solarwind_data/fast/fast2/WI_H0_MFI_169281.csv"),
        ("fast3", "NPG_Paper/solarwind_data/fast/fast3/WI_H0_MFI_169836.csv"),
        ("slow1", "NPG_Paper/solarwind_data/slow/slow1/WI_H0_MFI_163551.csv"),
        ("slow2", "NPG_Paper/solarwind_data/slow/slow2/WI_H0_MFI_166070.csv"),
        ("slow3", "NPG_Paper/solarwind_data/slow/slow3/WI_H0_MFI_166897.csv"),
        ("sheath1", "NPG_Paper/solarwind_data/sheath/sheath1/WI_H0_MFI_171155.csv"),
        ("sheath2", "NPG_Paper/solarwind_data/sheath/sheath2/WI_H0_MFI_172112.csv"),
        ("sheath3", "NPG_Paper/solarwind_data/sheath/sheath3/WI_H0_MFI_185674.csv"),
        ("MC1", "NPG_Paper/solarwind_data/mc/mc1/WI_H0_MFI_69501.csv"),
        ("MC2", "NPG_Paper/solarwind_data/mc/mc2/WI_H0_MFI_67301.csv"),
        ("MC3", "NPG_Paper/solarwind_data/mc/mc3/WI_H0_MFI_65025.csv"),
    ]
    cols = [("B", 1), ("Bx", 2), ("By", 3), ("Bz", 4)]
    xs_bug = [4.0 + j * (10.0 / 9.0) for j in range(10)]
    xs_10 = [float(k) for k in range(4, 14)]

    lam_match = 0
    sd_match = 0
    max_ratio_err = 0.0
    total_spurious = 0
    k1_series = 0
    rep_rows = []
    raw_series_full = {}

    with zipfile.ZipFile(cache / "NPG_Paper_v2.zip") as zf:
        for name, path in csv_map:
            text = zf.read(path).decode("utf-8", errors="replace")
            lines = [l for l in text.splitlines() if l.strip() and not l.startswith("#")]
            rows = list(csv.reader(lines[1:]))  # skip header
            for cname, cidx in cols:
                vals_all = [float(r[cidx]) for r in rows]
                if name in ("MC1", "MC2", "MC3", "fast3") and cname == "B":
                    raw_series_full[(name, cname)] = vals_all
                vals_f64 = [v for v in vals_all if abs(v) <= 1e10]
                vals_f32 = np.asarray(vals_f64, dtype=np.float32).tolist()
                d_ns, e_ns = hvg_deg_nonstrict(vals_f32)
                d_st, e_st = hvg_deg_strict(vals_f64)
                sp = e_ns - e_st
                total_spurious += sp
                max_k_ns = max(d_ns)
                cnt_ns = [0] * (max_k_ns + 1)
                for d in d_ns:
                    cnt_ns[d] += 1
                max_k_st = max(d_st)
                cnt_st = [0] * (max_k_st + 1)
                for d in d_st:
                    cnt_st[d] += 1
                if cnt_st[1] > 0:
                    k1_series += 1
                assert all(cnt_ns[k] > 0 for k in range(4, 14))
                ys_ns = [math.log(cnt_ns[k]) for k in range(4, 14)]
                lb, sb = ols_decay(xs_bug, ys_ns)
                lt, st_ = ols_decay(xs_10, ys_ns)
                max_ratio_err = max(max_ratio_err, abs(lb / lt - 0.9), abs(sb / st_ - 0.9))
                pub_l, pub_s = t1_xml[(name, cname)]
                if round(lb, 3) == pub_l:
                    lam_match += 1
                if round(sb, 3) == pub_s:
                    sd_match += 1
                if cname == "B" and name in ("fast1", "fast3", "MC1", "MC2", "MC3"):
                    ys_st13 = [math.log(cnt_st[k]) for k in range(4, 14)]
                    ls13, ss13 = ols_decay(xs_10, ys_st13)
                    pts14 = [(float(k), math.log(cnt_st[k])) for k in range(4, 15) if cnt_st[k] > 0]
                    ls14, ss14 = ols_decay([p[0] for p in pts14], [p[1] for p in pts14])
                    rep_rows.append((name, pub_l, pub_s, lb, sb, lt, st_, ls13, ss13, ls14, ss14, sp, max_k_ns))

        # Defect 1 summary
        print("\n=== DEFECT 1: All 48/48 Table 1 entries from raw WIND MFI CSVs ===")
        print(f"  Table 1 lambda matches (3 dp): {lam_match}/48 | SD matches (3 dp): {sd_match}/48")
        print(f"  Max |ratio - 9/10|: {max_ratio_err:.2e}")
        print(f"  Total spurious edges (float32 <= vs float64 <): {total_spurious}")
        print(f"  Series with endpoint k=1 (strict): {k1_series}/48")
        all_pub_l = [v[0] for v in t1_xml.values()]
        print(f"  Published lambda range: [{min(all_pub_l):.3f}, {max(all_pub_l):.3f}] -> 10/9: [{min(all_pub_l)*10/9:.3f}, {max(all_pub_l)*10/9:.3f}]")
        lam_c = math.log(1.5)
        f1_pub = t1_xml[("fast1", "B")][0] - lam_c
        f1_true = t1_xml[("fast1", "B")][0] * 10.0 / 9.0 - lam_c
        print(f"  fast1 B excess above ln(3/2)={lam_c:.6f}: pub={f1_pub:.4f} -> 10/9={f1_true:.4f} ({f1_true/f1_pub:.2f}x)")
        for r in rep_rows:
            nm, pl, ps, lb, sb, lt, st_, ls13, ss13, ls14, ss14, sp, mk = r
            print(f"  {nm:5s} B: Table1={pl:.3f}±{ps:.3f} repro={lb:.3f}±{sb:.3f} 10/9={lt:.3f}±{st_:.3f} "
                  f"strict4-13={ls13:.3f}±{ss13:.3f} strict4-14={ls14:.3f}±{ss14:.3f} sp_edges={sp}")

        # Defect 2: Eqs. (4)-(7) & robustness criterion
        print("\n=== DEFECT 2: Eqs. (4)-(7) & robustness criterion ===")
        M = 120
        hu, hu5, _, _, _, _ = pe_metrics([1.0 / M] * M)
        _, _, qd_s, _, qd_m, _ = pe_metrics([1.0] + [0.0] * (M - 1))
        best = max(
            ((pe_metrics([1.0 / k] * k + [0.0] * (M - k)), k) for k in range(2, M)),
            key=lambda t: t[0][3],
        )
        (bh, _, _, bc_s, _, bc_m), bk = best
        print(f"  Uniform P_e: H_pos={hu:.6f}, Eq(5) H={hu5:.6f}")
        print(f"  Delta e_1: Q_J(same)={qd_s:.6f}, Q_J(mixed)={qd_m:.6f} (1/ln2={1/math.log(2):.6f})")
        print(f"  C_max peak (k={bk}, H={bh:.6f}): consistent={bc_s:.6f}, mixed(+H)={bc_m:.6f}, literal(-H)={-bc_m:.6f}")
        print(f"  Eq(6) sum (N=10,d=5)={(10-5)/(10-5+1):.6f}; printed radicand r=20: {120/14400-80:.4f}, r=300: {120/14400-1200:.4f}")
        print(f"  Parenthesized sqrt: r=20: {math.sqrt(120/(14400-80)):.6f}, r=300: {math.sqrt(120/(14400-1200)):.6f}")

        # Defect 3: FIM discontinuity & raw MC1 B r=300
        print("\n=== DEFECT 3: FIM discontinuity & raw MC1 B (r=300) ===")
        all_c, gap_c, tie_c, valid_c, cnts, probs = ord_patterns(raw_series_full[("MC1", "B")], r=300)
        nz = [(i + 1, c) for i, c in enumerate(cnts) if c > 0]
        h_m, _, _, c_m, _, _ = pe_metrics(probs)
        f_eq, f_half = fim_eq89(probs)
        p_int = [0.0] * 120
        p_int[59] = probs[119]
        p_int[95] = probs[95]
        f_int, _ = fim_eq89(p_int)
        f_del, f_del_h = fim_eq89([0.0] * 119 + [1.0])
        p_eps = [0.0] * 120
        p_eps[95] = 1e-12
        p_eps[119] = 1.0 - 1e-12
        f_eps, _ = fim_eq89(p_eps)
        print(f"  MC1 B r=300: all={all_c} gapped={gap_c} ({100*gap_c/all_c:.2f}%) ties={tie_c} valid={valid_c} nz={nz}")
        print(f"  MC1 B r=300: H={h_m:.6f} Cjs={c_m:.6f} FIM={f_eq:.6f} (exact 11632/23178={11632/23178:.6f}) | interior FIM={f_int:.6f}")
        print(f"  e_120 exact: Eq(8-9)={f_del:.6f}, F0=1/2={f_del_h:.6f} | eps=1e-12 at i=96: Eq(8-9)={f_eps:.12f}")

        # Defect 4: Text contradictions & archived fBm curves
        print("\n=== DEFECT 4: Text contradictions & archived fBm curves ===")
        for nm in ("fast3", "MC2", "MC3"):
            _, g20, t20, v20, _, p20 = ord_patterns(raw_series_full[(nm, "B")], r=20)
            _, g300, t300, v300, _, p300 = ord_patterns(raw_series_full[(nm, "B")], r=300)
            h20, _, _, c20, _, _ = pe_metrics(p20)
            h300, _, _, c300, _, _ = pe_metrics(p300)
            print(f"  {nm:5s} B: r=20 (H={h20:.5f}, Cjs={c20:.5f}, ties={t20}/{t20+v20}={100*t20/(t20+v20):.2f}%) -> "
                  f"r=300 (H={h300:.5f}, Cjs={c300:.5f})")
        for fn in ["fbm_curve100_shannonjensen20.txt", "fbm_curve100_shannonjensen300.txt",
                   "fbm_curve100_fishershannon_20.txt", "fbm_curve100_fishershannon_300.txt"]:
            lines = zf.read("NPG_Paper/Analysis/" + fn).decode("utf-8").strip().splitlines()
            print(f"  {fn}: H=0.5 -> {lines[8]} | H=0.9 -> {lines[-1]}")

    print(f"\nElapsed: {time.perf_counter() - t0:.2f} s")


if __name__ == "__main__":
    main()
