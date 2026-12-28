"""Independent exact-arithmetic verifier for paper-check record 20261228-115012-gavinnull-a306.

Uses Python standard library only (decimal, fractions, itertools, math, random).
All input values below were extracted directly from primary sources on 2026-12-28:
- ma15031002 Table 1: https://www.mdpi.com/1996-1944/15/3/1002
- Buildings 13:1117 Table 5: https://www.mdpi.com/2075-5309/13/5/1117
- Appl. Sci. 15:11347 Table 5: https://www.mdpi.com/2076-3417/15/21/11347
- Sensors 22:3425 supplementary PDF (Tables S4, S6): https://www.mdpi.com/article/10.3390/s22093425/s1
Does not read or invoke any code or CSV attachment from the original record.
"""

from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from itertools import combinations
import math
import random


def ulp(s: str) -> Fraction:
    s = s.strip()
    return Fraction(1, 10 ** len(s.split(".", 1)[1])) if "." in s else Fraction(1, 1)


def dp_of(s: str) -> int:
    s = s.strip()
    return len(s.split(".", 1)[1]) if "." in s else 0


def parse_frac(s: str) -> Fraction:
    return Fraction(Decimal(s.strip()))


def rhu(val: Fraction, dp: int) -> str:
    scale = 10 ** dp
    scaled = val * scale
    if scaled >= 0:
        r = (2 * scaled.numerator + scaled.denominator) // (2 * scaled.denominator)
    else:
        r = -((2 * (-scaled.numerator) + scaled.denominator) // (2 * scaled.denominator))
    if dp == 0:
        return str(r)
    sign = "-" if r < 0 else ""
    r = abs(r)
    return f"{sign}{r // scale}.{r % scale:0{dp}d}"


def check_mean(vals_s: list[str], rep_s: str) -> dict:
    n = len(vals_s)
    los = [parse_frac(v) - ulp(v) / 2 for v in vals_s]
    his = [parse_frac(v) + ulp(v) / 2 for v in vals_s]
    exact_mean = sum(parse_frac(v) for v in vals_s) / n
    lo_m = sum(los) / n
    hi_m = sum(his) / n
    rep = parse_frac(rep_s)
    r_lo = rep - ulp(rep_s) / 2
    r_hi = rep + ulp(rep_s) / 2
    ok_ulp = not (hi_m < r_lo or lo_m > r_hi)
    t_step = ulp(rep_s)
    if rep >= 0:
        ok_trunc = not (hi_m < rep or lo_m >= rep + t_step)
    else:
        ok_trunc = not (hi_m <= rep - t_step or lo_m > rep)
    exact_rhu = rhu(exact_mean, dp_of(rep_s))
    return {
        "exact_mean": float(exact_mean),
        "exact_rhu": exact_rhu,
        "lo": float(lo_m),
        "hi": float(hi_m),
        "ok_ulp": ok_ulp,
        "ok_trunc": ok_trunc,
        "ok_strict": exact_rhu == rep_s.strip(),
    }


def min_sum_sq_dev(los: list[float], his: list[float]) -> float:
    a, b = min(los), max(his)
    for _ in range(100):
        mid = (a + b) / 2.0
        g = sum(min(max(mid, lo), hi) - mid for lo, hi in zip(los, his))
        if g > 0:
            a = mid
        else:
            b = mid
    mu = (a + b) / 2.0
    xs = [min(max(mu, lo), hi) for lo, hi in zip(los, his)]
    m = sum(xs) / len(xs)
    return sum((x - m) ** 2 for x in xs)


def max_sum_sq_dev(los: list[float], his: list[float]) -> float:
    n = len(los)
    best = 0.0
    for bits in range(1 << n):
        xs = [his[i] if (bits >> i) & 1 else los[i] for i in range(n)]
        m = sum(xs) / n
        val = sum((x - m) ** 2 for x in xs)
        if val > best:
            best = val
    return best


def check_sd(vals_s: list[str], rep_s: str) -> dict:
    n = len(vals_s)
    xs = [float(parse_frac(v)) for v in vals_s]
    m = sum(xs) / n
    ss_exact = sum((x - m) ** 2 for x in xs)
    sd_s = math.sqrt(ss_exact / (n - 1))
    sd_p = math.sqrt(ss_exact / n)
    los = [float(parse_frac(v) - ulp(v) / 2) for v in vals_s]
    his = [float(parse_frac(v) + ulp(v) / 2) for v in vals_s]
    ss_min = min_sum_sq_dev(los, his)
    ss_max = max_sum_sq_dev(los, his)
    rep = float(parse_frac(rep_s))
    du = float(ulp(rep_s)) / 2.0
    r_lo, r_hi = rep - du, rep + du
    s_lo, s_hi = math.sqrt(ss_min / (n - 1)), math.sqrt(ss_max / (n - 1))
    p_lo, p_hi = math.sqrt(ss_min / n), math.sqrt(ss_max / n)
    ok_s = not (s_hi < r_lo - 1e-12 or s_lo > r_hi + 1e-12)
    ok_p = not (p_hi < r_lo - 1e-12 or p_lo > r_hi + 1e-12)
    if ok_s and ok_p:
        verdict = "undetermined (both sample & pop)"
    elif ok_s:
        verdict = "match (sample n-1)"
    elif ok_p:
        verdict = "match (pop n)"
    else:
        verdict = "mismatch"
    dp = dp_of(rep_s)
    return {
        "exact_sd_s": sd_s,
        "exact_sd_p": sd_p,
        "exact_rhu_s": str(Decimal(str(sd_s)).quantize(Decimal(10) ** (-dp), rounding=ROUND_HALF_UP)),
        "exact_rhu_p": str(Decimal(str(sd_p)).quantize(Decimal(10) ** (-dp), rounding=ROUND_HALF_UP)),
        "s_range": (s_lo, s_hi),
        "p_range": (p_lo, p_hi),
        "verdict": verdict,
    }


def main():
    print("=== 1. CONTROL: ma15031002 Table 1 ===")
    ma_data = [
        ("thickness_mm", ["11.05", "11.06", "11.04", "11.06", "10.06"], "11.05"),
        ("width_mm", ["16.43", "16.27", "16.35", "16.39", "16.37"], "16.32"),
        ("failure_load_N", ["1309.12", "1919.30", "968.43", "1209.40", "1136.79"], "1228.79"),
    ]
    for name, vals, rep in ma_data:
        res = check_mean(vals, rep)
        print(f"  {name}: rep={rep} exact={res['exact_mean']:.6f} ok_ulp={res['ok_ulp']}")

    print("\n=== 2. SYNTHETIC CONTROLS ===")
    rng = random.Random(20261228)
    syn = [f"{rng.randint(1000, 9999) / 100:.2f}" for _ in range(5)]
    syn_fs = [float(x) for x in syn]
    syn_m = sum(syn_fs) / 5
    syn_sd_s = math.sqrt(sum((x - syn_m) ** 2 for x in syn_fs) / 4)
    syn_sd_p = math.sqrt(sum((x - syn_m) ** 2 for x in syn_fs) / 5)
    print(f"  syn={syn}")
    print(f"  mean match: {check_mean(syn, f'{syn_m:.2f}')['ok_ulp']}")
    print(f"  mean +0.05 error: {check_mean(syn, f'{syn_m + 0.05:.2f}')['ok_ulp']}")
    print(f"  sample sd: {check_sd(syn, f'{syn_sd_s:.2f}')['verdict']}")
    print(f"  pop sd: {check_sd(syn, f'{syn_sd_p:.2f}')['verdict']}")
    print(f"  12x(10/11) sd=0.5: {check_sd(['10'] * 6 + ['11'] * 6, '0.5')['verdict']}")

    print("\n=== 3. BUILDINGS 13:1117 TABLE 5 ===")
    b_rows = [
        ("trad_S1", ["162.8", "161.8", "162.6", "161.4", "162.4", "162.6", "162.9"], "162.4", "0.55"),
        ("trad_S2", ["92.1", "93.2", "93.5", "92.2", "92.8", "92.5", "92.9"], "92.7", "0.51"),
        ("prop_S1", ["161.8", "161.2", "161.4", "161.8", "162.6", "162.4", "163.4"], "162.1", "0.76"),
        ("diff_S1", ["0.61", "0.37", "0.74", "0.25", "0.12", "0.12", "0.31"], "0.36", None),
        ("prop_S2", ["92.3", "93.1", "91.9", "91.8", "92.1", "91.7", "91.7"], "92.1", "0.50"),
        ("diff_S2", ["0.22", "0.11", "1.71", "0.43", "0.75", "0.86", "1.29"], "0.88", None),
    ]
    b_map = {k: v for k, v, _, _ in b_rows}
    b_counts = {"match": 0, "mismatch": 0, "undetermined": 0}
    for label, vals, rep_m, rep_sd in b_rows:
        rm = check_mean(vals, rep_m)
        st = "match" if rm["ok_ulp"] else "mismatch"
        b_counts[st] += 1
        print(f"  {label} mean: rep={rep_m} exact={rm['exact_mean']:.6f} [{rm['lo']:.6f},{rm['hi']:.6f}] -> {st}")
        if rep_sd is not None:
            rs = check_sd(vals, rep_sd)
            if rs["verdict"].startswith("match"):
                b_counts["match"] += 1
            elif rs["verdict"].startswith("undetermined"):
                b_counts["undetermined"] += 1
            else:
                b_counts["mismatch"] += 1
            print(
                f"  {label} sd:   rep={rep_sd} exact_s={rs['exact_sd_s']:.6f}({rs['exact_rhu_s']}) "
                f"exact_p={rs['exact_sd_p']:.6f}({rs['exact_rhu_p']}) "
                f"s_box=[{rs['s_range'][0]:.4f},{rs['s_range'][1]:.4f}] "
                f"p_box=[{rs['p_range'][0]:.4f},{rs['p_range'][1]:.4f}] -> {rs['verdict']}"
            )
    diff_ok = 0
    for s in ["S1", "S2"]:
        for i in range(7):
            t0 = parse_frac(b_map[f"trad_{s}"][i])
            p0 = parse_frac(b_map[f"prop_{s}"][i])
            if rhu(abs(t0 - p0) / t0 * 100, 2) == b_map[f"diff_{s}"][i]:
                diff_ok += 1
    print(f"  Buildings counts={b_counts}, row-derived diff exact match={diff_ok}/14")
    t2 = [float(x) for x in b_map["trad_S2"]]
    p2 = [float(x) for x in b_map["prop_S2"]]
    d2 = [float(x) for x in b_map["diff_S2"]]
    rel_of_means = abs(sum(t2) / 7 - sum(p2) / 7) / (sum(t2) / 7) * 100
    signed_mean = sum((t - p) / t * 100 for t, p in zip(t2, p2)) / 7
    print(f"  diff_S2 alt: rel_of_means={rel_of_means:.4f}%, signed_mean={signed_mean:.4f}%, median={sorted(d2)[3]:.2f}, sum/6={sum(d2)/6:.4f}")
    subsets = []
    for k in range(1, 7):
        for idxs in combinations(range(7), k):
            if check_mean([b_map["diff_S2"][i] for i in idxs], "0.88")["ok_ulp"]:
                subsets.append((k, [i + 1 for i in idxs], sum(d2[i] for i in idxs) / k))
    print(f"  diff_S2 ULP-matching subsets: total={len(subsets)}, k>=5={[x for x in subsets if x[0] >= 5]}")

    print("\n=== 4. APPL. SCI. 15:11347 TABLE 5 ===")
    qnames = ["Pcr", "dcr", "Py", "dy", "Pu", "du", "Pr", "dr", "K1", "K2", "K3"]
    app_groups = [
        ("RS", [
            ("RS-1", ["29.9", "0.7", "98.7", "3.9", "131.7", "12.0", "-", "-", "41.5", "21.8", "4.1"]),
            ("RS-2", ["31.7", "0.8", "101.0", "4.3", "134.2", "15.7", "-", "-", "42.0", "19.3", "2.9"]),
            ("RS-3", ["34.7", "0.9", "100.5", "4.0", "131.8", "10.9", "-", "-", "40.1", "20.9", "4.5"]),
        ], ["30.8", "0.7", "99.9", "4.1", "132.9", "13.8", "-", "-", "41.8", "20.6", "3.5"]),
        ("S-1", [
            ("S-1-1", ["35.9", "0.8", "115.1", "3.8", "143.1", "13.4", "122.2", "5.0", "44.0", "26.1", "6.0"]),
            ("S-1-2", ["35.5", "0.8", "118.6", "3.9", "143.8", "9.0", "143.8", "9.0", "44.1", "26.8", "4.9"]),
            ("S-1-3", ["40.4", "0.9", "120.6", "3.9", "139.0", "23.4", "136.5", "7.1", "43.0", "27.4", "5.0"]),
        ], ["35.7", "0.8", "116.8", "3.9", "141.9", "11.2", "133.0", "7.0", "44.1", "26.5", "5.5"]),
        ("S-2", [
            ("S-2-1", ["39.2", "0.8", "126.6", "3.9", "141.2", "25.0", "135.0", "6.1", "46.8", "28.1", "4.0"]),
            ("S-2-2", ["40.4", "0.9", "127.9", "3.8", "154.7", "8.5", "154.7", "8.5", "45.8", "29.8", "5.7"]),
            ("S-2-3", ["37.9", "0.9", "127.5", "4.1", "155.6", "8.4", "155.6", "8.4", "44.6", "27.7", "6.5"]),
        ], ["39.2", "0.9", "127.7", "3.9", "155.2", "8.5", "155.2", "8.5", "45.2", "28.8", "6.1"]),
        ("S-3", [
            ("S-3-1", ["39.6", "0.8", "135.0", "3.9", "157.6", "6.5", "157.6", "6.5", "48.7", "31.1", "8.6"]),
            ("S-3-2", ["39.8", "0.9", "139.1", "4.2", "173.8", "10.1", "171.6", "8.6", "45.2", "30.3", "7.3"]),
            ("S-3-3", ["40.1", "0.9", "134.8", "3.9", "161.9", "7.6", "161.9", "7.6", "46.3", "31.4", "7.3"]),
        ], ["40.0", "0.9", "136.9", "4.0", "167.8", "8.8", "166.7", "8.1", "45.8", "30.8", "7.3"]),
    ]
    a_match = a_mismatch = 0
    trunc_only = []
    printed_avgs, mean3_avgs = {}, {}
    for gname, specs, avg_row in app_groups:
        g_m = g_t = 0
        printed_avgs[gname], mean3_avgs[gname] = {}, {}
        sub_ulp = {p: 0 for p in combinations(range(3), 2)}
        sub_str = {p: 0 for p in combinations(range(3), 2)}
        for qi, qn in enumerate(qnames):
            rep = avg_row[qi]
            if rep == "-":
                continue
            vals = [sp[1][qi] for sp in specs]
            res = check_mean(vals, rep)
            g_t += 1
            printed_avgs[gname][qn] = float(rep)
            mean3_avgs[gname][qn] = res["exact_mean"]
            if res["ok_ulp"]:
                a_match += 1
                g_m += 1
            else:
                a_mismatch += 1
                if res["ok_trunc"]:
                    trunc_only.append((gname, qn, vals, rep, round(res["exact_mean"], 4)))
            for p in combinations(range(3), 2):
                sr = check_mean([vals[p[0]], vals[p[1]]], rep)
                if sr["ok_ulp"]:
                    sub_ulp[p] += 1
                if sr["ok_strict"]:
                    sub_str[p] += 1
        best_p = max(sub_ulp, key=lambda p: (sub_ulp[p], sub_str[p]))
        print(f"  {gname}: all3={g_m}/{g_t}; best pair={[specs[best_p[0]][0], specs[best_p[1]][0]]} ULP={sub_ulp[best_p]}/{g_t}, strict={sub_str[best_p]}/{g_t}")
    print(f"  Appl. Sci. total: match={a_match}, mismatch={a_mismatch}, total={a_match + a_mismatch}")
    print(f"  Truncation-compatible mismatches: {trunc_only}")
    for qn in ["Pcr", "Py", "Pu"]:
        pi = [round((printed_avgs[g][qn] - printed_avgs["RS"][qn]) / printed_avgs["RS"][qn] * 100, 1) for g in ["S-1", "S-2", "S-3"]]
        mi = [round((mean3_avgs[g][qn] - mean3_avgs["RS"][qn]) / mean3_avgs["RS"][qn] * 100, 1) for g in ["S-1", "S-2", "S-3"]]
        print(f"  {qn} % vs RS: printed_avg={pi}%, mean3={mi}%")

    print("\n=== 5. SENSORS 22:3425 SUPPLEMENTARY PDF (TABLES S4, S6) ===")
    s4 = [
        ("0.262", "0.102", "0.104", "0.056"),
        ("0.259", "0.099", "0.103", "0.057"),
        ("0.262", "0.102", "0.105", "0.055"),
        ("0.264", "0.103", "0.105", "0.056"),
    ]
    s4_ok = sum(1 for r in s4 if parse_frac(r[0]) - parse_frac(r[1]) - parse_frac(r[2]) == parse_frac(r[3]))
    s4_res = check_mean([r[3] for r in s4], "0.056")
    print(f"  S4: row_diff={s4_ok}/4, mean={s4_res['exact_mean']:.6f} vs 0.056 ok_ulp={s4_res['ok_ulp']}")

    s6 = [
        ("0.7195", "0.252", "1.003", "0.0315"),
        ("0.7195", "0.244", "0.994", "0.0305"),
        ("0.7195", "0.246", "0.998", "0.0325"),
        ("0.7195", "0.249", "0.995", "0.0265"),
        ("0.7195", "0.249", "1.000", "0.0315"),
        ("0.72", "0.244", "0.998", "0.034"),
        ("0.72", "0.245", "0.994", "0.029"),
        ("0.72", "0.248", "0.997", "0.029"),
        ("0.72", "0.244", "0.991", "0.027"),
    ]
    s6_ok = sum(1 for r in s6 if parse_frac(r[2]) - parse_frac(r[0]) - parse_frac(r[1]) == parse_frac(r[3]))
    s6_res = check_mean([r[3] for r in s6], "0.0302")
    print(f"  S6: row_diff={s6_ok}/9, mean={s6_res['exact_mean']:.6f} vs 0.0302 ok_ulp={s6_res['ok_ulp']}")


if __name__ == "__main__":
    main()
