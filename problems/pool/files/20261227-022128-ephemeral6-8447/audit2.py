"""Independent checks of Moustaka et al. (2026, ACP 26, 18027-18066) audit claims.

Usage: python audit2.py ZENODO_DIR ONI_TXT            (real data)
       python audit2.py --controls ZENODO_DIR ONI_TXT  (controls + error injection)
ZENODO_DIR = unpacked Data_Zenodo folder of doi:10.5281/zenodo.18783933.
ONI_TXT    = https://www.cpc.ncep.noaa.gov/data/indices/oni.ascii.txt
Standard library only.
"""
import sys, os, csv, math
from fractions import Fraction


# ---------- formulas ----------
def mean(x):
    return sum(x) / len(x)


def pearson(O, M):
    o, m = mean(O), mean(M)
    num = sum((a - o) * (b - m) for a, b in zip(O, M))
    return num / math.sqrt(sum((a - o) ** 2 for a in O) * sum((b - m) ** 2 for b in M))


def pearson_eq3_printed(O, M):
    """R = - sum(dO dM) / ( sqrt(sum dO^2) * sum dM^2 )   (as printed)"""
    o, m = mean(O), mean(M)
    num = sum((a - o) * (b - m) for a, b in zip(O, M))
    return -num / (math.sqrt(sum((a - o) ** 2 for a in O)) * sum((b - m) ** 2 for b in M))


def ioa_willmott(O, M):
    o = mean(O)
    return 1 - sum((a - b) ** 2 for a, b in zip(O, M)) / sum((abs(a - o) + abs(b - o)) ** 2 for a, b in zip(O, M))


def ioa_eq9_printed(O, M):
    o, m = mean(O), mean(M)
    return 1 - sum((a - b) ** 2 for a, b in zip(O, M)) / sum((abs(a - o) + abs(b - m)) ** 2 for a, b in zip(O, M))


def mk_S(x):
    n = len(x)
    return sum((x[j] > x[i]) - (x[j] < x[i]) for i in range(n - 1) for j in range(i + 1, n))


def ties(x):
    c = {}
    for v in x:
        c[v] = c.get(v, 0) + 1
    return [t for t in c.values() if t > 1]


def var_kendall(x):      # Kendall 1975 / pyMannKendall: t(t-1)(2t+5)
    n = len(x)
    return Fraction(n * (n - 1) * (2 * n + 5) - sum(t * (t - 1) * (2 * t + 5) for t in ties(x)), 18)


def var_eq13_printed(x):  # printed: t(t-1)(t+5)
    n = len(x)
    return Fraction(n * (n - 1) * (2 * n + 5) - sum(t * (t - 1) * (t + 5) for t in ties(x)), 18)


def mk_p(S, var):
    if S > 0:
        z = (S - 1) / math.sqrt(var)
    elif S < 0:
        z = (S + 1) / math.sqrt(var)
    else:
        z = 0.0
    return math.erfc(abs(z) / math.sqrt(2))   # two-sided


# ---------- data ----------
def scan_collocated(path):
    """Single pass; returns row count, station order, per-station sums for R/RMSE, and O/M lists for 3 sites."""
    keep = {"Arica", "Mauna_Loa", "Mexico_City"}
    lists = {k: ([], []) for k in keep}
    order, count = [], {}
    acc = {}   # station -> [n, sO, sM, sOO, sMM, sOM, sSE]
    nrows = 0
    with open(path, newline="", encoding="utf-8") as f:
        r = csv.reader(f)
        head = next(r)
        iS, iM, iO = head.index("AERONET_Site"), head.index("aod550_mean"), head.index("AOD_550nm")
        for row in r:
            nrows += 1
            s = row[iS]
            if s not in count:
                order.append(s)
                count[s] = 0
                acc[s] = [0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
            count[s] += 1
            m, o = float(row[iM]), float(row[iO])
            a = acc[s]
            a[0] += 1; a[1] += o; a[2] += m; a[3] += o * o; a[4] += m * m; a[5] += o * m; a[6] += (m - o) ** 2
            if s in keep:
                lists[s][0].append(o); lists[s][1].append(m)
    return dict(nrows=nrows, head=head, order=order, count=count, acc=acc, lists=lists)


def pooled(acc, exclude=()):
    n = sO = sM = sOO = sMM = sOM = sSE = 0.0
    for s, a in acc.items():
        if s in exclude:
            continue
        n += a[0]; sO += a[1]; sM += a[2]; sOO += a[3]; sMM += a[4]; sOM += a[5]; sSE += a[6]
    cov = sOM - sO * sM / n
    R = cov / math.sqrt((sOO - sO ** 2 / n) * (sMM - sM ** 2 / n))
    return dict(n=int(n), R=R, RMSE=math.sqrt(sSE / n), RMB=(sM / n) / (sO / n))


def read_trends(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def trend_checks(T):
    out = {}
    for thr in (0.05, 0.10):
        mism, mst = 0, set()
        for t in T:
            for k in ("cams", "aeronet"):
                flag = t[f"is_significant_{k}"].strip() == "yes"
                if flag != (float(t[f"p_value_{k}"]) < thr):
                    mism += 1; mst.add(t["station"])
        both = [t for t in T if float(t["p_value_cams"]) < thr and float(t["p_value_aeronet"]) < thr]
        same = sum((float(t["trend_per_year_cams"]) > 0) == (float(t["trend_per_year_aeronet"]) > 0) for t in both)
        out[thr] = dict(flag_mismatch=mism, stations=len(mst), both_sig=len(both), same_sign=same)
    flagged = [t for t in T if t["is_significant_cams"].strip() == "yes" and t["is_significant_aeronet"].strip() == "yes"]
    out["both_flagged_yes"] = len(flagged)
    out["n_stations"] = len(T)
    return out


def read_oni(path):
    d = {}
    with open(path) as f:
        for line in f:
            p = line.split()
            if len(p) == 4 and p[1].isdigit():
                d[(p[0], int(p[1]))] = float(p[3])
    return d


# ---------- reports ----------
def formulas_report():
    o = {}
    O = M = [0.10, 0.30]
    o["eq3_witness"] = (pearson_eq3_printed(O, M), pearson(O, M))
    R, N, SDM = 0.84, 1657564, 0.202
    o["eq3_global"] = -R / (math.sqrt(N) * SDM)
    # identity check on random-ish data: R_eq3 == -R/(sqrt(N)*SD_M) (population SD)
    O2 = [0.1, 0.25, 0.4, 0.2, 0.33, 0.05]; M2 = [0.12, 0.2, 0.5, 0.18, 0.3, 0.09]
    sdm = math.sqrt(sum((b - mean(M2)) ** 2 for b in M2) / len(M2))
    o["eq3_identity_gap"] = pearson_eq3_printed(O2, M2) - (-pearson(O2, M2) / (math.sqrt(len(M2)) * sdm))
    o["eq9_witness"] = (ioa_eq9_printed([0.1, 0.2], [0.6, 0.7]), ioa_willmott([0.1, 0.2], [0.6, 0.7]), Fraction(11, 61))
    o["eq13_const_N264"] = (var_eq13_printed([1.0] * 264), Fraction(264 ** 2 * 263, 18), var_kendall([1.0] * 264))
    x = [0, 1, 3, 3, 3, 3, 3, 3, 3, 4, 5, 2]
    S = mk_S(x)
    vk, vp = var_kendall(x), var_eq13_printed(x)
    o["eq13_witness"] = dict(S=S, ties=ties(x), var_kendall=vk, var_printed=vp,
                             p_kendall=mk_p(S, float(vk)), p_printed=mk_p(S, float(vp)))
    return o


def main(zdir, oni_path):
    print("== formulas ==")
    for k, v in formulas_report().items():
        print(k, v)
    print("== collocated CSV ==")
    C = scan_collocated(os.path.join(zdir, "EAC4_vs_AERONET_AOD", "EAC4_vs_AERONET_AOD.csv"))
    T = read_trends(os.path.join(zdir, "EAC4_vs_AERONET_trends", "EAC4_versus_AERONET_trends.csv"))
    all178 = sorted(t["station"] for t in T)
    present = set(C["order"])
    print("data rows", C["nrows"], "lines incl header", C["nrows"] + 1, "2^20 =", 2 ** 20)
    print("missing vs 1,657,564:", 1657564 - C["nrows"], f"({100 * (1657564 - C['nrows']) / 1657564:.2f}%)")
    print("stations in CSV", len(present), "last station in file", C["order"][-1], "rows", C["count"][C["order"][-1]])
    print("file order alphabetical (case-sensitive sort):", C["order"] == sorted(C["order"]))
    absent = [s for s in all178 if s not in present]
    print("trend-table stations absent from CSV", len(absent), "first/last", absent[:2], absent[-2:])
    print("all absent sort after Murcia:", all(s > "Murcia" for s in absent))
    extra = sorted(present - set(all178))
    print("CSV stations not in 178-trend table", extra, [C["count"][s] for s in extra])
    print("Mauna_Loa rows", C["count"].get("Mauna_Loa"), "Mexico_City rows", C["count"].get("Mexico_City"))
    vol = ("Mauna_Loa", "Mexico_City")
    print("valid rows (minus volcanic)", C["nrows"] - sum(C["count"].get(s, 0) for s in vol))
    print("pooled all", pooled(C["acc"]))
    print("pooled minus volcanic", pooled(C["acc"], vol))
    for s in ("Arica", "Mauna_Loa", "Mexico_City"):
        O, M = C["lists"][s]
        print(s, "N", len(O), "IOA eq9", round(ioa_eq9_printed(O, M), 4), "IOA Willmott", round(ioa_willmott(O, M), 4),
              "RMB", round(mean(M) / mean(O), 3))
    print("== trends CSV ==")
    for k, v in trend_checks(T).items():
        print(k, v)
    print("== ONI ==")
    oni = read_oni(oni_path)
    for key in (("OND", 2019), ("NDJ", 2019), ("DJF", 2020), ("JFM", 2020), ("OND", 2020), ("NDJ", 2020)):
        print(key, oni[key])
    print("NDJ->DJF change = (Feb - Nov)/3; -1.2 -> +0.5 needs Feb - Nov =", round(3 * (0.5 - (-1.2)), 2), "degC")
    return C, T


def controls(zdir, oni_path):
    ok = True
    def chk(name, c):
        nonlocal ok
        print(name, "PASS" if c else "FAIL"); ok &= bool(c)
    print("== positive controls ==")
    O = [0.1, 0.3, 0.2, 0.5]
    chk("pearson identical = 1", abs(pearson(O, O) - 1) < 1e-12)
    chk("willmott identical = 1", abs(ioa_willmott(O, O) - 1) < 1e-12)
    x = [3, 1, 4, 1.5, 9, 2.6, 5]   # no ties
    chk("no ties: printed var == Kendall var", var_kendall(x) == var_eq13_printed(x) == Fraction(7 * 6 * 19, 18))
    chk("constant series: Kendall var = 0", var_kendall([2.0] * 10) == 0)
    chk("M-K S of increasing 1..5 = 10", mk_S([1, 2, 3, 4, 5]) == 10)
    chk("two-sided p(z=1.96) ~ 0.05", abs(math.erfc(1.96 / math.sqrt(2)) - 0.04999579) < 1e-6)
    print("== negative controls (error injection) ==")
    T = read_trends(os.path.join(zdir, "EAC4_vs_AERONET_trends", "EAC4_versus_AERONET_trends.csv"))
    T2 = [dict(t) for t in T]
    T2[0]["p_value_cams"] = "0.07"; T2[0]["is_significant_cams"] = "no"
    chk("inject p=0.07 flagged 'no' -> 1 mismatch at p<0.10", trend_checks(T2)[0.10]["flag_mismatch"] == 1)
    # Arica with Willmott form must be inside [0,1]; printed form outside
    src = os.path.join(zdir, "EAC4_vs_AERONET_AOD", "EAC4_vs_AERONET_AOD.csv")
    Oa, Ma = [], []
    n = 0
    with open(src, newline="", encoding="utf-8") as f:
        r = csv.reader(f); head = next(r)
        iS, iM, iO = head.index("AERONET_Site"), head.index("aod550_mean"), head.index("AOD_550nm")
        for row in r:
            n += 1
            if row[iS] == "Arica":
                Oa.append(float(row[iO])); Ma.append(float(row[iM]))
    chk("Arica Willmott in [0,1]", 0 <= ioa_willmott(Oa, Ma) <= 1)
    chk("Arica printed Eq.9 outside [0,1] (detector fires)", not (0 <= ioa_eq9_printed(Oa, Ma) <= 1))
    chk("row count +1 breaks 2^20 test", (n + 1) + 1 != 2 ** 20 and n + 1 == 2 ** 20)
    print("ALL CONTROLS", "PASS" if ok else "FAIL")


if __name__ == "__main__":
    if sys.argv[1] == "--controls":
        controls(sys.argv[2], sys.argv[3])
    else:
        main(sys.argv[1], sys.argv[2])
