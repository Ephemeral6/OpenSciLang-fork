"""Independent recheck of legacy-87f447e6d0ca (Darc et al. arXiv:2511.08784v1, Nedora21 data).

Usage: python -B bns_recheck.py summary_table.csv
Data: Zenodo 10.5281/zenodo.4283517 summary_table.csv (CC BY 4.0, Nedora et al. 2021).
Stdlib only. Written from the paper's printed equations; does not reuse the record's tool.
"""
import csv
import hashlib
import math
import sys
from fractions import Fraction

SHA = "0c623e197803c2f894d4ad5c1759b3aef95860dce2565a45107a3eab3321ff1e"
OK = []


def mark(name, cond, detail=""):
    OK.append((name, bool(cond)))
    print(f"  [{'AGREE' if cond else 'DIFFER'}] {name} {detail}")


def load(path, light_first=True):
    raw = open(path, "rb").read()
    h = hashlib.sha256(raw).hexdigest()
    rows = []
    for r in csv.DictReader(raw.decode("utf-8").splitlines()):
        md = r["Mdisk"].strip()
        if md in ("", "nan"):
            continue
        Ma, Mb = float(r["M1"]), float(r["M2"])
        Ca, Cb = float(r["C1"]), float(r["C2"])
        # Nedora: M1 is the heavier star. Darc fn.1: q = M1/M2 < 1 -> star 1 is the lighter.
        if (Ma <= Mb) == light_first:
            m1, c1, m2, c2 = Ma, Ca, Mb, Cb
        else:
            m1, c1, m2, c2 = Mb, Cb, Ma, Ca
        rows.append(dict(model=r["model"], bib=r["bibkey"], q=float(r["q"]), M1=m1, M2=m2,
                         C1=c1, C2=c2, L=float(r["Lambda"]), y=float(md)))
    return h, rows


def eq3(r):  return 0.118824 - 0.142985 * math.sin(math.sin(40.896317 * r["C1"]))
def eq11(r, a=0.1126, b=0.6026, c=0.0177): return abs(a / r["C1"] - b) - c
def eq12(r): return max(r["M1"] * (0.1750 - r["C1"]), 0.00136) / 0.2308
def eq13(r): return math.tanh(max(0.00622, (0.1763 - r["C1"]) / 0.1920))
def eq14(r): return min(0.2676, 0.0006162 * r["L"] / r["M1"] ** 3) - 0.1508 / r["M2"] ** 3
def eq15(r, sign=-1):
    return (18170.047 * r["C1"] ** 6.911347 - 6.031138 * math.exp(r["C1"]) - 0.02342195 * r["M2"]
            + sign * 0.017214041 * 432.73465 - 0.3142357)
def lund25(r): return 10 ** (-1.27 * math.tanh(68.01 * r["C1"] - 11.72) - 1.98)
def kruger20(r):
    base = -8.1324 * r["C1"] + 1.4820
    return r["M1"] * max(5e-4, max(0.0, base) ** 1.7784)   # inner floor needed for C1 > 0.18223
def radice18(r): return max(1e-3, 0.084 + 0.127 * math.tanh((r["L"] - 567.1) / 405.14))


def metrics(pred, y, k, post=None):
    p = [post(v) for v in pred] if post else pred
    n = len(y)
    mse = sum((a - b) ** 2 for a, b in zip(p, y)) / n
    mae = sum(abs(a - b) for a, b in zip(p, y)) / n
    mu = sum(y) / n
    var = sum((v - mu) ** 2 for v in y) / n
    return dict(MSE=mse, MAE=mae, R2=1 - mse / var, BIC=n * math.log(mse) + k * math.log(n))


TABLE1 = {  # p. 4: MSE, MAE, R2, BIC, Comp
    "eq3": (0.002697, 0.035435, 0.611964, -660.945373, 9),
    "eq12": (0.002751, 0.035714, 0.604268, -658.608259, 9),
    "eq14": (0.002789, 0.037436, 0.598510, -637.772776, 13),
    "lund25": (0.002910, 0.036369, 0.581383, -637.580875, 12),
    "eq13": (0.003029, 0.036696, 0.564164, -651.900268, 8),
    "eq15": (0.003156, 0.037854, 0.545986, -589.732988, 20),
    "eq11": (0.003340, 0.038944, 0.520834, -640.621426, 8),
    "kruger20": (0.003665, 0.039238, 0.472704, -595.777066, 15),
    "radice18": (0.006179, 0.057595, 0.111014, -524.063305, 12),
}
RECORD31 = {  # record Table 3.1: MSE_raw, MAE_raw, R2_raw, BIC_k, MSE_abs, Neg
    "eq3": (0.002698, 0.035552, 0.6119, -660.921, 0.002697, 7),
    "eq11": (0.003340, 0.038946, 0.5194, -640.273, 0.003331, 8),
    "eq12": (0.002752, 0.035721, 0.6040, -658.538, 0.002752, 0),
    "eq13": (0.003028, 0.036695, 0.5643, -651.932, 0.003028, 0),
    "eq14": (0.002791, 0.037437, 0.5985, -637.759, 0.002790, 6),
    "eq15": (222.069664, 14.901897, -31949.5, 738.538, 215.057098, 119),
    "lund25": (0.002910, 0.036369, 0.5814, -637.581, 0.002910, 0),
    "kruger20": (0.003665, 0.039238, 0.4727, -595.778, 0.003665, 0),
    "radice18": (0.006179, 0.057595, 0.1110, -547.959, 0.006179, 0),
}
FUNCS = dict(eq3=eq3, eq11=eq11, eq12=eq12, eq13=eq13, eq14=eq14, eq15=eq15,
             lund25=lund25, kruger20=kruger20, radice18=radice18)


def same(a, b, digits):
    return round(a, digits) == round(b, digits) or abs(a - b) <= 0.5 * 10 ** -digits + 1e-12


def main(path):
    # ---------------- positive control on metric functions
    print("== Positive control: metric functions on synthetic data ==")
    y = [1.0, 2.0, 3.0, 4.0]; p = [1.0, 2.0, 3.0, 5.0]
    m = metrics(p, y, 2)
    mark("synthetic MSE/R2/BIC", abs(m["MSE"] - 0.25) < 1e-15 and abs(m["R2"] - 0.8) < 1e-15
         and abs(m["BIC"] - (4 * math.log(0.25) + 2 * math.log(4))) < 1e-12)

    h, rows = load(path)
    print("== 1. Data and convention ==")
    mark("CSV SHA-256", h == SHA, h[:16] + "...")
    nq1 = sum(1 for r in rows if r["q"] == 1.0)
    mark("119 rows, 53 with q=1", len(rows) == 119 and nq1 == 53, f"(n={len(rows)}, q=1: {nq1})")
    ys = [r["y"] for r in rows]
    mu = sum(ys) / len(ys)
    var = sum((v - mu) ** 2 for v in ys) / len(ys)
    mark("Var(Mdisk) population", abs(var - 0.006950435557) < 1e-12, f"= {var:.12f}")

    res = {}
    for key, f in FUNCS.items():
        pred = [f(r) for r in rows]
        k = TABLE1[key][4]
        res[key] = dict(pred=pred, raw=metrics(pred, ys, k), abs=metrics(pred, ys, k, abs),
                        neg=[r for r, v in zip(rows, pred) if v < 0])

    print("== Table 1 reproduction (6 dp) for literature baselines ==")
    for key in ("lund25", "kruger20", "radice18"):
        t = TABLE1[key]; m = res[key]["raw"]
        cols = [same(m["MSE"], t[0], 6), same(m["MAE"], t[1], 6), same(m["R2"], t[2], 6), same(m["BIC"], t[3], 6)]
        print(f"  {key}: MSE={m['MSE']:.6f} MAE={m['MAE']:.6f} R2={m['R2']:.6f} BIC={m['BIC']:.6f}  vs T1 {t[:4]} -> cols {cols}")
        mark(f"{key} MSE/MAE/R2 match Table 1", all(cols[:3]))
    print(f"  Radice18: printed BIC implies k = {(TABLE1['radice18'][3] - len(rows) * math.log(res['radice18']['raw']['MSE'])) / math.log(len(rows)):.3f}")

    print("== 2. Eq. (11) analytic ==")
    lo, hi, cusp = Fraction(1126, 6203), Fraction(1126, 5849), Fraction(1126, 6026)
    for C in (lo, hi):
        v = abs(Fraction(1126, 10000) / C - Fraction(6026, 10000)) - Fraction(177, 10000)
        mark(f"Eq11 zero at {C}", v == 0)
    mark("Eq11 cusp min -0.0177 at 1126/6026", abs(eq11(dict(C1=float(cusp))) + 0.0177) < 1e-15)
    probes = {0.05: 1.6317, 0.01: 10.6397, 4 / 9: 0.3316, 0.5: 0.3597}
    for C, ref in probes.items():
        v = eq11(dict(C1=C))
        mark(f"Eq11({C:.4g})", abs(v - ref) < 1e-4, f"= {v:.6f} (record {ref})")
    print(f"  high-C limit 0.6026-0.0177 = {0.6026 - 0.0177:.4f}; 1/C1 divergence: Eq11(1e-4) = {eq11(dict(C1=1e-4)):.2f}")

    print("== 3. Eq. (11) negative rows ==")
    neg = res["eq11"]["neg"]
    expect = {"SFHo_M146146_LK": -0.001687, "G3.370_P34.3_1.000": -0.004999, "G3.252_P34.3_1.000": -0.008343,
              "G3.132_P34.3_1.000": -0.011651, "G3.687_P34.2_1.000": -0.010867, "LS220_M160160_LK": -0.010049,
              "G3.568_P34.2_1.000": -0.007732, "G3.446_P34.2_1.000": -0.004629}
    got = {r["model"]: eq11(r) for r in neg}
    for nm, v in sorted(got.items(), key=lambda kv: kv[1]):
        print(f"    {nm}: C1={[r for r in neg if r['model']==nm][0]['C1']:.5f} pred={v:.6f}")
    mark("Eq11: 8 negative rows, all q=1", len(neg) == 8 and all(r["q"] == 1.0 for r in neg))
    mark("Eq11 negative model list and values", set(got) == set(expect)
         and all(abs(got[k] - expect[k]) < 1e-6 for k in expect))

    print("== 4. Record Table 3.1 (raw / abs / negatives) ==")
    for key, rec in RECORD31.items():
        r = res[key]; m = r["raw"]; ma = r["abs"]
        nneg = len(r["neg"]); nq1neg = sum(1 for x in r["neg"] if x["q"] == 1.0)
        big = key == "eq15"
        okv = [same(m["MSE"], rec[0], 6), same(m["MAE"], rec[1], 6),
               same(m["R2"], rec[2], 1 if big else 4), same(m["BIC"], rec[3], 3),
               same(ma["MSE"], rec[4], 6), nneg == rec[5]]
        print(f"  {key}: MSE={m['MSE']:.6f} MAE={m['MAE']:.6f} R2={m['R2']:.4f} BIC_k={m['BIC']:.3f} "
              f"MSE_abs={ma['MSE']:.6f} neg={nneg} (q=1: {nq1neg})")
        mark(f"{key} matches record row", all(okv), "" if all(okv) else str(okv))

    print("== Table 1 consistency of SR rows (raw vs abs vs printed) ==")
    for key in ("eq3", "eq11", "eq12", "eq13", "eq14"):
        t = TABLE1[key]
        for lab in ("raw", "abs"):
            m = res[key][lab]
            cols = [same(m["MSE"], t[0], 6), same(m["MAE"], t[1], 6), same(m["R2"], t[2], 6), same(m["BIC"], t[3], 6)]
            print(f"  {key} {lab}: {m['MSE']:.6f} {m['MAE']:.6f} {m['R2']:.6f} {m['BIC']:.6f} -> T1 cols {cols}")

    print("== 5. Internal Table 1 contradiction: MSE interval vs R2-implied interval ==")
    n = len(rows)
    for key, gap_ref in (("eq11", 9.084e-6), ("eq14", 1.026896e-6)):
        mse_p, _, r2_p, bic_p, k = TABLE1[key]
        a1, b1 = mse_p - 5e-7, mse_p + 5e-7
        a2, b2 = (1 - (r2_p + 5e-7)) * var, (1 - (r2_p - 5e-7)) * var
        a3, b3 = math.exp((bic_p - 5e-7 - k * math.log(n)) / n), math.exp((bic_p + 5e-7 - k * math.log(n)) / n)
        gap = max(a1 - b2, a2 - b1)
        print(f"  {key}: MSE box [{a1:.9f},{b1:.9f}]  R2-implied [{a2:.9f},{b2:.9f}]  BIC_k-implied [{a3:.12f},{b3:.12f}]")
        mark(f"{key} MSE and R2 boxes disjoint, gap", gap > 0 and abs(gap - gap_ref) < 1e-8, f"= {gap:.6e} (record {gap_ref:.4e})")
        mark(f"{key} BIC box overlaps R2 box, not MSE box", (a3 <= b2 and a2 <= b3) and not (a3 <= b1 and a1 <= b3))
    # all other rows: are their three boxes mutually compatible?
    for key in ("eq3", "eq12", "eq13", "lund25", "eq15", "kruger20", "radice18"):
        mse_p, _, r2_p, bic_p, k = TABLE1[key]
        a1, b1 = mse_p - 5e-7, mse_p + 5e-7
        a2, b2 = (1 - (r2_p + 5e-7)) * var, (1 - (r2_p - 5e-7)) * var
        print(f"  {key}: MSE/R2 boxes {'overlap' if (a1 <= b2 and a2 <= b1) else 'DISJOINT'}")

    print("== 6. Mixed-evaluation witness for Eq. (11) ==")
    wit = [eq11(r, 0.112585, 0.602565, 0.017719873) for r in rows]
    mr = metrics(wit, ys, 8); ma = metrics(wit, ys, 8, abs)
    t = TABLE1["eq11"]
    cols = [same(mr["MSE"], t[0], 6), same(mr["MAE"], t[1], 6), same(ma["R2"], t[2], 6), same(ma["BIC"], t[3], 6)]
    print(f"  raw MSE={mr['MSE']:.9f} MAE={mr['MAE']:.9f}; abs R2={ma['R2']:.9f} BIC={ma['BIC']:.6f}")
    mark("witness reproduces 4/4 Table 1 columns under mixed raw/abs", all(cols), str(cols))
    inbox = all(abs(a - b) <= 5e-5 + 1e-12 for a, b in ((0.112585, 0.1126), (0.602565, 0.6026), (0.017719873, 0.0177)))
    mark("witness coefficients inside 4-dp rounding box", inbox)

    print("== 6b. Record's rounding-box witnesses for Eqs. (12), (13) ==")
    for key, fn, wc, printed in (
            ("eq12", lambda r, a, b, c: max(r["M1"] * (a - r["C1"]), b) / c, (0.1750239304, 0.0013635, 0.230849), (0.1750, 0.00136, 0.2308)),
            ("eq13", lambda r, a, b, c: math.tanh(max(b, (a - r["C1"]) / c)), (0.176262577, 0.00621525, 0.19202), (0.1763, 0.00622, 0.1920))):
        pw = [fn(r, *wc) for r in rows]
        m = metrics(pw, ys, TABLE1[key][4])
        t = TABLE1[key]
        cols = [same(m["MSE"], t[0], 6), same(m["MAE"], t[1], 6), same(m["R2"], t[2], 6), same(m["BIC"], t[3], 6)]
        dec = [len(f"{p}".split(".")[1]) for p in printed]
        inb = all(abs(w - p) <= 0.5 * 10 ** -d + 1e-12 for w, p, d in zip(wc, printed, dec))
        print(f"  {key} witness {wc}: {m['MSE']:.9f} {m['MAE']:.9f} {m['R2']:.9f} {m['BIC']:.6f} -> cols {cols}, inside printed rounding box: {inb}")
        mark(f"{key} witness matches 4/4 Table 1 columns and is inside rounding box", all(cols) and inb)

    print("== 7. Record Table 3.2, Eq. (11) row ==")
    def sub(idx):
        yy = [rows[i]["y"] for i in idx]; pp = [res["eq11"]["pred"][i] for i in idx]
        return metrics(pp, yy, 8)
    g56 = [i for i, r in enumerate(rows) if r["bib"].startswith("Radice:2018pdn") or r["bib"].startswith("Kiuchi")]
    g63 = [i for i in range(n) if i not in g56]
    g48 = [i for i in g56 if rows[i]["bib"] != "Radice:2018pdn(M0)"]
    g71 = [i for i in range(n) if i not in g48]
    s56, s63, s48, s71 = sub(g56), sub(g63), sub(g48), sub(g71)
    print(f"  sizes {len(g56)}/{len(g63)}, {len(g48)}/{len(g71)}")
    print(f"  MSE_56={s56['MSE']:.6f} R2_56={s56['R2']:.4f} MSE_63={s63['MSE']:.6f} R2_63={s63['R2']:.4f} ratio={s63['MSE']/s56['MSE']:.2f}")
    print(f"  MSE_48={s48['MSE']:.6f} MSE_71={s71['MSE']:.6f} R2_71={s71['R2']:.4f} ratio={s71['MSE']/s48['MSE']:.2f}")
    mark("Eq11 Table 3.2 row", same(s56["MSE"], 0.000774, 6) and same(s56["R2"], 0.8555, 4) and same(s63["MSE"], 0.005621, 6)
         and same(s63["R2"], -0.0819, 4) and same(s48["MSE"], 0.000787, 6) and same(s71["MSE"], 0.005066, 6)
         and same(s71["R2"], 0.0162, 4))

    print("== Negative controls (error injection) ==")
    _, rows_h = load(path, light_first=False)
    ys_h = [r["y"] for r in rows_h]
    mh = metrics([lund25(r) for r in rows_h], ys_h, 12)
    flag1 = not same(mh["MSE"], TABLE1["lund25"][0], 6)
    print(f"  heavier star as star 1: Lund25 MSE={mh['MSE']:.6f} vs Table 1 0.002910 -> {'flagged' if flag1 else 'NOT flagged'}")
    nb = sum(1 for r in rows if eq11(r, b=0.6126) < 0)
    flag2 = nb != 8
    print(f"  Eq11 with 0.6126: negative rows = {nb} -> {'flagged' if flag2 else 'NOT flagged'}")
    var1 = var * n / (n - 1)
    a2, b2 = (1 - (0.520834 + 5e-7)) * var1, (1 - (0.520834 - 5e-7)) * var1
    flag3 = not (abs(a2 - 0.003330412) < 1e-8)
    print(f"  sample variance (ddof=1): R2-implied MSE for Eq11 = [{a2:.9f},{b2:.9f}] -> {'changes' if flag3 else 'unchanged'}; "
          f"raw R2 with ddof=1 = {1 - res['eq11']['raw']['MSE'] / var1:.6f}")
    print("  (Kruger20 floor: without the inner max(0,.) the power of a negative base is complex for C1>0.18223;"
          f" rows affected = {sum(1 for r in rows if -8.1324 * r['C1'] + 1.4820 < 0)})")
    print(f"== Summary: {sum(o for _, o in OK)}/{len(OK)} agree; negative controls flagged: {sum([flag1, flag2, flag3])}/3 ==")
    for nm, o in OK:
        if not o:
            print("  DIFFER:", nm)


if __name__ == "__main__":
    main(sys.argv[1])
