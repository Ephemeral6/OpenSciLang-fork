import csv
import hashlib
import io
import math
import os
import pathlib
import time


def load_nedora(csv_path: pathlib.Path):
    raw_bytes = csv_path.read_bytes()
    sha = hashlib.sha256(raw_bytes).hexdigest()
    assert sha == "0c623e197803c2f894d4ad5c1759b3aef95860dce2565a45107a3eab3321ff1e"
    rows = list(csv.DictReader(io.StringIO(raw_bytes.decode("utf-8"))))
    out = []
    for r in rows:
        md = r["Mdisk"].strip()
        if md in ("", "nan", "NaN", "-"):
            continue
        m1_raw, m2_raw = float(r["M1"]), float(r["M2"])
        c1_raw, c2_raw = float(r["C1"]), float(r["C2"])
        # Darc et al. Sec. 2 fn. 1: star 1 is the lighter star (M1 <= M2)
        if m1_raw <= m2_raw:
            M1, M2, C1, C2 = m1_raw, m2_raw, c1_raw, c2_raw
        else:
            M1, M2, C1, C2 = m2_raw, m1_raw, c2_raw, c1_raw
        out.append({
            "model": r["model"].strip(),
            "bibkey": r["bibkey"].strip(),
            "M1": M1, "M2": M2, "C1": C1, "C2": C2,
            "q": M1 / M2,
            "Lam": float(r["Lambda"]),
            "y": float(md),
        })
    return sha, out


def metrics(ys, ps, k):
    n = len(ys)
    mean_y = sum(ys) / n
    var_y = sum((y - mean_y) ** 2 for y in ys) / n
    mse = sum((p - y) ** 2 for p, y in zip(ps, ys)) / n
    mae = sum(abs(p - y) for p, y in zip(ps, ys)) / n
    r2 = 1.0 - mse / var_y
    bic = n * math.log(mse) + k * math.log(n)
    return mse, mae, r2, bic, var_y


def main():
    t0 = time.perf_counter()
    csv_path = pathlib.Path(os.environ.get("BNS_CSV", ""))
    if not csv_path.exists():
        raise SystemExit("Set BNS_CSV to Zenodo 4283517 summary_table.csv")
    sha, rows = load_nedora(csv_path)
    n = len(rows)
    ys = [r["y"] for r in rows]
    q1_cnt = sum(1 for r in rows if abs(r["q"] - 1.0) < 1e-12)
    qlt_cnt = n - q1_cnt
    mean_y = sum(ys) / n
    var_y = sum((y - mean_y) ** 2 for y in ys) / n
    print(f"CSV SHA-256: {sha}  n={n} (q=1: {q1_cnt}, q<1: {qlt_cnt})  Var(M_disk)={var_y:.12f}")

    def eq3(C1, M1, M2, L):
        return 0.118824 - 0.142985 * math.sin(math.sin(40.896317 * C1))

    def eq11(C1, M1, M2, L):
        return abs(0.1126 / C1 - 0.6026) - 0.0177

    def eq12(C1, M1, M2, L):
        return max(M1 * (0.1750 - C1), 0.00136) / 0.2308

    def eq13(C1, M1, M2, L):
        return math.tanh(max(0.00622, (0.1763 - C1) / 0.1920))

    def eq14(C1, M1, M2, L):
        return min(0.2676, 0.0006162 * L / (M1**3)) - 0.1508 / (M2**3)

    def eq15(C1, M1, M2, L):
        return 18170.047 * (C1**6.911347) - 6.031138 * math.exp(C1) - 0.02342195 * M2 - 0.017214041 * 432.73465 - 0.3142357

    def eq15p(C1, M1, M2, L):
        return 18170.047 * (C1**6.911347) - 6.031138 * math.exp(C1) - 0.02342195 * M2 + 0.017214041 * 432.73465 - 0.3142357

    def lund25(C1, M1, M2, L):
        return 10.0 ** (-1.27 * math.tanh(68.01 * C1 - 11.72) - 1.98)

    def kruger20(C1, M1, M2, L):
        return M1 * max(5e-4, max(0.0, -8.1324 * C1 + 1.4820) ** 1.7784)

    def radice18(C1, M1, M2, L):
        return max(1e-3, 0.084 + 0.127 * math.tanh((L - 567.1) / 405.14))

    models = [
        ("eq-3", eq3, 9, (0.002697, 0.035435, 0.611964, -660.945373)),
        ("eq-11", eq11, 8, (0.003340, 0.038944, 0.520834, -640.621426)),
        ("eq-12", eq12, 9, (0.002751, 0.035714, 0.604268, -658.608259)),
        ("eq-13", eq13, 8, (0.003029, 0.036696, 0.564164, -651.900268)),
        ("eq-14", eq14, 13, (0.002789, 0.037436, 0.598510, -637.772776)),
        ("eq-15", eq15, 20, None),
        ("eq-15+", eq15p, 20, (0.003156, 0.037854, 0.545986, -589.732988)),
        ("lund25", lund25, 12, (0.002910, 0.036369, 0.581383, -637.580875)),
        ("kruger20", kruger20, 15, (0.003665, 0.039238, 0.472704, -595.777066)),
        ("radice18", radice18, 12, (0.006179, 0.057595, 0.111014, -524.063305)),
    ]

    print("\n=== TABLE 3.1: Full-dataset metrics (n=119) ===")
    for nm, fn, k, t1 in models:
        ps = [fn(r["C1"], r["M1"], r["M2"], r["Lam"]) for r in rows]
        ps_abs = [abs(p) for p in ps]
        mse, mae, r2, bic, _ = metrics(ys, ps, k)
        mse_a, _, r2_a, bic_a, _ = metrics(ys, ps_abs, k)
        neg = sum(1 for p in ps if p < 0)
        neg_q1 = sum(1 for p, r in zip(ps, rows) if p < 0 and abs(r["q"] - 1.0) < 1e-12)
        print(f"  {nm:8s}: MSE={mse:.6f} MAE={mae:.6f} R2={r2:+.6f} BIC={bic:+.3f} | MSE_abs={mse_a:.6f} BIC_abs={bic_a:+.3f} | neg={neg} (q=1:{neg_q1})")
        if nm == "eq-11":
            negs = [(r["model"], r["C1"], p) for r, p in zip(rows, ps) if p < 0]
            print("    Eq.11 negative rows:", [(m, round(c, 5), round(p, 6)) for m, c, p in sorted(negs, key=lambda x: x[1])])
        if nm == "kruger20":
            n_clamp = sum(1 for r in rows if -8.1324 * r["C1"] + 1.4820 < 0)
            print(f"    Kruger20 inner clamp hits: {n_clamp} rows")
        if nm in ("eq-11", "eq-14") and t1 is not None:
            t_mse, _, t_r2, t_bic = t1
            m_lo, m_hi = t_mse - 5e-7, t_mse + 5e-7
            r_lo, r_hi = (1.0 - (t_r2 + 5e-7)) * var_y, (1.0 - (t_r2 - 5e-7)) * var_y
            b_lo = math.exp((t_bic - 5e-7 - k * math.log(n)) / n)
            b_hi = math.exp((t_bic + 5e-7 - k * math.log(n)) / n)
            gap = max(m_lo - r_hi, r_lo - m_hi)
            print(f"    Table1 disjoint check: MSE=[{m_lo:.9f},{m_hi:.9f}] vs R2=[{r_lo:.9f},{r_hi:.9f}] gap={gap:.3e} | BIC=[{b_lo:.12f},{b_hi:.12f}]")

    print("\n=== Eq.11 mixed witness & Eq.12/13 rounding witnesses ===")
    def eval_eq11_w(a, b, c):
        ps = [abs(a / r["C1"] - b) - c for r in rows]
        return metrics(ys, ps, 8)[:4], metrics(ys, [abs(p) for p in ps], 8)[:4]
    raw_w, abs_w = eval_eq11_w(0.112585, 0.602565, 0.017719873)
    print(f"  Eq.11 witness: raw MSE={raw_w[0]:.6f} MAE={raw_w[1]:.6f} | abs R2={abs_w[2]:.6f} BIC={abs_w[3]:.6f}")
    ps12 = [max(r["M1"] * (0.1750239304 - r["C1"]), 0.0013635) / 0.230849 for r in rows]
    print(f"  Eq.12 witness: MSE={metrics(ys,ps12,9)[0]:.6f} MAE={metrics(ys,ps12,9)[1]:.6f} R2={metrics(ys,ps12,9)[2]:.6f} BIC={metrics(ys,ps12,9)[3]:.6f}")
    ps13 = [math.tanh(max(0.00621525, (0.176262577 - r["C1"]) / 0.19202)) for r in rows]
    print(f"  Eq.13 witness: MSE={metrics(ys,ps13,8)[0]:.6f} MAE={metrics(ys,ps13,8)[1]:.6f} R2={metrics(ys,ps13,8)[2]:.6f} BIC={metrics(ys,ps13,8)[3]:.6f}")

    # Radice18 implied k
    mse_rad = metrics(ys, [radice18(r["C1"], r["M1"], r["M2"], r["Lam"]) for r in rows], 12)[0]
    k_rad = (-524.063305 - n * math.log(mse_rad)) / math.log(n)
    print(f"  Radice18 implied k from Table 1 BIC: {k_rad:.4f}")

    print("\n=== TABLE 3.2: Descriptive 56/63 vs 48/71 source-group splits ===")
    g56_keys = {"Radice:2018pdn(LK)", "Radice:2018pdn(M0)", "Kiuchi:2019lls"}
    g48_keys = {"Radice:2018pdn(LK)", "Kiuchi:2019lls"}
    r56 = [r for r in rows if r["bibkey"] in g56_keys]
    r63 = [r for r in rows if r["bibkey"] not in g56_keys]
    r48 = [r for r in rows if r["bibkey"] in g48_keys]
    r71 = [r for r in rows if r["bibkey"] not in g48_keys]
    r8_m0 = [r for r in rows if r["bibkey"] == "Radice:2018pdn(M0)"]
    assert (len(r56), len(r63), len(r48), len(r71), len(r8_m0)) == (56, 63, 48, 71, 8)
    tup56 = {(r["C1"], r["M1"], r["M2"], r["Lam"]) for r in r56}
    tup63 = {(r["C1"], r["M1"], r["M2"], r["Lam"]) for r in r63}
    tup48 = {(r["C1"], r["M1"], r["M2"], r["Lam"]) for r in r48}
    tup8 = {(r["C1"], r["M1"], r["M2"], r["Lam"]) for r in r8_m0}
    print(f"  Shared 4-tuples: 56 vs 63 = {len(tup56 & tup63)} | 8 M0 rows in 48 = {sum(1 for r in r8_m0 if (r['C1'],r['M1'],r['M2'],r['Lam']) in tup48)}/8 ({len(tup8 & tup48)} distinct tuples)")
    for nm, fn, k, _ in models:
        m56, _, r2_56, _, _ = metrics([r["y"] for r in r56], [fn(r["C1"], r["M1"], r["M2"], r["Lam"]) for r in r56], k)
        m63, _, r2_63, _, _ = metrics([r["y"] for r in r63], [fn(r["C1"], r["M1"], r["M2"], r["Lam"]) for r in r63], k)
        m48, _, r2_48, _, _ = metrics([r["y"] for r in r48], [fn(r["C1"], r["M1"], r["M2"], r["Lam"]) for r in r48], k)
        m71, _, r2_71, _, _ = metrics([r["y"] for r in r71], [fn(r["C1"], r["M1"], r["M2"], r["Lam"]) for r in r71], k)
        m_all = metrics(ys, [fn(r["C1"], r["M1"], r["M2"], r["Lam"]) for r in rows], k)[0]
        assert abs((56 * m56 + 63 * m63) / 119.0 - m_all) < 1e-13 * max(1.0, m_all)
        assert abs((48 * m48 + 71 * m71) / 119.0 - m_all) < 1e-13 * max(1.0, m_all)
        print(f"  {nm:8s}: 56={m56:.6f}({r2_56:+.4f}) 63={m63:.6f}({r2_63:+.4f}) [{m63/m56:.2f}x] | 48={m48:.6f} 71={m71:.6f}({r2_71:+.4f}) [{m71/m48:.2f}x]")
    m8_eq11 = metrics([r["y"] for r in r8_m0], [eq11(r["C1"], r["M1"], r["M2"], r["Lam"]) for r in r8_m0], 8)[0]
    print(f"  Eq.11 MSE on 8 M0 rows = {m8_eq11:.6f}")

    print("\n=== TABLE 3.3: Boundary extrapolation probes (M1=M2=1.4) ===")
    probes = [(0.05, 5000.0), (0.01, 50000.0), (4.0 / 9.0, 0.0), (0.5, 0.0)]
    for nm, fn, _, _ in models[:7]:
        vals = [f"{fn(c, 1.4, 1.4, l):+.4f}" for c, l in probes]
        print(f"  {nm:8s}: " + "  ".join(vals))

    print(f"\nElapsed: {time.perf_counter() - t0:.2f} s")


if __name__ == "__main__":
    main()
