"""Independent verification of pool/legacy-ba268beb11e6 (Batteries 2024, 10(12), 434).

Uses only Python stdlib (fractions). Does not read or execute author-supplied code.
Inputs are transcribed directly from the published HTML and Fig. 10 image of
doi:10.3390/batteries10120434 (CC BY 4.0).
"""
from fractions import Fraction as F

STATED_PM = {1: F(125), 2: F(625), 3: F(1500), 4: F(2500)}
ONE_BASED_RANGES = {1: (1, 250), 2: (251, 1000), 3: (1001, 2000), 4: (2001, 3000)}

TABLE2 = {
    ("I", 1): (F(1000, 10), F(1000, 10), F(1000, 10), F(1000, 10)),
    ("I", 2): (F(950, 10), F(1000, 10), F(900, 10), F(947, 10)),
    ("I", 3): (F(1000, 10), F(1000, 10), F(1000, 10), F(1000, 10)),
    ("I", 4): (F(965, 10), F(929, 10), F(1000, 10), F(963, 10)),
    ("II", 1): (F(1000, 10), F(1000, 10), F(1000, 10), F(1000, 10)),
    ("II", 2): (F(995, 10), F(990, 10), F(1000, 10), F(995, 10)),
    ("II", 3): (F(1000, 10), F(1000, 10), F(1000, 10), F(1000, 10)),
    ("II", 4): (F(1000, 10), F(1000, 10), F(1000, 10), F(1000, 10)),
    ("III", 1): (F(1000, 10), F(1000, 10), F(1000, 10), F(1000, 10)),
    ("III", 2): (F(940, 10), F(879, 10), F(1000, 10), F(935, 10)),
    ("III", 3): (F(1000, 10), F(1000, 10), F(1000, 10), F(1000, 10)),
    ("III", 4): (F(875, 10), F(750, 10), F(1000, 10), F(857, 10)),
}

TABLE3 = {
    ("I", 2): (F(10), F(875, 10)),
    ("I", 4): (F(75, 10), F(750, 10)),
    ("II", 2): (F(167, 100), F(146, 10)),
    ("III", 2): (F(125, 10), F(1094, 10)),
    ("III", 4): (F(25), F(5313, 10)),
}

MISCLASS_PROSE = {
    ("I", 2): {3: F(10, 100)},
    ("I", 4): {3: F(75, 1000)},
    ("II", 2): {3: F(167, 10000)},
    ("III", 2): {3: F(125, 1000)},
    ("III", 4): {1: F(125, 1000), 2: F(125, 1000)},
}
MISCLASS_FIG10 = {
    ("I", 2): {3: F(10, 100)},
    ("I", 4): {2: F(75, 1000)},
    ("II", 2): {3: F(167, 10000)},
    ("III", 2): {3: F(125, 1000)},
    ("III", 4): {1: F(125, 1000), 2: F(125, 1000)},
}


def main():
    print("1. Count-free Recall check (same eval set, true-class row normalization)")
    for (m, g), dsts in sorted(MISCLASS_PROSE.items()):
        mr = sum(dsts.values(), F(0))
        implied_r = (F(1) - mr) * 100
        printed_r = TABLE2[(m, g)][2]
        gap = abs(implied_r - printed_r)
        impossible = printed_r == F(100) and implied_r < F(9995, 100)
        print(
            f"  Method {m} G{g}: implied R = {float(implied_r):.2f}%, "
            f"Table 2 R = {float(printed_r):.1f}%, diff = {float(gap):.2f} pp, "
            f"incompatible_with_100.0 = {impossible}"
        )

    print("\n2. Rounding-safe Precision flag check (exact 100.0% vs 1-decimal rounding)")
    print(f"  Positive control: TP=3999, FP=1 -> P = {float(F(3999, 4000) * 100):.3f}% (rounds to 100.0%)")
    for label, mis in [("prose", MISCLASS_PROSE), ("fig10", MISCLASS_FIG10)]:
        exact_flags = set()
        for (m, a), dsts in mis.items():
            if TABLE2[(m, a)][2] == F(100):
                exact_flags.add((m, a, "recall"))
            for p in dsts:
                if TABLE2[(m, p)][1] == F(100):
                    exact_flags.add((m, p, "precision"))
        print(f"  {label}: {len(exact_flags)} exact-equality flags -> {sorted(exact_flags)}")

    print("\n3. Eq. (16) AE = sum(MR * |PM - AM|) vs Table 3")
    for label, mis in [("prose", MISCLASS_PROSE), ("fig10", MISCLASS_FIG10)]:
        print(f"  source={label}")
        for (m, g), dsts in sorted(mis.items()):
            ae = sum(rate * abs(STATED_PM[p] - STATED_PM[g]) for p, rate in dsts.items())
            _, t3_ae = TABLE3[(m, g)]
            status = "MATCH" if abs(ae - t3_ae) <= F(5, 100) else "MISMATCH"
            print(f"    Method {m} G{g}: AE = {float(ae):.4f}, Table 3 = {float(t3_ae):.1f} [{status}]")

    print("\n4. Table 2 internal arithmetic: Accuracy vs (P+R)/2 and F1 vs 2PR/(P+R)")
    nt = 0
    mean_ok = 0
    for (m, g), (acc, p, r, f1) in sorted(TABLE2.items()):
        mean = (p + r) / 2
        f1_calc = (2 * p * r) / (p + r)
        trivial = acc == p == r == F(100)
        ok = abs(mean - acc) <= F(51, 1000)
        if not trivial:
            nt += 1
            mean_ok += int(ok)
        print(
            f"  Method {m} G{g}: (P+R)/2={float(mean):.2f} vs Acc={float(acc):.1f} (ok={ok}); "
            f"2PR/(P+R)={float(f1_calc):.2f} vs F1={float(f1):.1f}{' [trivial]' if trivial else ''}"
        )
    print(f"  Non-trivial rows: {nt}, Acc == round((P+R)/2, 1): {mean_ok}/{nt}")

    print("\n5. Counterexample A & within-class midpoint error (1-based cycles)")
    print(f"  True 2000 -> G3 (correct): AE=0, |cycle-PM|={abs(2000 - int(STATED_PM[3]))}")
    print(f"  True 250  -> G2 (wrong):   AE={abs(int(STATED_PM[2]) - int(STATED_PM[1]))}, |cycle-PM|={abs(250 - int(STATED_PM[2]))}")
    print(f"  True 1000 -> G3 (wrong):   AE={abs(1500 - 625)}, |cycle-PM|={abs(1500 - 1000)}")
    print(f"  True 1001 -> G3 (correct): AE=0, |cycle-PM|={abs(1500 - 1001)}")
    for g, (lo, hi) in ONE_BASED_RANGES.items():
        errs = [abs(c - STATED_PM[g]) for c in range(lo, hi + 1)]
        print(f"  G{g} [{lo}..{hi}]: max |c-PM|={int(max(errs))}, mean |c-PM|={float(sum(errs)/len(errs)):.2f}, exact mid={(lo+hi)/2}")

    print("\n6. Expected 20% random-split Eq. (12) OvR accuracy (conditional hypothesis)")
    sizes = {g: (hi - lo + 1) * 8 for g, (lo, hi) in ONE_BASED_RANGES.items()}
    val = {g: F(sz, 5) for g, sz in sizes.items()}
    n_val = sum(val.values())
    print(f"  Total={sum(sizes.values())}, Val={ {g: int(v) for g, v in val.items()} }, N_val={int(n_val)}")
    for label, mis in [("prose", MISCLASS_PROSE), ("fig10", MISCLASS_FIG10)]:
        print(f"  source={label}")
        for m in ("I", "II", "III"):
            conf = {(a, p): F(0) for a in (1, 2, 3, 4) for p in (1, 2, 3, 4)}
            for a in (1, 2, 3, 4):
                dsts = mis.get((m, a), {})
                lost = sum(dsts.values(), F(0))
                conf[(a, a)] = val[a] * (F(1) - lost)
                for p, rate in dsts.items():
                    conf[(a, p)] = val[a] * rate
            for g in (1, 2, 3, 4):
                tp = conf[(g, g)]
                fn = sum(conf[(g, p)] for p in (1, 2, 3, 4) if p != g)
                fp = sum(conf[(a, g)] for a in (1, 2, 3, 4) if a != g)
                acc = (n_val - fn - fp) / n_val * 100
                prec = tp / (tp + fp) * 100
                rec = tp / (tp + fn) * 100
                t = tuple(float(x) for x in TABLE2[(m, g)][:3])
                if t != (100.0, 100.0, 100.0) or (float(acc), float(prec), float(rec)) != t:
                    print(f"    Method {m} G{g}: OvR Acc={float(acc):.2f} P={float(prec):.2f} R={float(rec):.2f} | Table2={t}")

    print("\n7. Protocol duration scenarios (Sec. 3: 40 mAh, 0.5 mA LED charge, 35 mA aging)")
    for cap in (40, 20, 10):
        h = F(cap, F(1, 2))
        print(f"  LED charge {cap} mAh @ 0.5 mA: {float(h):.1f} h/cyc, x3000 = {float(h*3000):.1f} h = {float(h*3000/24/365):.2f} yr")
    for cap in (40, 20):
        h = 2 * F(cap, 35)
        print(f"  Aging {cap} mAh @ 35 mA (chg+dis): {float(h):.4f} h/cyc, x3000 = {float(h*3000):.1f} h = {float(h*3000/24):.1f} d")
    print(f"  C-rates: aging = {float(F(35, 40)):.3f} C, LED charge = {float(F(1, 2) / 40):.4f} C")


if __name__ == "__main__":
    main()
