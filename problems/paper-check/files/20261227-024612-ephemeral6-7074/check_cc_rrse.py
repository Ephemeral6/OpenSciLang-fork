"""Check the "CC increased by 4-9%, RRSE reduced by 15-40%" sentence
(Jurczyk et al., Remote Sens. 2020, 12, 1709, p. 16, Sect. 4.2) against the
monthly values printed on the same page.  Pure Python 3, no dependencies.
Usage: python check_cc_rrse.py
"""

H = 0.005  # half of the last printed digit

DATA = {  # month: (CC_raw, CC_adj, RRSE_raw, RRSE_adj), p. 16 text
    "2018-12": (0.69, 0.77, 0.97, 0.78),
    "2019-04": (0.84, 0.91, 0.71, 0.42),
    "2019-07": (0.81, 0.85, 0.62, 0.53),
}


def interval(f, old, new, n=41):
    """Range of f(old', new') over the rounding box, by grid (f is monotone
    in each argument here, so the corners decide; grid is a safety net)."""
    vals = []
    for i in range(n):
        o = old - H + 2 * H * i / (n - 1)
        for j in range(n):
            w = new - H + 2 * H * j / (n - 1)
            vals.append(f(o, w))
    return f(old, new), min(vals), max(vals)


METRICS = {
    "relative (old denom)": lambda o, w: 100 * abs(w - o) / o,
    "relative (new denom)": lambda o, w: 100 * abs(w - o) / w,
    "absolute x100 (points)": lambda o, w: 100 * abs(w - o),
}
CC_EXTRA = {"1-CC relative drop": lambda o, w: 100 * ((1 - o) - (1 - w)) / (1 - o)}


def compatible(rows, p, q):
    """rows: list of (central, lo, hi). See criteria.md item 2."""
    lo_band, hi_band = (p - 0.5, p + 0.5), (q - 0.5, q + 0.5)
    for _, lo, hi in rows:  # nobody may lie entirely outside [p-0.5, q+0.5)
        if hi < p - 0.5 or lo >= q + 0.5:
            return False
    can_min = any(lo < lo_band[1] and hi >= lo_band[0] for _, lo, hi in rows)
    can_max = any(lo < hi_band[1] and hi >= hi_band[0] for _, lo, hi in rows)
    return can_min and can_max


def evaluate(data, cc_claim=(4, 9), rrse_claim=(15, 40), verbose=True):
    res = {}
    for name, metric in [("CC", {**METRICS, **CC_EXTRA}), ("RRSE", METRICS)]:
        claim = cc_claim if name == "CC" else rrse_claim
        for mname, f in metric.items():
            rows = []
            for month, v in data.items():
                o, w = (v[0], v[1]) if name == "CC" else (v[2], v[3])
                rows.append(interval(f, o, w))
                if verbose:
                    c, lo, hi = rows[-1]
                    print(f"  {name:4s} {mname:24s} {month}: {c:6.2f} [{lo:6.2f}, {hi:6.2f}]")
            ok = compatible(rows, *claim)
            res[(name, mname)] = ok
            if verbose:
                print(f"  -> {name} claim {claim[0]}-{claim[1]}% under '{mname}': "
                      f"{'COMPATIBLE' if ok else 'NOT compatible'}")
    return res


def main():
    print("== Printed values ==")
    base = evaluate(DATA)
    cc_rel = base[("CC", "relative (old denom)")]
    rr_rel = base[("RRSE", "relative (old denom)")]

    print("\n== Controls (criteria.md item 4-5) ==")
    checks = []
    checks.append(("positive: RRSE 15-40% relative compatible", rr_rel, True))
    d1 = dict(DATA); d1["2018-12"] = (0.69, 0.74, 0.97, 0.78)
    r1 = evaluate(d1, verbose=False)
    checks.append(("inject Dec CC_adj=0.74 -> CC relative compatible",
                   r1[("CC", "relative (old denom)")], True))
    d2 = dict(DATA); d2["2019-04"] = (0.84, 0.91, 0.71, 0.30)
    r2 = evaluate(d2, verbose=False)
    checks.append(("inject Apr RRSE_adj=0.30 -> RRSE relative NOT compatible",
                   r2[("RRSE", "relative (old denom)")], False))
    r3 = evaluate(DATA, cc_claim=(4, 12), verbose=False)
    checks.append(("claim CC 4-12% -> CC relative compatible",
                   r3[("CC", "relative (old denom)")], True))
    allok = True
    for label, got, want in checks:
        flag = "PASS" if got == want else "FAIL"
        allok &= got == want
        print(f"  {flag}: {label} (got {got})")
    print("\n== Summary ==")
    print(f"controls all pass: {allok}")
    print(f"CC 4-9% relative: {cc_rel}; RRSE 15-40% relative: {rr_rel}")
    print(f"CC 4-9% as points: {base[('CC', 'absolute x100 (points)')]}")


if __name__ == "__main__":
    main()
