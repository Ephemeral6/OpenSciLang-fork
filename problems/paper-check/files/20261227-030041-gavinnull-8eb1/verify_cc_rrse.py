"""Independent check of Jurczyk et al. (2020) Remote Sens. 12:1709, p.16, Sec. 4.2:
"The correlation coefficient increased by 4-9%, while RRSE ... was reduced by 15-40%."
Inputs: R_raw -> R values quoted in the text of p.16 (two decimals, read as +-0.005).
For each reading of "%", compute the exact range of the change over the rounding box
(the change is monotone in each argument, so corners give the extremes), then test
  lax:    every month's value can lie in [p-0.5, q+0.5)
  strict: additionally the smallest month can round to p and the largest to q.
Standard library only.  Run: python verify_cc_rrse.py
"""
from itertools import product

H = 0.005
DATA = {  # month: (CC_raw, CC_adj, RRSE_raw, RRSE_adj)
    "2018-12": (0.69, 0.77, 0.97, 0.78),
    "2019-04": (0.84, 0.91, 0.71, 0.42),
    "2019-07": (0.81, 0.85, 0.62, 0.53),
}

MEASURES = {
    "rel_old": lambda a, b: 100 * abs(b - a) / a,        # relative to raw value
    "rel_new": lambda a, b: 100 * abs(b - a) / b,        # relative to adjusted value
    "points":  lambda a, b: 100 * abs(b - a),            # absolute, x100
    "rel_1mCC": lambda a, b: 100 * abs(b - a) / (1 - a),  # share of remaining 1-CC closed
}


def box(a, b, f):
    vals = [f(x, y) for x, y in product((a - H, a + H), (b - H, b + H))]
    return f(a, b), min(vals), max(vals)


def judge(ranges, p, q):
    lo, hi = p - 0.5, q + 0.5
    lax = all(mn < hi and mx >= lo for _, mn, mx in ranges)
    if not lax:
        return lax, False
    # strict: smallest month must be able to reach [p-0.5,p+0.5), largest [q-0.5,q+0.5)
    # and all others stay inside [lo,hi); checked by brute force on which month is min/max
    ok = False
    n = len(ranges)
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            mi, mj = ranges[i], ranges[j]
            can_min = mi[1] < p + 0.5 and mi[2] >= lo
            can_max = mj[2] >= q - 0.5 and mj[1] < hi
            others = all(ranges[k][1] < hi and ranges[k][2] >= lo
                         for k in range(n) if k not in (i, j))
            ok = ok or (can_min and can_max and others)
    return lax, ok


def run(data, claims, label):
    print(f"== {label}")
    for metric, idx, (p, q) in (("CC", (0, 1), claims["CC"]), ("RRSE", (2, 3), claims["RRSE"])):
        for name, f in MEASURES.items():
            if metric == "RRSE" and name == "rel_1mCC":
                continue
            rs = [box(v[idx[0]], v[idx[1]], f) for v in data.values()]
            lax, strict = judge(rs, p, q)
            txt = "  ".join(f"{m}: {c:6.2f} [{mn:6.2f},{mx:6.2f}]" for m, (c, mn, mx) in zip(data, rs))
            print(f"{metric:4s} {name:8s} {txt}  claim {p}-{q}: lax={lax} strict={strict}")
    print()


claims = {"CC": (4, 9), "RRSE": (15, 40)}
run(DATA, claims, "text values, claim as printed")

# Negative/positive controls (known answers by construction)
d = dict(DATA); d["2018-12"] = (0.69, 0.75, 0.97, 0.78)
run(d, claims, "control A: Dec CC_adj set to 0.75 (rel_old 8.7%) -> CC rel_old should pass")
d = dict(DATA); d["2019-04"] = (0.84, 0.91, 0.71, 0.30)
run(d, claims, "control B: Apr RRSE_adj set to 0.30 (57.7%) -> RRSE rel_old should fail")
run(DATA, {"CC": (5, 12), "RRSE": (15, 41)}, "control C: claim CC 5-12% -> CC rel_old should pass strictly")
