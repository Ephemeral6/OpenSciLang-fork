"""Independent audit of PANGAEA.919331 (Schiaparelli Glacier GPR) against Gacitua et al. 2021.

Usage:  python audit.py PATH_TO_PANGAEA_TEXTFILE      (real data)
        python audit.py --controls PATH                (positive + negative controls)
Standard library only.
"""
import sys, math, datetime, copy


def load(path):
    rows = []
    with open(path, encoding="utf-8") as f:
        txt = f.read()
    body = txt.split("*/", 1)[1].strip().splitlines()
    head = body[0].split("\t")
    for line in body[1:]:
        p = line.split("\t")
        rows.append(dict(id=int(p[0]), date=p[1], e=float(p[2]), n=float(p[3]),
                         z=float(p[5]), h=float(p[6])))
    return head, rows


def dist(a, b):
    return math.hypot(a["e"] - b["e"], a["n"] - b["n"])


def turn_index(rows):
    """Index of the row farthest (planar) from the first row: the turnaround B."""
    d = [dist(rows[0], r) for r in rows]
    return max(range(len(rows)), key=lambda i: d[i])


def lag_scan(leg1, leg2, rmax=5.0, lags=range(-80, 81)):
    """Along-track lag between legs.  s = cumulative distance along leg1.
    Each leg2 point within rmax of leg1 gets s of its nearest leg1 point.
    For lag L, compare q2(s) with q1(s + L) (linear interpolation on leg1).
    Positive L: the leg2 value is found further along the leg1 direction."""
    s1 = [0.0]
    for i in range(1, len(leg1)):
        s1.append(s1[-1] + dist(leg1[i - 1], leg1[i]))
    def interp(q, x):
        if x < s1[0] or x > s1[-1]:
            return None
        lo, hi = 0, len(s1) - 1
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if s1[mid] <= x:
                lo = mid
            else:
                hi = mid
        if s1[hi] == s1[lo]:
            return leg1[lo][q]
        t = (x - s1[lo]) / (s1[hi] - s1[lo])
        return leg1[lo][q] * (1 - t) + leg1[hi][q] * t
    pts = []
    for b in leg2:
        j = min(range(len(leg1)), key=lambda i: dist(leg1[i], b))
        if dist(leg1[j], b) <= rmax:
            pts.append((s1[j], b))
    res = {}
    for q in ("e", "n", "z", "h"):
        best = None
        rm0 = None
        for L in lags:
            d = [b[q] - interp(q, s + L) for s, b in pts if interp(q, s + L) is not None]
            if len(d) < 0.8 * len(pts):
                continue
            rm = math.sqrt(sum(x * x for x in d) / len(d))
            if L == 0:
                rm0 = rm
            if best is None or rm < best[1]:
                best = (L, rm, len(d))
        res[q] = (best[0], round(best[1], 2), best[2], None if rm0 is None else round(rm0, 2))
    res["n_pts"] = len(pts)
    return res


def analyse(rows, verbose=True, leg1_end_id=None):
    out = {}
    N = len(rows)
    out["N"] = N
    # 1. dates
    start = datetime.date(2016, 4, 1)
    exp = [(start + datetime.timedelta(days=k)).strftime("%Y-%m") for k in range(N)]
    bad = [i for i in range(N) if rows[i]["date"] != exp[i]]
    out["date_mismatch"] = len(bad)
    months = {}
    for r in rows:
        months[r["date"]] = months.get(r["date"], 0) + 1
    out["n_months"] = len(months)
    out["feb2020"] = months.get("2020-02", 0)
    out["feb2024"] = months.get("2024-02", 0)
    out["dec2024"] = months.get("2024-12", 0)
    out["after_2016_04"] = sum(r["date"] > "2016-04" for r in rows)
    out["after_2020_06"] = sum(r["date"] > "2020-06" for r in rows)
    out["after_2021_02"] = sum(r["date"] > "2021-02" for r in rows)
    out["last_full_date"] = (start + datetime.timedelta(days=N - 1)).isoformat()
    # 2. bed below sea level
    bed = [r["z"] - r["h"] for r in rows]
    out["below0"] = sum(b < 0 for b in bed)
    out["below0_pct"] = 100 * out["below0"] / N
    # distance-weighted (each segment weight split half/half to its two end points)
    seg = [dist(rows[i], rows[i + 1]) for i in range(N - 1)]
    w = [0.0] * N
    for i, s in enumerate(seg):
        w[i] += s / 2
        w[i + 1] += s / 2
    out["below0_dist_pct"] = 100 * sum(w[i] for i in range(N) if bed[i] < 0) / sum(w)
    for f in (0.9, 0.8):
        out[f"below0_pct_H{f}"] = 100 * sum((r["z"] - f * r["h"]) < 0 for r in rows) / N
    # 3. extremes
    imax = max(range(N), key=lambda i: rows[i]["h"])
    imin = min(range(N), key=lambda i: bed[i])
    out["Hmax"] = (rows[imax]["h"], rows[imax]["id"], round(bed[imax], 1))
    out["n_H_gt_324.5"] = sum(r["h"] > 324.5 for r in rows)
    out["bedmin"] = (round(bed[imin], 1), rows[imin]["id"], rows[imin]["h"])
    out["n_bed_lt_-158.5"] = sum(b < -158.5 for b in bed)
    # 4. length
    out["length_m"] = sum(seg)
    jmax = max(range(N - 1), key=lambda i: seg[i])
    out["max_step"] = (round(seg[jmax], 2), rows[jmax]["id"], rows[jmax + 1]["id"])
    out["length_minus_max_step"] = sum(seg) - seg[jmax]
    # legs
    t = turn_index(rows)
    if leg1_end_id is not None:
        t = [r["id"] for r in rows].index(leg1_end_id)
    out["turn"] = (t, rows[t]["id"])
    leg1, leg2 = rows[: t + 1], rows[t + 1:]
    for name, L in (("leg1", leg1), ("leg2", leg2)):
        b = [r["z"] - r["h"] for r in L]
        out[name] = dict(n=len(L), id0=L[0]["id"], id1=L[-1]["id"],
                         below0_pct=100 * sum(x < 0 for x in b) / len(L),
                         length=sum(dist(L[i], L[i + 1]) for i in range(len(L) - 1)))
    # 5. missing IDs
    ids = [r["id"] for r in rows]
    full = set(range(1, max(ids) + 1))
    miss = sorted(full - set(ids))
    out["missing"] = miss
    out["missing_in_leg1_range"] = [m for m in miss if m < leg1[-1]["id"]]
    out["missing_in_leg2_range"] = [m for m in miss if m > leg2[0]["id"]]
    out["missing_gaps"] = [miss[i + 1] - miss[i] for i in range(len(miss) - 1)]
    out["dup_ids"] = len(ids) - len(set(ids))
    out["monotone_ids"] = all(ids[i] < ids[i + 1] for i in range(N - 1))
    # 6. co-located pairs (nearest leg2 point for each leg1 point, <= 5 m)
    def pairs(A, B, rmax):
        res = []
        for a in A:
            bb = min(B, key=lambda b: dist(a, b))
            d = dist(a, bb)
            if d <= rmax:
                res.append((a, bb, d))
        return res
    for rmax in (5.0, 0.25):
        P = pairs(leg1, leg2, rmax)
        if not P:
            out[f"pairs_{rmax}"] = dict(n=0)
            continue
        dh = [b["h"] - a["h"] for a, b, d in P]
        dz = [b["z"] - a["z"] for a, b, d in P]
        exceed10 = sum(abs(b["h"] - a["h"]) > 0.1 * max(a["h"], b["h"]) for a, b, d in P)
        exceed10_min = sum(abs(b["h"] - a["h"]) > 0.1 * min(a["h"], b["h"]) for a, b, d in P)
        out[f"pairs_{rmax}"] = dict(
            n=len(P), dH_mean=sum(dh) / len(dh), dH_rmse=math.sqrt(sum(x * x for x in dh) / len(dh)),
            dH_min=min(dh), dz_mean=sum(dz) / len(dz), dz_rmse=math.sqrt(sum(x * x for x in dz) / len(dz)),
            exceed10_of_max=exceed10, exceed10_of_min=exceed10_min,
            leg1_ids=(P[0][0]["id"], P[-1][0]["id"]))
    P = pairs(leg2, leg1, 5.0)
    out["pairs_rev_5"] = len(P)
    out["lag"] = lag_scan(leg1, leg2)
    # closest single pair
    best = None
    for a in leg1:
        for b in leg2:
            d = dist(a, b)
            if best is None or d < best[2]:
                best = (a, b, d)
    a, b, d = best
    out["closest_pair"] = dict(id1=a["id"], id2=b["id"], d=round(d, 3), z=(a["z"], b["z"]), h=(a["h"], b["h"]))
    if verbose:
        for k, v in out.items():
            if k == "missing_gaps":
                v = sorted(set(v))
            print(f"{k}: {v}")
    return out


def synthetic():
    """Synthetic out-and-back track with known answers."""
    rows = []
    start = datetime.date(2016, 4, 1)
    k = 0
    idn = 0
    # leg1: 0..1000 m east, 1 m spacing; leg2 back west, offset 1 m north, H +30 m
    for x in range(0, 1001):
        idn += 1
        if idn in (5, 50):        # known missing IDs
            idn += 1
        h = 100.0 + 0.1 * x       # bed = z - h; z = 150
        rows.append(dict(id=idn, date=(start + datetime.timedelta(days=k)).strftime("%Y-%m"), e=x * 1.0, n=0.0, z=150.0, h=h))
        k += 1
    for x in range(999, -1, -1):
        idn += 1
        h = 100.0 + 0.1 * x + 30.0
        rows.append(dict(id=idn, date=(start + datetime.timedelta(days=k)).strftime("%Y-%m"), e=x * 1.0, n=1.0, z=150.0, h=h))
        k += 1
    return rows


def synthetic_lag(shift=40.0):
    """leg1 east along y=0 with H=f(x); leg2 back along y=1 with H=f(x+shift): expected lag +shift for H, 0 for e."""
    f = lambda x: 150.0 + 100.0 * math.sin(x / 150.0)
    rows = []
    for x in range(0, 1001):
        rows.append(dict(id=len(rows) + 1, date="", e=float(x), n=0.0, z=150.0 + 0.02 * x, h=f(x)))
    for x in range(999, -1, -1):
        rows.append(dict(id=len(rows) + 1, date="", e=float(x), n=1.0, z=150.0 + 0.02 * x, h=f(x + shift)))
    return rows


def controls(path):
    ok = True
    print("== positive control (synthetic) ==")
    s = synthetic()
    o = analyse(s, verbose=False)
    # expected: dates all match; leg1 below0 when 100+0.1x>150 -> x>500 -> 500 rows; leg2 when 130+0.1x>150 -> x>200 -> 799 rows
    exp_below = 500 + 799
    checks = [("date_mismatch", o["date_mismatch"] == 0),
              ("below0", o["below0"] == exp_below),
              ("missing", o["missing"] == [5, 50]),
              ("turn id", o["turn"][0] == 1000),
              # every leg1 point (x=0..1000) has a leg2 point within sqrt(2) m
              ("pairs n", o["pairs_5.0"]["n"] == 1001),
              ("pairs dH", abs(o["pairs_5.0"]["dH_mean"] - 30.0) < 0.06),
              # leg1 1000 m + turn step sqrt(2) + leg2 999 m
              ("length", abs(o["length_m"] - (1999 + math.sqrt(2))) < 1e-6),
              ]
    lg = lag_scan(*(lambda r: (r[:1001], r[1001:]))(synthetic_lag(40.0)))
    checks += [("lag H = +40", lg["h"][0] == 40), ("lag e = 0", lg["e"][0] == 0), ("lag z = 0", lg["z"][0] == 0)]
    lg0 = lag_scan(*(lambda r: (r[:1001], r[1001:]))(synthetic_lag(0.0)))
    checks += [("no-shift control lag H = 0", lg0["h"][0] == 0)]
    for name, c in checks:
        print(name, "PASS" if c else "FAIL")
        ok &= c
    print("== negative controls (error injection on real data) ==")
    _, rows = load(path)
    base = analyse(rows, verbose=False)
    r1 = copy.deepcopy(rows); r1[2000]["date"] = "2016-04"
    c = analyse(r1, verbose=False)["date_mismatch"] == 1
    print("inject wrong date -> detected", "PASS" if c else "FAIL"); ok &= c
    r2 = copy.deepcopy(rows); r2[500]["h"] = base["Hmax"][0] + 50
    o2 = analyse(r2, verbose=False)
    c = o2["Hmax"][1] == rows[500]["id"] and o2["Hmax"][0] != base["Hmax"][0]
    print("inject +50 m thickness -> new max detected", "PASS" if c else "FAIL"); ok &= c
    r3 = copy.deepcopy(rows); del r3[2500]
    o3 = analyse(r3, verbose=False)
    c = len(o3["missing"]) == len(base["missing"]) + 1 and o3["date_mismatch"] > 0
    print("delete one row -> one more missing ID and date chain breaks", "PASS" if c else "FAIL"); ok &= c
    print("ALL CONTROLS", "PASS" if ok else "FAIL")


if __name__ == "__main__":
    if sys.argv[1] == "--controls":
        controls(sys.argv[2])
    else:
        head, rows = load(sys.argv[1])
        print("columns:", head)
        print("== pre-registered split (leg1 ends at row farthest from start) ==")
        analyse(rows)
        print("== sensitivity: leg1 ends at ID 1586, before the 3-point GPS excursion 1587-1589 ==")
        o = analyse(rows, verbose=False, leg1_end_id=1586)
        for k in ("turn", "leg1", "leg2", "pairs_5.0", "pairs_0.25", "pairs_rev_5", "lag"):
            print(f"{k}: {o[k]}")
