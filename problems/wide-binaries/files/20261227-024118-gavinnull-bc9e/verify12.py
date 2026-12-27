"""Independent check of the 12 cross-release conflict pairs in wide-rv-epochs.
GavinNull with Claude Opus 5.5, CC BY 4.0. Does not import the author's code.

usage: python verify12.py EPOCH_CSV SINGLE_CSV OLD_CSV SAMPLE_CSV
EPOCH_CSV: DataLink EPOCH_PARAMETERS_RVS_SINGLE (Gaia DR4, VALID_DATA=false) for the 24 stars.
SINGLE_CSV: gaiadr4.all_source_rvs; OLD_CSV: gaiadr3.gaia_source (source_id, radial_velocity, error).
"""
import csv
import json
import os
import sys
from fractions import Fraction as Fr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import bounds, load_sample  # noqa: E402

ROWS = [245536, 414025, 447338, 584699, 731066, 758072, 830447, 1002304, 1077337, 1469460, 1550902, 1640132]
OUTLIER = {"1", "4", "5", "6", "9", "11", "13", "15"}
ep_csv, single_csv, old_csv, sample_csv = sys.argv[1:5]
sample = load_sample(sample_csv)
rd = lambda p: {int(r["source_id"]): r for r in csv.DictReader(open(p, encoding="utf-8-sig"))}
single, old = rd(single_csv), rd(old_csv)
ep = {}
for r in csv.DictReader(open(ep_csv, encoding="utf-8-sig")):
    ep.setdefault(int(r["source_id"]), []).append(r)
ok = lambda r: r["rv_validity_flag"] == "true" and r["radial_velocity"] != "" and float(r["radial_velocity_error"]) > 0
bit = lambda r, b: (int(r["rv_invalid_reason"] or 0) >> b) & 1
B = Fr(1, 2)


def kmin(v, p, D=None):
    """least k with a common point of x_i +- (k s_i + p) (and [-D, D] if given); None if no data."""
    if not v:
        return None
    E = [(x, s, p) for x, s in v] + ([(Fr(0), Fr(0), D)] if D is not None else [])
    return max([Fr(0)] + [(abs(E[i][0] - E[j][0]) - E[i][2] - E[j][2]) / (E[i][1] + E[j][1])
                          for i in range(len(E)) for j in range(i + 1, len(E)) if E[i][1] + E[j][1] > 0])


def drops(v, k, p):
    ev = sorted([(x - k * s - p, 0) for x, s in v] + [(x + k * s + p, 1) for x, s in v])
    best = cur = 0
    for _, t in ev:
        cur += 1 if t == 0 else -1
        best = max(best, cur)
    return len(v) - best


res, tot = {}, {"flag": [0, 0, 0, 0], "other": [0, 0, 0, 0], "pair": [0, 0, 0, 0]}
kept_incompat = {"flag": [], "pair": []}
for row in ROWS:
    s = sample[row]
    ids = (int(s["source_id1"]), int(s["source_id2"]))
    mb = bounds(s)
    # cross-release contrast with DR4 single-star values
    c, H, side = {}, {}, []
    for tag, tab, key in (("3", old, "radial_velocity"), ("4", single, "radial_velocity_single")):
        a = [Fr(tab[i][key]) for i in ids]
        e = [Fr(tab[i][key + "_error"]) for i in ids]
        c[tag] = a[1] - a[0]
        H[tag] = {k: k * (e[0] + e[1]) + 2 * B for k in (3, 5)}
    for n, i in enumerate(ids, 1):
        a3, e3 = Fr(old[i]["radial_velocity"]), Fr(old[i]["radial_velocity_error"])
        a4, e4 = Fr(single[i]["radial_velocity_single"]), Fr(single[i]["radial_velocity_single_error"])
        if abs(a3 - a4) > 3 * (e3 + e4) + 2 * B:
            side.append(n)
    J = Fr(str(mb["J_r"]))
    slack = {k: float(abs(c["3"] - c["4"]) - H["3"][k] - H["4"][k] - J) for k in (3, 5)}
    r = dict(side=side, slack3=round(slack[3], 6), slack5=round(slack[5], 6), c3=float(c["3"]), c4=float(c["4"]))
    for n, i in enumerate(ids, 1):
        recs = ep[i]
        v = [(Fr(x["radial_velocity"]), Fr(x["radial_velocity_error"])) for x in recs if ok(x)]
        vk = [(Fr(x["radial_velocity"]), Fr(x["radial_velocity_error"])) for x in recs if ok(x) and x["outlier_status"] not in OUTLIER]
        p = B + Fr(str(mb[f"J{n}_r"]))
        km, kk = kmin(v, p), kmin(vk, p)
        r[f"star{n}"] = dict(records=len(recs), valid=len(v), bit9=sum(bit(x, 9) for x in recs),
                             kmin=None if km is None else round(float(km), 7),
                             drop5=None if not v else drops(v, 5, p), kept=len(vk),
                             kept_kmin=None if kk is None else round(float(kk), 7))
        grp = "flag" if side == [n] else "other"
        t = tot[grp]
        t[0] += len(v); t[1] += len(recs); t[2] += bool(v); t[3] += km is not None and km > 5
        if grp == "flag" and v:
            kept_incompat["flag"].append((row, kk is not None and kk > 5))
    t1 = {float(x["obs_time_rv"]): x for x in ep[ids[1]]}
    common = [(a, t1[t]) for a in ep[ids[0]] for t in t1 if abs(float(a["obs_time_rv"]) - t) < 1e-4]
    m = [(a, b) for a, b in common if ok(a) and ok(b)]
    d = [(Fr(b["radial_velocity"]) - Fr(a["radial_velocity"]), Fr(a["radial_velocity_error"]) + Fr(b["radial_velocity_error"]))
         for a, b in m]
    dk = [(Fr(b["radial_velocity"]) - Fr(a["radial_velocity"]), Fr(a["radial_velocity_error"]) + Fr(b["radial_velocity_error"]))
          for a, b in m if a["outlier_status"] not in OUTLIER and b["outlier_status"] not in OUTLIER]
    Dg = Fr(str(mb["D_r"]))
    kp, kpk = kmin(d, 2 * B + J, Dg), kmin(dk, 2 * B + J, Dg)
    r["pair"] = dict(common=len(common), matched=len(m), kmin_with_D=None if kp is None else round(float(kp), 7),
                     kept=len(dk), kept_kmin_with_D=None if kpk is None else round(float(kpk), 7),
                     D=mb["D_r"], J=mb["J_r"])
    t = tot["pair"]
    t[0] += len(m); t[1] += len(common); t[2] += bool(m); t[3] += kp is not None and kp > 5
    if m:
        kept_incompat["pair"].append((row, kpk is not None and kpk > 5))
    res[row] = r
print(json.dumps(dict(rows=res, totals_valid_all_nonzero_incompat5=tot, after_outlier_removal_incompat5=kept_incompat),
                 indent=1))
