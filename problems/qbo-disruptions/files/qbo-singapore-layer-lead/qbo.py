"""One-step QBO warning audit for the KIT v30 archive (Python 3.9+, stdlib).
Source: https://zenodo.org/records/22238623, published under CC0 1.0.
Usage: python qbo.py <input_directory> [--out <new_output_directory>]
Provide the original qbo.dat and singapore.dat in the input directory.
"""
import argparse
from collections import Counter
import csv
from hashlib import sha256
from itertools import groupby
from pathlib import Path


def month(year, num=1):
    return (year-1953)*12+num-1


def date(t):
    return f"{1953+t//12:04d}-{t%12+1:02d}"


LEVELS = [70, 50, 40, 30, 20, 15, 10]
FINE = [50, 45, 40, 35, 30]
MAIN = range(month(1990), month(2026))
EARLY = range(month(1953), month(1990))
WINDOWS = [range(month(y-1, 12), month(y, 6)) for y in (2016, 2020)]
CUTOFF = month(2015, 10)
SCORES = ("B", "T", "core", "core_trend")
HASH = {"qbo.dat": "8451e1df413f2ce45252b3a1a6fe7e025bf75efb325610b3d4d70421fda0e139",
        "singapore.dat": "6ac0dd99228650f21d407d1472e2d711561faf213e4f294153b6bc1c90b1deb6"}


def lines(folder, name):
    raw = (folder/name).read_bytes()
    if sha256(raw).hexdigest() != HASH[name]:
        raise ValueError(f"{name}: expected original Zenodo v30 bytes")
    return raw.decode("ascii").splitlines()


def read(folder):
    q, fine, site, flags = {}, {}, {}, {}
    for t, raw in enumerate(lines(folder, "qbo.dat")[9:]):
        line = raw.ljust(60)
        yy = (1953+t//12) % 100
        assert line[6:10] == f"{yy:02d}{t%12+1:02d}"
        site[t] = int(line[:5])
        q[t], flags[t] = {}, {}
        for j, p in enumerate(LEVELS):
            value = line[11+7*j:16+7*j].strip()
            flag = line[17+7*j]
            assert flag in " 0123456789"
            flags[t][p] = flag.strip()
            if value and abs(int(value)) < 999:
                q[t][p] = int(value)
    assert len(q) == 884 and {site[t] for t in MAIN} == {48698}
    for row in lines(folder, "singapore.dat")[3:]:
        bits = row.split()
        if not bits or bits[0] == "hPa":
            continue
        if len(bits) == 1:
            year = int(bits[0])
        elif 1990 <= year <= 2025:
            p = int(bits[0])
            assert len(bits) == 13
            for index, value in enumerate(bits[1:]):
                t = month(year, index+1)
                assert p not in fine.setdefault(t, {})
                if abs(int(value)) < 999:
                    fine[t][p] = int(value)
    assert all(set(FINE + LEVELS) <= set(fine[t]) for t in MAIN)
    return q, fine, site, flags


def mask(q, flags):
    return {t: {p: value for p, value in profile.items() if not flags[t][p]}
            for t, profile in q.items()}


def runs(domain, rule):
    return [list(items) for hit, items in groupby(domain, rule) if hit]


def span(run):
    return date(run[0]) + (".." + date(run[-1]) if len(run) > 1 else "")


def margin(q, t):
    if all(p in q[t] for p in (50, 40, 30)):
        return min(q[t][50], -q[t][40], q[t][30])
    return None


def detection(q, domain, threshold=0, duration=1):
    def hit(t):
        j = margin(q, t)
        return j is not None and j > threshold
    episodes = [r for r in runs(domain, hit) if len(r) >= duration]
    found = [any(set(r).intersection(w) for r in episodes) for w in WINDOWS]
    other = [r for r in episodes if not any(set(r).intersection(w) for w in WINDOWS)]
    return episodes, found, other


def alert_scores(q, site, domain, lead=1):
    # Input is in tenths of m/s. Score numerators are in 1/30 m/s so that
    # strict inequalities, ranks and ties have no floating-point ambiguity.
    out = {}
    for t in domain:
        if t-3 not in domain or t+lead not in domain:
            continue
        if len({site[s] for s in range(t-3, t+lead+1)}) != 1:
            continue
        if not (all(p in q[t] for p in (50, 40, 30)) and 40 in q[t-3] and 40 in q[t+lead]):
            continue
        a, v, b = (q[t][p] for p in (50, 40, 30))
        if v <= 0:
            continue
        inc = q[t-3][40]-v
        B = 3*(min(a, b)-v)
        out[t] = dict(B=B, T=B+inc, core=-3*v, core_trend=-3*v+inc)
    return out


def targets(q, lead=1):
    # The window selects a transition as an outcome. No future wind is in a score.
    return [next((t-lead for t in w if q[t-1].get(40,0)>0 and q[t].get(40,0)<0), None)
            for w in WINDOWS]


def evaluate(alerts, eligible, cases, blocks):
    alerts = set(alerts)
    eligible = set(eligible)
    assert alerts <= eligible
    relevant = [r for r in blocks if set(r) & eligible]
    normal = [r for r in relevant if not set(r).intersection(cases)]
    hit = sum(c in alerts for c in cases)
    wrong = sorted(alerts-set(cases))
    fp = [span(r) for r in normal if set(r) & alerts]
    mistimed = [d for d in wrong if any(d in r and set(r).intersection(cases) for r in relevant)]
    return dict(hits=hit, missed=len(cases)-hit, false_months=len(wrong),
                negative_months=len(eligible-set(cases)), false_runs=len(fp),
                normal_runs=len(normal), wrong_dates=" ".join(map(date, wrong)),
                false_intervals=" ".join(fp), wrong_in_cases=" ".join(map(date, mistimed)))


def matched(q, t, case):
    delta = abs(t % 12-case % 12)
    season = min(delta, 12-delta)
    core = q[t][40]-q[case][40]
    shear = q[t][30]-q[t][50]-(q[case][30]-q[case][50])
    # Squared distance multiplied by 10000, working in tenths of m/s.
    return (50*season)**2 + (2*core)**2 + shear**2


def nearest(q, scores, phases, cases):
    rows = []
    for case in cases:
        ranked = []
        for run in phases:
            if set(run).intersection(cases):
                continue
            candidates = [(matched(q, t, case), t) for t in run if t in scores]
            if candidates:
                ranked.append(min(candidates))
        for rank, (dist, t) in enumerate(sorted(ranked), 1):
            rows.append(dict(case=date(case), rank=rank, control=date(t),
                             squared_distance_x10000=dist,
                             u40_tenths=q[t][40], shear_tenths=q[t][30]-q[t][50],
                             B_30=scores[t]["B"], T_30=scores[t]["T"],
                             next_u40_tenths=q[t+1][40]))
    return rows

def score_experiment(q, site):
    scores = alert_scores(q, site, MAIN)
    cases = targets(q)
    assert all(c in scores for c in cases)
    phases = runs(MAIN, lambda t: q[t].get(40, 0) > 0)
    complete = [r for r in phases if r[0] > MAIN.start and r[-1] < MAIN.stop-1
                and q[r[0]-1].get(40,1) <= 0 and q[r[-1]+1].get(40,1) <= 0]
    # These exclusions are empty for the study years.
    assert phases == complete
    normal = [r for r in complete if not set(r).intersection(cases)]
    print("month counts", len(MAIN), len(scores), "west spells", len(phases),
          "cases", [date(t) for t in cases])
    tests, folds, frozen = [], [], {}
    for key in SCORES:
        def record(label, alerts, valid, cutoff=""):
            row = dict(score=key, rule=label, cutoff_30=cutoff,
                       **evaluate(alerts, valid, cases, phases))
            tests.append(row)
            print(key, label, cutoff, "hits / false months / negative months / false phases / normal phases",
                  *(row[k] for k in ["hits","false_months","negative_months","false_runs","normal_runs"]),
                  row["wrong_dates"])
        values = {t: v[key] for t, v in scores.items()}
        record("gt_zero", [t for t in values if values[t] > 0], values, 0)
        lower_hit = min(values[t] for t in cases)
        record("ge_weaker_hit", [t for t in values if values[t] >= lower_hit], values, lower_hit)
        cut = max(v for t, v in values.items() if t <= CUTOFF)
        frozen[key] = cut
        test = [t for t in values if t > CUTOFF]
        record("gt_frozen", [t for t in test if values[t] > cut], test, cut)
        alerts = []
        for run in complete:
            training = [t for r in normal if r != run for t in r if t in scores]
            limit = max(values[t] for t in training)
            active = [t for t in run if t in scores]
            raised = [t for t in active if values[t] > limit]
            alerts.extend(raised)
            folds.append(dict(score=key, west_spell=span(run), target=int(run not in normal),
                              eligible=len(active), train_max_30=limit, test_max_30=max(values[t] for t in active),
                              alerts=" ".join(map(date, raised)), hits=len(set(raised).intersection(cases))))
        record("gt_other_normal_spells", alerts, values)
    return scores, cases, phases, frozen, tests, folds


def monthly(q, fine, scores, cases, phases, frozen):
    rows = []
    for t in MAIN:
        j = margin(q, t)
        row = dict(month=date(t), **{f"U{p}_10": q[t][p] if p in q[t] else fine[t][p] for p in FINE},
                   fine30_10=fine[t][30], J_10=j, sign=int(j > 0), strong=int(j > 20),
                   phase=next((span(r) for r in phases if t in r), ""),
                   eligible=int(t in scores), target_alert=int(t in cases),
                   target_reversal=int(t-1 in cases))
        for key in SCORES:
            row[key+"_30"] = scores[t][key] if t in scores else ""
            row[key+"_frozen"] = int(scores[t][key] > frozen[key]) if t in scores and t > CUTOFF else ""
        rows.append(row)
    return rows


def full_cycles(phases, scores, cases):
    # Exploratory second block definition. West onset through one month
    # before the next west onset, omitting the incomplete terminal cycle.
    cycles = [range(a[0], b[0]) for a, b in zip(phases, phases[1:])]
    kept = [t for r in cycles for t in r if t in scores]
    later = [r for r in cycles if not set(r).intersection(cases)]
    output = []
    for key in SCORES:
        alarms = []
        for test in cycles:
            train = [t for r in later if r != test for t in r if t in scores
                     and not any(j in test for j in range(t-3, t+2))]
            limit = max(scores[t][key] for t in train)
            valid = [t for t in test if t in scores]
            raised = [t for t in valid if scores[t][key] > limit]
            alarms.extend(raised)
            output.append(dict(score=key, cycle=span(test), eligible=len(valid),
                               train_count=len(train), train_max_30=limit,
                               alerts=" ".join(map(date, raised)),
                               hits=len(set(raised).intersection(cases))))
        print("whole cycle", key, evaluate(alarms, kept, cases, cycles))
    return output


def inspect_levels(fine):
    out = []
    for centers, mode in [((40,), "one"), ((35,), "one"), ((45,), "one"),
                          ((45,40,35), "any"), ((45,40,35), "all")]:
        def size(t):
            mid = [fine[t][p] for p in centers]
            return min(fine[t][50], fine[t][30], -(max(mid) if mode=="all" else min(mid)))
        for threshold in [0,20]:
            episodes = runs(MAIN, lambda t: size(t) > threshold)
            out.append(dict(centers=" ".join(map(str,centers)), rule=mode,
                            strict_threshold_10=threshold, episodes=" ".join(map(span, episodes))))
    return out


def early_table(raw, q, site, flags, frozen):
    early = alert_scores(raw, site, EARLY)
    strict = alert_scores(q, site, EARLY)
    return [dict(month=date(t), station=site[t], filtered=int(t in strict),
                 N50=flags[t][50], N40=flags[t][40], N30=flags[t][30],
                 N40_lag3=flags[t-3][40], N40_lead1=flags[t+1][40],
                 B_30=early[t]["B"], T_30=early[t]["T"],
                 B_alert=int(early[t]["B"]>frozen["B"]), T_alert=int(early[t]["T"]>frozen["T"]))
            for t in early]


def save(folder, name, data):
    with (folder/name).open("x", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, list(data[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def checks():
    # A zero side fails the strict sign test. Exactly 2 m/s is not above 2.
    a = {0: {50:30,40:-20,30:64}, 1:{50:30,40:-33,30:21},
         2: {50:0,40:-45,30:40}, 3:{50:40,40:-50,30:33}}
    assert detection(a, range(4))[0] == [[0,1], [3]]
    assert detection(a, range(4), 20)[0] == [[1], [3]]
    assert detection(a, range(4), 0, 2)[0] == [[0,1]]
    del a[1][40]
    assert not detection(a, range(4), 0, 2)[0]
    # Current core 6 m/s, shoulders 5 and 7, core fell by 6 over three months.
    v = {i:{50:50,40:60,30:70} for i in range(5)}
    station = {i:1 for i in range(5)}
    v[0][40] = 120
    assert alert_scores(v, station, range(5))[3] == dict(B=-30, T=30, core=-180, core_trend=-120)
    v[4][40] = -200
    assert alert_scores(v, station, range(5))[3]["T"] == 30
    v[3][40] = 0
    assert not alert_scores(v, station, range(5))


def run(folder, out):
    checks()
    raw, fine, site, flags = read(folder)
    q = mask(raw, flags)
    assert all(len(q[t]) == 7 for t in MAIN)
    assert alert_scores(raw, site, MAIN) == alert_scores(q, site, MAIN)
    diffs = [(date(t), p, raw[t][p], fine[t][p]) for t in MAIN for p in LEVELS if raw[t][p] != fine[t][p]]
    print("shared-level discrepancies in tenths", diffs)
    for threshold, length in [(0,1), (20,1), (0,2)]:
        events, hits, other = detection(q, MAIN, threshold, length)
        print("episodes", threshold, length, list(map(span, events)), hits, "other", list(map(span, other)))
        assert detection(fine, MAIN, threshold, length) == (events, hits, other)
    for w in WINDOWS:
        for length in range(1, 4):
            best = max(min(margin(q,s) for s in range(t,t+length)) for t in w if t+length-1 in w)
            print("largest min margin in tenths", date(w[0]), length, best)
    scores, cases, phases, frozen, tests, folds = score_experiment(q, site)
    assert scores == alert_scores(fine, site, MAIN)
    profiles = monthly(q, fine, scores, cases, phases, frozen)
    controls = nearest(q, scores, phases, cases)
    extra = full_cycles(phases, scores, cases)
    heights = inspect_levels(fine)
    earlier = early_table(raw, q, site, flags, frozen)
    print("closest controls", [r for r in controls if r["rank"] <= 3])
    for key in ("B", "T"):
        best = max((r[key], date(t)) for t,r in scores.items() if t not in cases)
        print(key, "max non-target", best, "targets", [scores[t][key] for t in cases])
    for label, series in [("filtered", q), ("including flags", raw)]:
        early = alert_scores(series, site, EARLY)
        print("earlier months", label, len(early), "stations", dict(Counter(site[t] for t in early)),
              "sign episodes", list(map(span, detection(series, EARLY)[0])))
        for key in ("B","T"):
            dates = [date(t) for t in early if early[t][key] > frozen[key]]
            print(key, "early", max((v[key],date(t)) for t,v in early.items()), "alerts", dates)
    # Keep precisely the same score and cutoff when shifting the alert date.
    for key in ("B", "T"):
        early_lead = alert_scores(q, site, MAIN, lead=2)
        later = [t for t in early_lead if t>CUTOFF]
        alarms = [t for t in later if early_lead[t][key] > frozen[key]]
        print("two steps", key, evaluate(alarms, later, targets(q,2), phases))
    if out:
        out.mkdir()
        for name, rows in [("months.csv",profiles), ("scores.csv",tests),
                           ("folds.csv",folds), ("controls.csv",controls),
                           ("cycles.csv",extra), ("levels.csv",heights),
                           ("earlier.csv",earlier)]:
            save(out, name, rows)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("folder", type=Path)
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    if not __debug__:
        ap.error("Run without -O")
    run(args.folder, args.out)
