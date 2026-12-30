"""Transfer the two fixed Singapore cutoffs to the previous IGRA inventory."""
from collections import defaultdict
from pathlib import Path
from itertools import groupby
import sys

from profiles import MONTHS, MODES, SG, read, write, stations

TARGET = ("2015-12", "2019-12")
RANGES = {"all": "1990-04", "later": "2015-11"}
CUT = {"B": 1.1, "T": 73/30}
EPS = 1e-10
NETWORK_MIN = 5


def frame(raw):
    assert [r["month"] for r in raw] == list(MONTHS)
    result = []
    for x in raw:
        a, b, c = [None if x[k] == "" else float(x[k]) for k in ("u50", "u40", "u30")]
        assert (a is None) == (b is None) == (c is None)
        result.append(dict(month=x["month"], days=int(x["days"]), launches=int(x["launches"]),
                           intermediate=int(x["middle"]), exact=int(x["exact40"]),
                           tight=int(x["tight"]), u50=a, u40=b, u30=c))
    return result


def kind(r):
    if r is None or r["u40"] is None:
        return None
    return int(min(r["u50"], -r["u40"], r["u30"]) > EPS)


def flags(code, raw):
    a = frame(raw)
    phase = ""
    for j, r in enumerate(a):
        m = r["month"]
        ahead = a[j+1] if j+1 < len(a) else None
        valid = r["u40"] is not None
        west = valid and r["u40"] > EPS
        if not west:
            phase = ""
        elif not phase:
            phase = m
        lead = 3 <= j < len(a)-1
        past = j >= 3 and all(x["u40"] is not None for x in a[j-3:j])
        now = west and lead
        issue = now and past
        test = issue and ahead["u40"] is not None
        b = min(r["u50"], r["u30"])-r["u40"] if valid else None
        t = b+(a[j-3]["u40"]-r["u40"])/3 if valid and past else None
        r.update(station=code, phase=phase, target=int(m in TARGET), current=int(now),
                 issue=int(issue), eligible=int(test), triplet=kind(r), next_triplet=kind(ahead),
                 B=b, T=t, b_hit=int(now and b>CUT["B"]+EPS),
                 t_hit=int(issue and t>CUT["T"]+EPS))
    return a


def compact(x):
    if isinstance(x, float):
        return format(x, ".10f").rstrip("0").rstrip(".")
    return "" if x is None else x


def clean(r):
    return {k: compact(x) for k, x in r.items()}


def groups(a):
    """Consecutive flagged months only, ending at every break in eligibility."""
    return [list(g) for val, g in groupby(a, key=lambda r: bool(r["passed"])) if val]


def pooled(mode, cohort, codes, data):
    months = []
    for j, m in enumerate(MONTHS):
        if not 3 <= j < len(MONTHS)-1:
            continue
        allrows = [data[c][j] for c in codes]
        t = dict(mode=mode, cohort=cohort, month=m, target=int(m in TARGET), total=len(codes),
                 available=sum(r["u40"] is not None for r in allrows),
                 already_nonpositive=sum(r["u40"] is not None and r["u40"] <= EPS for r in allrows))
        for key in ("current", "issue", "eligible"):
            chosen = [r for r in allrows if r[key]]
            n = len(chosen)
            t[key] = n
            for score in ("b_hit", "t_hit"):
                if key == "current" and score == "t_hit":
                    continue
                k = sum(r[score] for r in chosen)
                t[key+"_"+score[0]] = k
                t[key+"_"+score[0]+"_vote"] = int(2*k > n) if n >= NETWORK_MIN else ""
            if key == "eligible":
                t["both"] = sum(r["b_hit"]*r["t_hit"] for r in chosen)
                t["local_next"] = sum(r["next_triplet"] for r in chosen)
                t["local_b"] = sum(r["next_triplet"]*r["b_hit"] for r in chosen)
                t["local_t"] = sum(r["next_triplet"]*r["t_hit"] for r in chosen)
        months.append(t)
    return months


def summarize(mode, cohort, dates, rule, field, metric):
    rows = [r for r in dates if r["month"] >= RANGES[rule]]
    key = field+"_"+metric
    times = [r for r in rows if r[field] >= NETWORK_MIN]
    hits = [r for r in times if r[key+"_vote"]]
    run = [dict(month=r["month"], passed=r[key+"_vote"]) for r in rows]
    return dict(mode=mode, cohort=cohort, period=rule, field=field, metric=metric.upper(),
                possible=len(rows), scored=len(times), targets=sum(r["target"] for r in times),
                tp=sum(r["target"] for r in hits), fp=sum(not r["target"] for r in hits),
                non_targets=sum(not r["target"] for r in times),
                ties=sum(2*r[key] == r[field] for r in times),
                spells=len(groups(run)), alerts=" ".join(r["month"] for r in hits),
                dec15=f"{rows_by(rows, TARGET[0])[key]}/{rows_by(rows, TARGET[0])[field]}",
                dec19=f"{rows_by(rows, TARGET[1])[key]}/{rows_by(rows, TARGET[1])[field]}")


def rows_by(rows, date):
    return next(r for r in rows if r["month"] == date)


def evaluate(mode, period, codes, data, metric):
    start = RANGES[period]
    field = metric.lower()+"_hit"
    part = [r for code in codes for r in data[code] if r["month"] >= start and r["eligible"]]
    flagged = [r for r in part if r[field]]
    hit = sum(r["target"] for r in flagged)
    eligible = sum(r["target"] for r in part)
    target_phases = {(c, r["phase"]) for c in codes for r in data[c] if r["target"] and r["phase"]}
    ordinary = {(r["station"], r["phase"]) for r in part}-target_phases
    false_spells = {(r["station"], r["phase"]) for r in flagged} & ordinary
    matched = sum(r["next_triplet"] for r in part)
    local_hits = sum(r["next_triplet"] for r in flagged)
    return dict(mode=mode, period=period, metric=metric, stations=len(codes),
                any_eligible=len({r["station"] for r in part}), total=len(part),
                slots=2*len(codes), eligible_targets=eligible, tp=hit, missed=eligible-hit,
                fp=len(flagged)-hit, non_targets=len(part)-eligible,
                target_with_triplet=sum(r["target"]*r["next_triplet"] for r in part),
                tp_with_triplet=sum(r["target"]*r["next_triplet"] for r in flagged),
                ordinary=len(ordinary), false_phases=len(false_spells), local=matched,
                local_hits=local_hits, local_fp=len(flagged)-local_hits, local_neg=len(part)-matched)


def run(cache, prior, out):
    meta = stations(prior)
    codes = [r["station"] for r in meta]
    outside = [s for s in codes if s != SG]
    inputs = defaultdict(dict)
    for c in codes:
        source = read(cache/(c+".csv"))
        for k, rows in groupby(source, key=lambda t: t["mode"]):
            assert k in MODES and c not in inputs[k]
            inputs[k][c] = list(rows)
    detail, target, alert, runs, phase = [], [], [], [], []
    networks, scores, by_station, fixed, audit = [], [], [], [], []
    write(out/"quality.csv", read(cache/"quality.csv"))
    for mode in MODES:
        data = {c: flags(c, inputs[mode].pop(c)) for c in codes}
        common = [c for c in outside if all(rows_by(data[c], m)["eligible"] for m in TARGET)]
        fixed.extend(dict(mode=mode, station=s, common=int(s in common)) for s in codes)
        for c, records in data.items():
            if mode == "main":
                detail.extend(clean(r) for r in records)
            target.extend(dict(mode=mode, **clean(r)) for r in records if r["target"])
            alert.extend(dict(mode=mode, **clean(r)) for r in records if r["b_hit"] or r["t_hit"])
            if mode == "ends":
                assert not any(r["b_hit"] for r in records)
            for field in ("b_hit", "t_hit"):
                for r in records:
                    r["passed"] = r["eligible"] and r[field]
                for a in groups(records):
                    runs.append(dict(mode=mode, station=c, metric=field[0].upper(),
                                     start=a[0]["month"], end=a[-1]["month"], size=len(a),
                                     overlap=sum(r["target"] for r in a)))
                for r in records:
                    del r["passed"]
            if mode == "main":
                for key, block in groupby(records, key=lambda r: r["phase"]):
                    if not key:
                        continue
                    a = list(block)
                    keep = [r for r in a if r["eligible"]]
                    phase.append(dict(station=c, start=key, end=a[-1]["month"], length=len(a),
                                      covers_target=sum(r["target"] for r in a), n=len(keep),
                                      B=sum(r["b_hit"] for r in keep), T=sum(r["t_hit"] for r in keep)))
        for cohort, pool in (("external", outside), ("both_dec", common)):
            net = pooled(mode, cohort, pool, data)
            networks += net
            for period in RANGES:
                for field in ("current", "issue", "eligible"):
                    for metric in ("b", "t"):
                        if field == "current" and metric == "t":
                            continue
                        result = summarize(mode, cohort, net, period, field, metric)
                        scores.append(result)
                        if mode == "main" and field == "eligible":
                            print(result)
        for period in RANGES:
            for metric in ("B", "T"):
                for name, pool in (("external", outside), ("both_dec", common), ("singapore", [SG])):
                    by_station.append(dict(cohort=name, **evaluate(mode, period, pool, data, metric)))
        for m in TARGET:
            for name, pool in (("external", outside), ("both_dec", common)):
                part = [rows_by(data[c], m) for c in pool]
                n = len(part)
                outcomes = [rows_by(data[c], str(int(m[:4])+1)+"-01") for c in pool]
                audit.append(dict(mode=mode, cohort=name, date=m, total=n,
                                  unavailable=sum(r["u40"] is None for r in part),
                                  nonwest=sum(r["u40"] is not None and r["u40"] <= EPS for r in part),
                                  incomplete_past=sum(r["current"]-r["issue"] for r in part),
                                  incomplete_next=sum(r["issue"]-r["eligible"] for r in part),
                                  eligible=sum(r["eligible"] for r in part),
                                  next_valid=sum(r["u40"] is not None for r in outcomes),
                                  next_pattern=sum(r["triplet"] == 1 for r in outcomes)))
                assert sum(audit[-1][k] for k in ("unavailable", "nonwest", "incomplete_past",
                                                   "incomplete_next", "eligible")) == n
    for name, rows in (("primary", detail), ("targets", target), ("flags", alert),
                       ("runs", runs), ("segments", phase), ("networks", networks),
                       ("skills", scores), ("stations", by_station), ("pools", fixed), ("coverage", audit)):
        write(out/(name+".csv"), rows)
        print(name, len(rows), (out/(name+".csv")).stat().st_size)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    run(*map(Path, sys.argv[1:4]))
