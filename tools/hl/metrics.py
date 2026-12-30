"""Finite-batch HL comparisons. Preserve rationals through all decisions."""
from collections import defaultdict
from fractions import Fraction
from math import ceil

from .schema import number


def scalar(data, truth, name):
    groups = defaultdict(list)
    for cid, (group, _, scores) in data.items():
        v = scores[name]
        lo, hi = truth[cid]
        groups[group].append((max(0, lo - v, v - hi), max(v - lo, hi - v), cid))
    bounds = {}
    for group, rows in groups.items():
        upper, worst = max((hi, cid) for _, hi, cid in rows)
        bounds[group] = dict(n=len(rows), low=max(r[0] for r in rows), high=upper, worst=worst)
    return dict(groups=bounds, low=max(r["low"] for r in bounds.values()),
                high=max(r["high"] for r in bounds.values()))


def mean(values):
    return sum(values) / len(values)


def rank(data, truth, name, spec, paired):
    pools = defaultdict(list)
    for cid, (group, pool, _) in data.items():
        pools[group, pool].append(cid)
    rows, losses = [], []
    groups = defaultdict(list)
    energy = lambda cid: truth[cid][0]
    for (group, pool), ids in sorted(pools.items()):
        ids.sort(key=lambda cid: (data[cid][2][name], cid))
        k = ceil(len(ids) * number(spec["budget"], rational=True))
        selected = ids[:k]
        row = dict(group=group, pool=pool, n=len(ids), selected=selected)
        rows.append(row)
        if paired:
            row["classes"] = {}
            for label in ("0", "1"):
                ref = [cid for cid in ids if truth[cid][1] == label]
                got = [cid for cid in selected if truth[cid][1] == label]
                loss = min(map(energy, got)) - min(map(energy, ref)) if got else None
                state = "present" if got else "missed" if ref else "absent"
                row["classes"][label] = dict(state=state, regret=loss)
                losses.append(loss)
        else:
            best = min(map(energy, ids))
            regret = min(map(energy, selected)) - best
            limit = best + number(spec["near"])
            near = {cid for cid in ids if energy(cid) <= limit}
            row.update(regret=regret, near_recall=Fraction(len(near.intersection(selected)), len(near)),
                       best=min(cid for cid in ids if energy(cid) == best))
            groups[group].append(regret)
            losses.append(regret)
    result = dict(pools=rows, selected=sum(len(row["selected"]) for row in rows))
    if paired:
        worst = None if None in losses else max(losses)
        result.update(worst=worst, eligible=worst is not None and worst <= number(spec["max_pool"]),
                      missing=losses.count(None))
    else:
        result.update(worst=max(losses), hits=losses.count(0), mean=mean([mean(v) for v in groups.values()]))
    return result


def display(value):
    if isinstance(value, Fraction):
        return float(value)
    if isinstance(value, dict):
        return {k: display(v) for k, v in value.items()}
    if isinstance(value, list):
        return [display(v) for v in value]
    return value


def compare(doc, data, truth, spec):
    task = doc["task"]
    results = {}
    for law in doc["models"]:
        name = law["id"]
        result = (scalar(data, truth, name) if task == "scalar"
                  else rank(data, truth, name, spec, task == "paired"))
        results[name] = dict(bytes=len(law["hex"]) // 2, **result)
    a, b = results[doc["candidate"]], results[doc["baseline"]]
    if task == "scalar":
        passed = all(a["groups"][g]["high"] < b["groups"][g]["low"] for g in a["groups"])
    elif task == "paired":
        passed = a["eligible"]
    else:
        passed = a["mean"] < b["mean"] and a["worst"] <= number(spec["max_pool"])

    def dominates(x, y):
        if task == "scalar":
            return x["bytes"] <= y["bytes"] and x["high"] < y["low"]
        axes = ("bytes", "mean", "worst") if task == "shortlist" else ("bytes", "worst")
        return all(x[k] <= y[k] for k in axes) and any(x[k] < y[k] for k in axes)

    eligible = {name: r for name, r in results.items() if r.get("eligible", True)}
    frontier = [name for name, r in eligible.items() if not any(dominates(v, r) for v in eligible.values())]
    return dict(**spec, criterion_met=passed, frontier=frontier, results=display(results))
