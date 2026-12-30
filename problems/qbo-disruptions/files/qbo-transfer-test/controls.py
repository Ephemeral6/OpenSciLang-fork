"""Controls and checks on station selection, network size and monotone rules."""
from pathlib import Path
from collections import defaultdict
from decimal import Decimal
import sys

from profiles import SG, MONTHS, MODES, average, interp, layer, wind, read, write
from transfer import EPS, TARGET, RANGES, flags


def artificial():
    for angle, value in [(0, 0), (90, -5), (180, 0), (270, 5), (360, 0)]:
        assert abs(wind(angle, 50)-value) < EPS
    assert layer({3000:(90, 20)}) is None
    # 4000 is midway in log pressure between 3200 and 5000.
    a = layer({3000:(90, 60), 3200:(90, 20), 5000:(270, 60)})
    assert abs(a[1]-2) < EPS and a[3] == 1800
    assert layer({3000:(90, 60), 4000:(90, 20), 5000:(270, 60)}) == (6, -2, -6, 0)
    assert abs(interp(4000, 3., 4000, 3.)-3) < EPS
    # Equal day weights are different from equal report weights.
    toy = {(i, 0):(2, 4, 6, 2000) for i in range(1, 11)}
    toy[1, 12] = (2, -8, 6, 0)
    assert abs(average(toy, "main")["u40"]-3.4) < EPS
    assert average(toy, "paired")["days"] == 1 and average(toy, "tight")["u40"] == ""
    assert average(toy, "days15")["u40"] == ""
    # Construct a score exactly at both strict cutoffs, then a small change.
    def t(raw):
        return dict(month=raw, days=15, launches=15, middle=15, exact40=0, tight=15,
                    u50="2.1", u40="1", u30="2.1")
    raw = [t(m) for m in MONTHS]
    raw[0]["u40"] = "5"
    rule = flags("test", raw)
    assert rule[3]["eligible"] and not rule[3]["b_hit"] and not rule[3]["t_hit"]
    raw[3]["u30"] = raw[3]["u50"] = "2.1001"
    rule = flags("test", raw)
    assert rule[3]["b_hit"] and rule[3]["t_hit"]
    for k in ("u30", "u40", "u50"):
        raw[4][k] = ""
    rule = flags("test", raw)
    assert rule[3]["issue"] and not rule[3]["eligible"]
    assert not rule[6]["issue"] and rule[6]["current"]
    print("synthetic checks passed")


def quorum(folder):
    results = []
    net = read(folder/"networks.csv")
    for cohort in ("external", "both_dec"):
        for mode in MODES:
            part = [r for r in net if r["mode"] == mode and r["cohort"] == cohort]
            for rule, start in RANGES.items():
                for need in range(1, 11):
                    rows = [r for r in part if r["month"] >= start and int(r["eligible"]) >= need]
                    for metric in ["b", "t"]:
                        hits = [r["month"] for r in rows if 2*int(r["eligible_"+metric]) > int(r["eligible"])]
                        results.append(dict(mode=mode, cohort=cohort, period=rule, minimum=need,
                                            metric=metric.upper(), scored=len(rows),
                                            targets=sum(r["month"] in TARGET for r in rows),
                                            tp=len(set(hits)&set(TARGET)), fp=len(set(hits)-set(TARGET)),
                                            alerts=" ".join(hits)))
    return results


def match(months, folder):
    codes = [r["station"] for r in read(folder/"quality.csv") if r["station"] != SG]
    cases = TARGET+("2016-01", "2010-12", "2021-01")
    lists = defaultdict(dict)
    for c in codes:
        byname = defaultdict(list)
        for r in read(months/(c+".csv")):
            byname[r["mode"]].append(r)
        for tag, inputs in byname.items():
            for d in flags(c, inputs):
                if d["eligible"] and d["month"] in cases:
                    lists[tag, d["month"]][c] = (d["b_hit"], d["t_hit"])
    rows = []
    for m in cases:
        for tag in MODES[1:]:
            a = lists["main", m]
            z = lists[tag, m]
            left, right = set(a), set(z)
            keep = left & right
            for i, v in enumerate("BT"):
                rows.append(dict(month=m, mode=tag, metric=v, start=len(a), final=len(z),
                                 both=len(keep), main_yes=sum(a[c][i] for c in left),
                                 kept_main_yes=sum(a[c][i] for c in keep),
                                 kept_alt_yes=sum(z[c][i] for c in keep),
                                 final_yes=sum(z[c][i] for c in right),
                                 losses=sum(a[c][i] > z[c][i] for c in keep),
                                 gains=sum(a[c][i] < z[c][i] for c in keep)))
    return rows


def cones(folder):
    rows = read(folder/"scores.csv")
    expected = read(folder/"reach.csv")
    output = []
    for method in ("eligible", "issue"):
        x = [r for r in rows if r["pool"] == method]
        jan = [r for r in x if r["month"] == "2016-01"]
        for axes in (("B", "D"), ("B", "T")):
            name = "+".join(axes)
            ref = [r for r in expected if r["pool"] == method and r["axes"] == name]
            assert len(jan) == 7 and len(ref) == 8
            incidences = []
            for dec in TARGET:
                block = [r for r in x if r["month"] == dec]
                # Reconstruct integer scores from human-readable inputs.
                pair = lambda z: tuple(int((Decimal(z[k])*10**10).to_integral_value()) for k in axes)
                pred = [sum(1 << i for i, j in enumerate(jan) if
                            all(a <= b for a, b in zip(pair(s), pair(j)))) for s in block]
                incidences.append(pred)
                for i, j in enumerate(jan):
                    count = sum(bool(g & (1 << i)) for g in pred)
                    output.append(dict(pool=method, axes=name, target=dec, jan_station=j["station"],
                                       blocked=count, total=len(block),
                                       forced=int(2*(len(block)-count) <= len(block))))
            for k in range(8):
                best = [0, 0]
                possible = 0
                for y in range(128):
                    if y.bit_count() != k:
                        continue
                    attainable = [sum(v & y == v for v in ix) for ix in incidences]
                    possible += int(all(2*r > len(ix) for r, ix in zip(attainable, incidences)))
                    best = [max(r, t) for r, t in zip(best, attainable)]
                assert best == [int(ref[k]["max_dec15"]), int(ref[k]["max_dec19"])]
                assert possible == int(ref[k]["both_possible"])
    return output


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    artificial()
    cache, folder, out = map(Path, sys.argv[1:4])
    write(out/"quorum.csv", quorum(folder))
    write(out/"matched_rules.csv", match(cache, folder))
    write(out/"forced.csv", cones(folder))
    print("coverage and finite comparisons complete")
