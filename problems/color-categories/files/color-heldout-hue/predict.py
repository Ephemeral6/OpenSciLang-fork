"""Predict top edges before looking at target distances; enumerate rotation references."""
import argparse
from bisect import bisect_left, bisect_right
import csv
from fractions import Fraction as F
from itertools import product
from math import lcm
from pathlib import Path
from statistics import mean

from distances import BINS, DEMO, TRAIN, FAMILY, WALS, load, verify_demo, ring, collision


def peaks(prediction, seats=3):
    cutoff = sorted(prediction, reverse=True)[seats-1]
    extra = F(seats-sum(t>cutoff for t in prediction), prediction.count(cutoff))
    return {j: F(1,seats) if v>cutoff else extra/seats
            for j,v in enumerate(prediction) if v>=cutoff}


def average(series, keys):
    return tuple(mean(series[k][j] for k in keys) for j in BINS)


def rotations(target, weights):
    assert sum(weights.values())==1 and min(weights.values())>=0
    mu = mean(target)
    lifts = tuple(sum(target[(j+s)%36]*w for j,w in weights.items())-mu for s in BINS)
    assert sum(lifts) == 0
    return lifts


def exact_reference(groups):
    """Compare to all independent whole-group rotations without float comparisons."""
    keys = sorted(groups)
    q = lcm(*(x.denominator for g in keys for x in groups[g]))
    units = [[int(x*q) for x in groups[g]] for g in keys]
    observed = sum(row[0] for row in units)
    mid = len(units)//2
    right = sorted(map(sum,product(*units[mid:])))
    at_least, larger = 0, 0
    for left in map(sum,product(*units[:mid])):
        at_least += len(right)-bisect_left(right,observed-left)
        larger += len(right)-bisect_right(right,observed-left)
    return F(observed, q*len(keys)), at_least, larger, 36**len(keys)


def dec(v):
    return f"{float(v):.10f}"


def peaks_str(weights):
    return " ".join(f"{j}={v}" for j,v in sorted(weights.items()))


def save(out, name, header, rows):
    with (out/name).open("x", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def main(path, out):
    data, _ = load(path)
    print("matched demo cells",verify_demo(data))
    totals = {k: [sum(row.values()) for row in v] for k,v in data.items()}
    eligible = sorted(k for k,v in totals.items() if min(v)>=5)
    assert set(eligible)==set(FAMILY)
    test = [t for t in eligible if t not in DEMO]
    assert len(test)==16 and {FAMILY[k] for k in TRAIN}.isdisjoint(FAMILY[t] for t in test)
    out.mkdir(parents=True,exist_ok=False)
    save(out,"coverage.csv",["language","responses","min_bin","max_bin","zero_bins","role","block","WALS_ID"],
         ([t,sum(v),min(v),max(v)," ".join(str(i) for i,x in enumerate(v) if x==0),
           "demo" if t in DEMO else "transfer" if t in test else "excluded",
           FAMILY.get(t,""),WALS.get(t,"")] for t,v in totals.items()))
    print("responses demo, test, all",sum(sum(totals[k]) for k in DEMO),
          sum(sum(totals[k]) for k in test), sum(map(sum,totals.values())))
    ds = {n:{k:ring(data[k],n) for k in eligible if min(totals[k]) >= (n or 1)}
          for n in (None,5,10)}
    scores = {k:tuple(collision(data[k][j],data[k][(j+1)%36]) for j in BINS) for k in eligible}
    save(out,"edges.csv",["language","edge","next","n","n_next","TV","E5","E10","collision"],
         ([k,j,(j+1)%36,totals[k][j],totals[k][(j+1)%36],dec(ds[None][k][j]),
           dec(ds[5][k][j]),dec(ds[10][k][j]) if k in ds[10] else "",dec(scores[k][j])]
          for k in eligible for j in BINS))
    outputs, all_shifts, summaries, by_group = [], [], [], []

    def one(tag, train, pred, weights, t, v):
        rot = rotations(v,weights)
        bad = min(weights,key=lambda i:(v[i],i))
        miss = min((i for i in BINS if i not in weights),key=lambda i:(-v[i],i),default=-1)
        worst = "" if tag=="collision" else min(weights,key=lambda i:(v[i]-pred[i],i))
        above, tied = sum(x>rot[0] for x in rot), rot.count(rot[0])
        best = max(BINS,key=rot.__getitem__)
        outputs.append([tag,t,FAMILY[t]," ".join(train),peaks_str(weights),
                        dec(mean(v)),dec(rot[0]+mean(v)),dec(rot[0]),above,tied,best,
                        bad,dec(v[bad]),worst,miss,dec(v[miss]) if miss>=0 else ""])
        all_shifts.append([tag,t]+list(map(dec,rot)))
        if tag.startswith("demo") or tag=="main":
            print(tag,t,peaks_str(weights),*(round(float(x),5) for x in
                  (mean(v),mean(v)+rot[0],rot[0])),above,tied,bad,worst,miss)
        return rot

    for n in [None,5,10]:
        for t in DEMO:
            donors = [k for k in DEMO if k!=t]
            pred = average(ds[n],donors)
            one("demo"+str(n or "Raw"), donors,pred,peaks(pred),t,ds[n][t])

    def transfer(tag, n, donors=TRAIN, omit=False, alternate=False):
        targets = [k for k in test if k in ds[n]]
        pred = average(ds[n], donors)
        weights = peaks(pred)
        if omit:
            first = max(BINS, key=pred.__getitem__)
            assert sum(v==pred[first] for v in pred)==1
            weights.pop(first)
            den = sum(weights.values())
            weights = {j:r/den for j,r in weights.items()}
        result = {k:one(tag, donors,pred,weights,k,scores[k] if alternate else ds[n][k])
                  for k in targets}
        blocks = {g:average(result,[k for k in targets if FAMILY[k]==g])
                  for g in sorted({FAMILY[k] for k in targets})}
        ref, ge, gt, cases = exact_reference(blocks)
        sync = average(blocks, list(blocks))
        macro = mean(v[0] for v in result.values())
        assert ref == sync[0]
        for g,v in blocks.items():
            by_group.append([tag,g,*map(dec,v)])
        summaries.append([tag,peaks_str(weights),len(targets),len(blocks),sum(v[0]>0 for v in result.values()),
                          dec(macro),dec(ref),ge,gt,cases,dec(F(ge,cases)),sum(q>=ref for q in sync)])
        print("aggregate",*summaries[-1])
        print("blocks",[(g,round(float(v[0]),5))for g,v in blocks.items()])

    transfer("main",5)
    transfer("raw",None)
    transfer("addEnglish",5,DEMO)
    transfer("larger",10)
    transfer("dropFirst",5,omit=True)
    transfer("collision",5,alternate=True)
    save(out,"forecasts.csv",["run","language","block","donors","peaks","ring","chosen","lift",
         "shifts_higher","shifts_equal","best_shift","weakest","weakest_value","largest_pred_minus_actual",
         "strongest_missed","missed_value"],outputs)
    save(out,"shifts.csv",["run","language",*BINS],all_shifts)
    save(out,"blocks.csv",["run","block",*BINS],by_group)
    save(out,"summary.csv",["run","peaks","languages","blocks","positive","language_mean",
         "block_mean","at_least","higher","total","tail","sync_at_least"],summaries)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("path",type=Path)
    p.add_argument("out",type=Path)
    args = p.parse_args()
    main(args.path,args.out)
