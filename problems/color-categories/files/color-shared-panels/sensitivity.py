"""Sensitivity to coincident draws, near-cutoff flips and individual languages."""
from fractions import Fraction as Q
from math import comb,sqrt
from pathlib import Path
from statistics import mean
from collections import defaultdict
import sys
from aggregate import CASES,unpack,read,save


def check(root,case,stability):
    q=list(unpack(root,case))
    counts={int(r["id"]):r for r in read(root/(case+".csv")) if r["j"]=="0"}
    bounds=[]
    distinct=[]
    for key,v,_ in q:
        i=key["id"]
        t=counts[i]
        size=int(t["splits"])
        de=Q(int(t["near_edge"]),size)
        du=Q(int(t["near_ring"]),size)
        gap=v["difference"]
        p=sum((de,du))
        # Pointwise reclassifications within 1e-14 of +1e-12.
        unstable=int(p>0 and abs(gap)<=2*p)
        bounds.append(dict(train_minus_test=gap,abs_bound=2*p,
                           projection_bound=(sqrt(de)+sqrt(du))/2,unstable=unstable))
        stability[i][case]=1 if gap>0 else -1 if gap<0 else 0
        b=comb(key["n"]-5,5)
        if b>1:
            cr,cs=[(b*v[z]-v["joint"])/(b-1) for z in ("shared_train","shared_test")]
            assert 0<=cr<=1 and 0<=cs<=1 and cr-cs==b*gap/(b-1)
            distinct.append((v["independent"],cr,cs))
    d=[w["train_minus_test"] for w in bounds]
    omit=[(sum(d)-x)/(len(d)-1) for x in d]
    ca,cb,cc=map(mean,zip(*distinct))
    return dict(case=case,languages=len(d),close_edge=sum(int(r["near_edge"]) for r in counts.values()),
                close_ring=sum(int(r["near_ring"]) for r in counts.values()),
                max_gap_change=max(t["abs_bound"] for t in bounds),
                mean_gap_bound=mean(t["abs_bound"] for t in bounds),
                mean_projection_bound=mean(t["projection_bound"] for t in bounds),
                indeterminate=sum(t["unstable"] for t in bounds),
                omit_low=min(omit),omit_high=max(omit),
                distinct_n=len(distinct),independent=ca,distinct_train=cb,distinct_test=cc,
                distinct_difference=cb-cc)


def run(root):
    stability=defaultdict(dict)
    results=[check(root,case,stability) for case in CASES]
    save(root,"sensitivity.csv",results)
    groups=[]
    for t in read(root/"results.csv"):
        if t["case"]!="primary":
            continue
        i=int(t["id"])
        same=stability[i]
        assert set(CASES[:4]).issubset(same)
        stages=[same[c] for c in CASES[:4]]
        groups.append(dict(id=i,language=t["language"],**{k:same.get(k,'') for k in CASES},
                           across=stages[0] if len(set(stages))==1 else "varies"))
    save(root,"stability.csv",groups)
    for t in results:
        print(t["case"],"uncertain",t["indeterminate"],"P(test) - P(train) distinct",
              float(-t["distinct_difference"]))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    run(Path(sys.argv[1]))
