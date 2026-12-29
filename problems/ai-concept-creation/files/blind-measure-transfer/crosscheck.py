"""Check submitted extensions by hand-coded definitions and compare two windows.
Outcomes in the prospective period are not accessed or supplied.
"""
from pathlib import Path
import argparse
import json
import numpy as np
from itertools import combinations
from statistics import median
import trial as T
import forward as F


def near(a,b):
    assert abs(float(a)-float(b))<=1.e-8,(a,b)


def three(f):
    # Explicit sums, sorting and maxima. Indices here are zero-based.
    a=min((v[0]+v[1])/2 for v in f)
    b=min(max(min(x[i],x[j]) for i,j in combinations(range(3),2)) for x in f)
    second=[max(min(w) for w in combinations(c,5)) for c in f.T]
    c=max(min(u) for u in combinations(second,3))
    return [float(a),float(b),float(c)]


def verify_selector(scores):
    for split in ("Dev","A","B","C"):
        control=T.load("choices.json")["summary"][split]
        recorded=[]
        for name in T.TAGS:
            prefix=scores["trials"][name+"_first"]["sites"]
            old=prefix["Dev"]
            q="p" if old["mse"]<=old["ablation"] else "a"
            r=prefix[split]["trace"]
            recorded.append(sum((v[q]-v["y"])**2 for v in r)/len(r))
        near(sum(recorded)/len(recorded),control["chosen"])


def compare_anchors(series,training,shift,expected):
    # Rebuild the rule in terms of the last observed row, not the first forecast.
    ref=[]
    outcomes=[]
    for j in range(11,233-shift):
        ref.append(training[j])
        outcomes.append(three(training[j+2+shift:j+8+shift])[1])
    width=.30*np.std(np.vstack(ref))
    observations=[]
    for j in range(286,425-shift):
        if not np.isfinite(series[j-11:j+8+shift]).all():continue
        if not (series[j-4,0]<0<=min(series[j-3:j+1,0])):continue
        f=series[j+2+shift:j+8+shift]
        observations.append(j+2+shift)
        r=expected["events"][len(observations)-1]
        v=three(f)[1]
        near(r["observed"],v)
        w=[np.exp(-sum((x-y)**2 for x,y in zip(series[j],profile))/(10*width**2)) for profile in ref]
        near(np.average(outcomes,weights=w),r["forecasts"]["analog"])
        near(median(series[j,:3]),r["forecasts"]["persistence"])
        for key in r["errors"]:near(r["errors"][key],abs(v-r["forecasts"][key]))
    assert [v["t"] for v in expected["events"]]==observations


def find_pair(x):
    # Same exact positive recovery in tenths-based arithmetic, no common future month.
    tab=[]
    for t,h,f in T.windows(x,288,432):
        units=[round(u*10) for u in f[:,0]]
        total=sum(u-min(units[:k+1]) for k,u in enumerate(units))
        m=three(f)[1]
        tab.append((t,total,m))
    pairs=[(a,b) for a,b in combinations(tab,2) if b[0]-a[0]>=6 and a[1]==b[1] and a[1]>0]
    if not pairs:return {"n":0}
    a,b=max(pairs,key=lambda q:abs(q[0][2]-q[1][2]))
    return dict(n=len(pairs),largest_joint_gap=[a,b],common_y=a[1]/60)


def main(root):
    train=T.data(root,0)[:240]
    verify_selector(T.load("scores.json"))
    old=T.load("anchors.json")
    methods=[F.function(n) for n in T.TAGS]
    mapping=[0,1,1,1,2,2]
    pending=T.load("pending.json")
    for i in range(235):
        f=train[i:i+6]
        v=three(f)
        for j,fn in enumerate(methods):near(fn(f.copy()),v[mapping[j]])
    for j,name in enumerate(T.TAGS):
        values=[three(train[i:i+6])[mapping[j]] for i in range(235)]
        near(median(values),pending[name]["prior_new"])
    for k in range(2):
        series=T.data(root,k)
        s=("A","B")[k]
        for d in (0,2):
            compare_anchors(series,train,d,old["results"][s][str(d)])
    b=find_pair(T.data(root,0))
    print("Selector scores, 235 old blocks, and historical anchors checked.",b)
    # A constant trajectory and a changed scale, purely for the settlement machinery.
    for val in (-8.,9.1):
        scores=F.assess(root,np.full((6,5),val))
        for r in scores.values():
            near(r["main_score"]["actual"],0)
            near(r["new_score"]["actual"],val)
    return b


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,default=T.ROOT)
    p.add_argument("--out",type=Path)
    a=p.parse_args()
    v=main(a.root)
    if a.out:
        with a.out.open("x",encoding="utf8") as f:json.dump(v,f,indent=1)
