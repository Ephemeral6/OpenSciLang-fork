"""Distinguish first crossing of expected loss from the probability of winning."""
from collections import defaultdict
from fractions import Fraction as F
from math import comb
from pathlib import Path
from statistics import mean
import sys

import numpy as np

from expectation import BASE,load,save
from reference import expectations,references,read,EPS,GROUPS


def first(loss,base):
    return next((k+1 for k,v in enumerate(loss) if v<base-EPS),"")


def run(archive,lab,geo,out):
    data=load(archive,lab,geo)
    ref=references(data)
    rates=expectations(out)
    win={(int(r["language"]),r["source"],int(r["k"])):F(int(r["wins"]),int(r["count"]))
         for r in read(out/"individual_wins.csv")}
    n={g:int(sum(data.areas==g)) for g in GROUPS}
    limit=min(n.values())
    target={row[0]:row[2] for row in data.people}
    names={row[0]:row[1] for row in data.people}
    direct={}
    var={}
    for source in GROUPS:
        group=data.d10[data.areas==source]
        var[source]=group.var(axis=0).mean()
        for i,row in enumerate(data.people):
            if row[2]!=source:
                direct[row[0],source]=np.mean((group.mean(axis=0)-data.d10[i])**2)
    squared={(i,g,k):direct[i,g]+var[g]*(n[g]-k)/(k*(n[g]-1)) for i,g,k in rates}
    curves,thresholds,language_rows=[],[],[]
    def summary(kind,t,g,keys,end):
        visual,kernel,mse=np.mean([ref[z] for z in keys],axis=0)
        curve=[mean(rates[i,h,k] for i,h in keys) for k in range(1,end+1)]
        curve2=[mean(squared[i,h,k] for i,h in keys) for k in range(1,end+1)]
        assert all(a>=b for a,b in zip(curve,curve[1:]))
        k1,k2,ks=first(curve,visual),first(curve,kernel),first(curve2,mse)
        if kind=="language":
            idx=keys[0][0]
            language_rows.append([idx,names[idx],t,visual,kernel,k1,k2,ks,float(curve[0]),
                                  float(curve[1]),float(curve[limit-1]),
                                  float(mean(win[i,h,2] for i,h in keys))])
            return
        thresholds.append([kind,t,g,end,visual,kernel,mse,k1,k2,ks,
                           float(curve[0]),float(curve[1]),float(curve[-1])])
        for k,(a,b) in enumerate(zip(curve,curve2),1):
            prob=float(mean(win[i,h,k] for i,h in keys)) if k<=7 else ""
            curves.append([kind,t,g,k,len(keys),visual,kernel,float(a),visual-float(a),
                           kernel-float(a),mse,b,prob])
        print(kind,t,g,"crossings",k1 or "-",k2 or "-",ks or "-")

    summary("all","all","all",list(ref),limit)
    for t in GROUPS:
        keys=[r for r in ref if target[r[0]]==t]
        summary("target",t,"all",keys,limit)
        for g in GROUPS:
            if g!=t:
                summary("route",t,g,[r for r in keys if r[1]==g],n[g])
    for i in target:
        summary("language",target[i],"all",[r for r in ref if r[0]==i],limit)
    save(out,"thresholds","level target source limit visual kernel visual_mse first first_kernel "
         "first_mse at_one at_two at_limit",thresholds)
    save(out,"curves","level target source k cases visual kernel mae gain kernel_gain "
         "visual_mse mse win_probability",curves)
    save(out,"languages","language name target visual kernel first first_kernel first_mse "
         "at_one at_two at_limit win_two",language_rows)
    print("exact means below linear baseline at k=2",
          sum(bool(r[5]) and int(r[5])<=2 for r in language_rows))
    print("never below by common limit",[(r[1],r[2]) for r in language_rows if not r[5]])
    # Check the published all-languages comparison in each direction.
    for r in read(BASE/"color-region-holdout"/"routes.csv"):
        t,g=r["target"],r["source"]
        numbers=[i for i in target if target[i]==t]
        full=mean(rates[i,g,n[g]] for i in numbers)
        assert abs(float(full)-float(r["donor"]))<EPS
    print("all 12 full donor means agree")


if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
