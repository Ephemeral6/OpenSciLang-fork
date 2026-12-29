"""Single-speaker terms under one replacement and robustness checks."""
from collections import defaultdict
from itertools import groupby
from math import comb
from fractions import Fraction as Q
from statistics import mean
from pathlib import Path
import sys
from transitions import analyze,read,write,pairs


def component(n,k,sum0,sum1):
    q=n-k
    b=comb(q,k)
    groups=comb(n,k)
    # v_i is the conditional covariance of joint success and membership of i
    # in the nonfixed panel. Sum v_i^2, then average over fixed panels.
    norm=Q(sum1,1)-Q(k*k*sum0,q)
    norm/=groups*b*b
    return norm*Q(q*(q-1),k*(q-k))*Q(q,k*(q-k))


def swaps(root,old,case,curves):
    q={(r["id"],r["fixed"]):r for r in curves if r["j"]==4}
    prev={int(t["id"]):t for t in read(old/(case+".csv")) if t["j"]=="5"}
    data=read(root/(case+"_moments.csv"))
    result=[]
    for (i,f),rec in groupby(data,key=lambda t:(int(t["id"]),t["fixed"])):
        rows=list(rec)
        r=q[i,f]
        n=int(r["n"])
        e=prev[i]
        j=int(e["both"])
        d=int(e["splits"])
        win=Q(j,d)
        c=component(n,5,int(rows[0]["g22"]),int(rows[1]["g22"]))
        assert 0<=c<=r["loss"]
        assert n!=11 or c==r["loss"]
        off=0 if f=="train" else 2
        num=int(e[f"g{off}{off+1}"])
        b=comb(n-5,5)
        shared=Q(num,d*b)
        assert shared==Q(sum(t["cross"] for t in curves
                             if t["id"]==i and t["fixed"]==f),d*b)
        signed=Q(r["t03"]-r["t12"],r["total"])
        assert signed==win-r["cross_rate"]
        result.append(dict(case=case,id=i,language=r["language"],n=n,fixed=f,
                           wins=win,redraw=shared,one_change_loss=r["loss"],
                           individual=c,remainder=r["loss"]-c,
                           aligned=Q(r["t03"],r["total"]),opposed=Q(r["t12"],r["total"]),
                           cross_drop=signed))
    return result


def robustness(old,case,curves):
    prev={int(t["id"]):t for t in read(old/(case+".csv")) if t["j"]=="5"}
    rows=[]
    for key,j,cut in [("cross",0,15),("swap",4,15),("swap",4,11)]:
        differences=[]
        errors=[]
        for t,s in pairs(curves):
            if t["j"]!=j or t["n"]<cut:
                continue
            x=prev[t["id"]]
            eps=Q(int(x["near_edge"])+int(x["near_ring"]),int(x["splits"]))
            if key=="cross":
                differences.append(s["cross_rate"]-t["cross_rate"])
                errors.append(2*eps)
            else:
                # Training fixed -> test speaker replaced, and vice versa.
                differences.append(t["loss"]-s["loss"])
                errors.append(4*eps)
        n=len(differences)
        omit=[(sum(differences)-u)/(n-1) for u in differences]
        rows.append(dict(case=case,contrast=key,minimum=cut,languages=n,
                         average=mean(differences),omit_low=min(omit),omit_high=max(omit),
                         mean_bound=mean(errors),max_bound=max(errors),
                         above=sum(x>0 for x in differences),below=sum(x<0 for x in differences),
                         indeterminate=sum(e>0 and abs(x)<=e for x,e in zip(differences,errors))))
    return rows


def run(old,root,cases):
    raw=[]
    checks=[]
    summaries=[]
    for case in cases:
        curves=analyze(root,case)
        raw.extend(swaps(root,old,case,curves))
        checks.extend(robustness(old,case,curves))
        for cut in (15,11):
            for role in ("train","test"):
                part=[r for r in raw if r["case"]==case and r["n"]>=cut and r["fixed"]==role]
                def avg(k):
                    return mean(t[k] for t in part)
                keys=["wins","redraw","one_change_loss","individual","remainder","aligned","opposed","cross_drop"]
                summaries.append(dict(case=case,minimum=cut,fixed=role,languages=len(part),
                                      **{k:avg(k) for k in keys},share=avg("individual")/avg("one_change_loss"),
                                      pooled_conditional=avg("one_change_loss")/avg("wins"),
                                      negative=sum(r["cross_drop"]<0 for r in part)))
    write(root/"swap.csv",raw)
    write(root/"components.csv",summaries)
    write(root/"sensitivity.csv",checks)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    run(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3:] or ["primary","start2"])
