"""Outcome-blind selection and sharp absolute-loss bounds on a finite panel.
Python standard library. No model code runs. Reads the previous public results.
"""
from pathlib import Path
from decimal import Decimal, ROUND_HALF_EVEN
from hashlib import sha256
from statistics import median
from itertools import combinations
from bisect import bisect_right
from argparse import ArgumentParser
import json

DEFAULT=Path("../question-before-principle/results.json")
EXPECTED="3fa56539572992abcac70634fe8bddd73e8cc785ed1d82b1fa836afc27a73dc1"
UNIT=1000000
CANDIDATES=("H1","H2","H3","H4","P1","P3","RIDGE","ROW")


def fixed(v):
    return int((v*UNIT).to_integral_value(rounding=ROUND_HALF_EVEN))


def panel(path,site):
    raw=Path(path).read_bytes()
    assert sha256(raw).hexdigest()==EXPECTED
    obj=json.loads(raw,parse_float=Decimal)
    tables={k:obj["trials"][k+"_final"]["trace"][site] for k in CANDIDATES[:6]}
    ref=tables["P1"]
    times=[v["i"] for v in ref]
    y=[fixed(v["y"]) for v in ref]
    assert times==sorted(set(times))
    pred={}
    for k,table in tables.items():
        assert times==[v["i"] for v in table]
        assert y==[fixed(v["y"]) for v in table]
        pred[k]=[fixed(v["p"]) for v in table]
    pred["RIDGE"]=[fixed(v["b"]) for v in ref]
    pred["ROW"]=[fixed(v) for v in obj["alternative"][site]["predictions"]]
    assert all(len(v)==len(y) for v in pred.values())
    return times,y,pred


def order(weights):
    return sorted(range(len(weights)),key=lambda i:(-weights[i],i))


def cap(times,weights,k=6,space=12):
    # Maximum weight of at most k positions with the required spacing.
    prev=[bisect_right(times,t-space) for t in times]
    best=[0]*(len(times)+1)
    for _ in range(k):
        new=[0]
        for i,w in enumerate(weights):
            new.append(max(new[-1],w+best[prev[i]]))
        best=new
    return best[-1]


def lower_at(weights,threshold,seq):
    """First prefix with strictly positive lower bound, plus bounds after six."""
    total=-threshold
    count=0 if total>0 else None
    after=None
    for k,i in enumerate(seq,1):
        total+=weights[i]
        if count is None and total>0:
            count=k
        if k==6:after=total
    return count,after


def pair(times,y,f,g):
    # Positive margin means that f beats g. Orient toward actual winner for reporting only.
    observed=[abs(b-c)-abs(a-c) for a,b,c in zip(f,g,y)]
    margin=sum(observed)
    if margin<0:
        f,g=g,f
        observed=[-v for v in observed]
    d=[abs(a-b) for a,b in zip(f,g)]
    threshold=sum(d)
    w=[s+v for s,v in zip(observed,d)]
    assert all(0<=u<=2*v for u,v in zip(w,d))
    priority=order(d)
    lo,k6=lower_at(w,threshold,priority)
    oracle,top6=lower_at(w,threshold,order(w))
    time_order=lower_at(w,threshold,range(len(y)))[0]
    # With nonnegative outcomes the possible extrema are at zero and
    # above both forecasts, because this function is monotone in the outcome.
    low=[min(abs(b)-abs(a),a-b) for a,b in zip(f,g)]
    high=[max(abs(b)-abs(a),a-b) for a,b in zip(f,g)]
    increments=[v-u for v,u in zip(observed,low)]
    widths=[a-b for a,b in zip(high,low)]
    positive=lower_at(increments,-sum(low),order(widths))[0]
    if margin:
        assert oracle<=lo and oracle<=time_order
    else:
        assert lo is None and oracle is None
    return dict(direction=(1 if margin>0 else (-1 if margin<0 else 0)),
            margin=margin,total_disagreement=threshold,
            by_gap=lo,by_time=time_order,oracle=oracle,by_nonnegative_width=positive,
            lower6=k6,best_lower6=top6,spaced_best_lower6=cap(times,w)-threshold,
            naive6=sum(observed[i] for i in priority[:6]),
            before_zero=threshold-sum(d[i] for i in priority[:6]),
            top6=[times[i] for i in priority[:6]])


def common(times,y,pred):
    seq=order([max(v)-min(v) for v in zip(*pred.values())])
    loss={k:sum(abs(a-b) for a,b in zip(v,y)) for k,v in pred.items()}
    obs=sorted(loss,key=loss.get)
    cost={}
    for j,i in enumerate(obs[:-1]):
        for b in obs[j+1:]:
            a1,a2=pred[i],pred[b]
            d=[abs(p-q) for p,q in zip(a1,a2)]
            w=[r+abs(q-c)-abs(p-c) for p,q,c,r in zip(a1,a2,y,d)]
            cost[i+"/"+b]=lower_at(w,sum(d),seq)[0]
    return dict(choices=[times[i] for i in seq],
       top_certified=max(n for k,n in cost.items() if k.split("/")[0]==obs[0]),
       all_certified=max(cost.values()),confirmed6=sum(n<=6 for n in cost.values()),
       costs=cost)


def study(times,y,pred,include_phase=True):
    loss={k:sum(abs(a-b) for a,b in zip(v,y)) for k,v in pred.items()}
    sq={k:sum((a-b)**2 for a,b in zip(v,y)) for k,v in pred.items()}
    assert len(set(loss.values()))==len(loss)
    tab={a+"/"+b:pair(times,y,pred[a],pred[b]) for a,b in combinations(pred,2)}
    z=list(tab.values())
    report=dict(n=len(y),mae={k:v/(UNIT*len(y)) for k,v in loss.items()},
        mse={k:v/(UNIT**2*len(y)) for k,v in sq.items()},
        mae_order=sorted(loss,key=loss.get),mse_order=sorted(sq,key=sq.get),
        median_cost={k:median(p[k] for p in z) for k in ("by_gap","by_time","oracle","by_nonnegative_width")},
        rank6_accurate=sum(v["naive6"]>0 for v in z),
        rank6_ties=sum(v["naive6"]==0 for v in z),
        six_certificates=[sum(v[k]>0 for v in z) for k in ("lower6","best_lower6","spaced_best_lower6")],
        common=common(times,y,pred),pairs=tab)
    if include_phase:
        report["phases"]=[]
        for phase in range(6):
            idx=[i for i,t in enumerate(times) if t%6==phase]
            def take(v):return [v[i] for i in idx]
            r=study(take(times),take(y),{k:take(v) for k,v in pred.items()},False)
            report["phases"].append(dict(phase=phase,n=r["n"],winner=r["mae_order"][0],
              six_certificates=r["six_certificates"],median_cost=r["median_cost"]))
    return report


def run(path):
    return {s:study(*panel(path,s)) for s in ("A","B")}


if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument("--source",type=Path,default=DEFAULT)
    p.add_argument("--out",type=Path)
    args=p.parse_args()
    data=run(args.source)
    if args.out:
        with args.out.open("x",encoding="utf8") as f:
            json.dump(data,f,indent=1,allow_nan=False)
    for s,r in data.items():
        print(s,{k:v for k,v in r.items() if k not in ("common","pairs","phases")})
        print("common",{k:v for k,v in r["common"].items() if k not in ("choices","costs")})
        print("H4/ROW",r["pairs"]["H4/ROW"])
        print("phases",[(u["n"],u["winner"],u["six_certificates"]) for u in r["phases"]])
