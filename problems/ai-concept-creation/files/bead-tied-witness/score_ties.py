"""Reproduce the table-choice experiment, all 1024 swaps, and measurements."""
from collections import Counter
from datetime import datetime,timezone
from fractions import Fraction as F
from itertools import product
from statistics import mean
import hashlib
import json
import re

from material import first,second,cards,read


def time(stamp):
    return datetime.strptime(stamp,"%Y-%m-%d %H:%M:%S UTC").replace(tzinfo=timezone.utc)


def evaluate(block,arm,phase,text):
    try:
        body=json.loads(text)
    except ValueError:
        body={}
    if type(body)!=dict:
        body={}
    choices=body.get("choice")
    valid=type(choices)==str and re.fullmatch("[AB]{4}",choices) is not None
    if not valid:
        choices="????"
    traces=body.get("digits")
    if type(traces)!=list or len(traces)!=4:
        traces=[None]*4
    calls=body.get("cells")
    replies=[]
    for j,t in enumerate(cards(block)):
        winner=t["winner"]
        added=t["after"]-t["joint"]
        success=choices[j]==winner
        entry=dict(best=success,chosen=choices[j],best_choice=winner,
                   gain=added*success,total=t["parent"]-t["after"]+added*success)
        if phase==2:
            digit=traces[j]
            ok=type(digit)==str and re.fullmatch("[0-3]{4}",digit) is not None
            truth=t["evidence"][arm]["digits"]
            reported=None
            if ok:
                x,y,z,h=digit
                if x!=y and z==h:
                    reported="A"
                elif x==y and z!=h:
                    reported="B"
                elif x==y and z==h:
                    reported="none"
                else:
                    reported="both"
            entry.update(trace_format=ok,trace_exact=ok and digit==truth,
                         correct_digits=sum(x==y for x,y in zip(truth,digit)) if ok else 0,
                         implied=reported)
        replies.append(entry)
    return dict(valid=valid,calls=calls,correct=sum(a["best"] for a in replies),items=replies)


def main():
    logs=read("sessions.json")
    assert len(logs)==50
    reports={}
    correct={}
    times=[[],[]]
    timepoints=[]
    lengths=[]
    for j in range(1,11):
        d=logs[f"J{j}-draw"]
        assert d["coin"] in (0,1)
        assert d["arms"]==(["W","N"] if d["coin"]==0 else ["N","W"])
        assign=datetime.fromisoformat(d["utc"])
        assert len(second(j,"W"))==len(second(j,"N"))
        lengths.append([len(first(j)),len(second(j,"W"))])
        for i,arm in enumerate(d["arms"],1):
            who=f"J{j}s{i}"
            stages=[]
            for k in (1,2):
                record=logs[f"{who}_{k}"]
                start=time(record["start"])
                finish=time(record["observed"])
                assert start<=finish
                timepoints.append((start,finish))
                times[k-1].append(int((finish-start).total_seconds()))
                if k==1:
                    buf=(json.dumps(record,ensure_ascii=False,indent=2)+"\n").encode()
                    assert hashlib.sha256(buf).hexdigest()==d["locked"][i-1]
                    assert finish<=assign
                    assert record["prompt"]==first(j)
                else:
                    assert start>=assign and record["prompt"]==second(j,arm)
                r=evaluate(j,arm,k,record["answer"])
                stages.append(r)
                correct[j,arm,k]=r["correct"]
            reports[who]=dict(arm=arm,stages=stages)
    def gap(k):
        return [correct[j,"W",k]-correct[j,"N",k] for j in range(1,11)]
    first_gap=gap(1)
    last=gap(2)
    extreme=sum(sum(a*b for a,b in zip(last,signs))>=sum(last)
                for signs in product((-1,1),repeat=10))
    trial=dict(first=sum(first_gap)/40,final=sum(last)/40,
           change=(sum(last)-sum(first_gap))/40,differences=last,
           tail=extreme,probability=extreme/1024,passes=sum(last)>=6 and extreme*20<=1024)
    trial["leave_one_out"]=[(sum(last)-z)/36 for z in last]
    sample=read("cards.json")["cards"]
    base=[F(r["parent"]-r["after"],r["parent"]) for r in sample]
    increments=[F(r["after"]-r["joint"],r["parent"]) for r in sample]
    rates=[F(r["after"]-r["joint"],r["after"]) for r in sample]
    one=[F(sum(r["state_hits"]),4*r["after"]) for r in sample]
    stats={}
    for arm in ("W","N"):
        stages=[]
        for t in (0,1):
            sessions=[a["stages"][t] for a in reports.values() if a["arm"]==arm]
            items=[v for s in sessions for v in s["items"]]
            assert len(sessions)==10 and len(items)==40
            a=dict(right=sum(x["best"] for x in items),calls=[r["calls"] for r in sessions],
                   invalid=sum(not s["valid"] for s in sessions),
                   S=float(mean(F(v["total"],w["parent"]) for v,w in zip(items,sample))),
                   increment=float(mean(F(v["gain"],w["parent"]) for v,w in zip(items,sample))))
            if t:
                a.update(exact_traces=sum(x["trace_exact"] for x in items),
                         correct_digits=sum(x["correct_digits"] for x in items),
                         malformed=sum(not x["trace_format"] for x in items),
                         implied=Counter(str(x["implied"]) for x in items),
                         exact_and_correct=sum(x["trace_exact"] and x["best"] for x in items),
                         follow=sum(x["implied"]==x["chosen"] for x in items),
                         reported_one=sum(x["implied"] in ("A","B") for x in items))
            stages.append(a)
        stats[arm]=stages
    fields={"anchor":base,"joint":[x+y for x,y in zip(base,increments)],"increment":increments,
            "vector":rates,"state":one}
    census={k:[float(f(v)) for f in (min,mean,max)] for k,v in fields.items()}
    census.update(random_choice=float(mean(base)+mean(increments)/2),
                  winners=Counter(r["winner"] for r in sample),
                  N_self=sum(t["evidence"]["N"]["words"][0]==t["evidence"]["N"]["words"][1] for t in sample),
                  N_reachable=sum(t["evidence"]["N"]["same_component"] for t in sample))
    print(json.dumps(dict(arms=stats,contrast=trial,census=census,
              start=min(k for k,v in timepoints).isoformat(),stop=max(v for k,v in timepoints).isoformat(),
              lengths=lengths,elapsed=[[min(r),max(r)] for r in times],sessions=reports),indent=1))


if __name__=="__main__":
    main()
