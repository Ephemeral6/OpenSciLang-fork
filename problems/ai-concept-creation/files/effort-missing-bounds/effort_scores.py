"""Score the observed, incomplete two-setting comparison.
Missing responses stay missing. No complete-case randomization test is run.
"""
from collections import Counter
from datetime import datetime
from fractions import Fraction as F
from pathlib import Path
from statistics import mean
import argparse
import hashlib
import json
import sys


def read(p):
    return json.loads(Path(p).read_bytes())


def limits(row,k):
    if row["test"] is None:
        return (0,12)
    x=row["test"][k]
    return (x,x)


def bounds(left,right,metric="hits"):
    # Trial-average bounds, not population confidence intervals.
    lo,hi=[],[]
    for a,b in zip(left,right,strict=True):
        x,y=limits(a,metric)
        u,v=limits(b,metric)
        lo.append(x-v)
        hi.append(y-u)
    n=len(left)
    assert n==10
    possible=sum(5*x>9 for x in hi)
    loo=[(float(F(sum(lo)-lo[i],12*(n-1))),float(F(sum(hi)-hi[i],12*(n-1))))
         for i in range(n)]
    return dict(lower_items=lo,upper_items=hi,
                advantage=[sum(lo)/(12*n),sum(hi)/(12*n)],
                strictly_above_shift_at_most=possible,
                unavoidable_tail_numerator=2**(n-possible),
                omit_one_envelope=[min(x for x,y in loo),max(y for x,y in loo)])


def totals(rows):
    got=[x for x in rows if x["test"] is not None]
    absent=len(rows)-len(got)
    out={"received":len(got),"missing":absent}
    for name,n in (("warm",12),("check",6),("test",12)):
        known=[z[name] for z in rows if z[name] is not None]
        v={k:sum(z[k] for z in known) for k in ("ok","hits","positions")}
        v.update(observed_items=len(known)*n,
                 possible_hits=[v["hits"],v["hits"]+(len(rows)-len(known))*n])
        out[name]=v
    out.update(program_returned=sum(x["valid_program"] for x in got),
               program_correct=sum(x["correct_program"] for x in got),
               by_program=sum(x["program_hits"] for x in got),
               agreement=sum(x["consistent"] for x in got),
               invalid_misses=sum(12 for x in got if not x["test"]["ok"]),
               valid_wrong_wire_misses=sum(12-x["test"]["hits"] for x in got
                                      if x["test"]["ok"] and not x["correct_program"]),
               valid_right_wire_misses=sum(12-x["test"]["hits"] for x in got
                                      if x["test"]["ok"] and x["correct_program"]),
               disagreement_given_wrong=sum(12-x["consistent"] for x in got if not x["correct_program"]),
               correct_sessions=sum(x["test"]["hits"]==12 for x in got))
    return out


def analyze(prev,base):
    sys.path[:0]=[str(prev),str(base)]
    import three
    import score_three as rules
    import prepare_effort as plan
    digest=read(prev/"effort_digest.json")
    raw=Path("effort.json").read_bytes()
    assert hashlib.sha256(raw).hexdigest()==digest["sha256"] and len(raw)==digest["bytes"]
    data=json.loads(raw)
    assert three.canonical(data)==raw
    assert len(data["tasks"])==digest["blocks"]==10
    logs=read("sessions.json")
    assert len(logs)==80
    summary={}
    groups={k:[] for k in plan.ARMS}
    intervals=[[],[]]
    records={}
    failures=[]
    ticks=[]
    for b,t in enumerate(data["tasks"],1):
        assert sorted(t["arms"])==sorted(groups)
        assert t["prompts"]["lengths"]==digest["lengths"][b-1]
        for k in "03":
            p=t["prompts"]["second"]
            assert p["L"+k]==p["M"+k]
        pred=rules.reference(t,three)
        initial=[]
        later=[]
        for j,arm in enumerate(t["arms"],1):
            name=f"E{b}s{j}"
            effort="low" if arm[0]=="L" else "medium"
            a,c=(logs[f"{name}_{turn}"] for turn in (1,2))
            assert a["prompt"]==t["prompts"]["first"]
            assert c["prompt"]==t["prompts"]["second"][arm]
            assert a["effort"]==c["effort"]==effort==t["effort"][j-1]
            for k,z in enumerate((a,c)):
                start,stop=rules.clock(z["start"]),rules.clock(z["observed"])
                assert start<=stop
                ticks.extend([start,stop])
                if z["answer"] is not None:
                    intervals[k].append(int((stop-start).total_seconds()))
            initial.append(rules.clock(a["observed"]))
            later.append(rules.clock(c["start"]))
            assert a["answer"]
            if c["answer"] is None:
                assert "429 Too Many Requests" in c["failure"]
                failures.append(name)
                warm=rules.parse(a["answer"])
                rr=dict(warm=rules.field(warm["values"],t["warm_key"],t["names"]),
                        check=None,test=None,calls=[warm.get("cells"),None])
            else:
                rr=rules.score(t,pred,a["answer"],c["answer"])
            assert rr["calls"] in ([0,0],[0,None])
            groups[arm].append(rr)
            records[name]=dict(arm=arm,**rr)
        assert max(initial)<=min(later)
    assert failures
    for k,rows in groups.items():
        summary[k]=totals(rows)
    pairs={}
    for arm,later in (("M0","L0"),("L3","L0"),("M3","M0"),("M3","L3")):
        pairs[arm+"-"+later]={mode:bounds(groups[arm],groups[later],mode)
                              for mode in ("hits","positions")}
    return dict(first=min(ticks).isoformat(),last=max(ticks).isoformat(),
            collection_seconds=[[min(v),max(v)] for v in intervals],
            primary_test="withheld_due_to_missing_sessions",failed=failures,
            token_proxy=list(map(sum,zip(*digest["lengths"]))),
            summary=summary,contrasts=pairs,records=records)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--prev",type=Path,default=Path("../three-call-randomized"))
    p.add_argument("--base",type=Path,default=Path("../two-call-field-test"))
    print(json.dumps(analyze(**vars(p.parse_args())),indent=1))
