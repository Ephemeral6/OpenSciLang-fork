"""Deterministic scoring for the precommitted three-call selections.
Python 3.12 standard library. No model, code from respondents or network.
"""
from collections import Counter
from datetime import datetime,timezone
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from statistics import mean
import argparse
import hashlib
import json
import sys


def read(path):
    return json.loads(Path(path).read_bytes())


def clock(text):
    return datetime.strptime(text,"%Y-%m-%d %H:%M:%S UTC").replace(tzinfo=timezone.utc)


def parse(text):
    try:
        obj=json.loads(text)
    except ValueError:
        return {}
    return obj if type(obj)==dict else {}


def field(s,truth,tokens):
    strict=clean=None
    if type(s)==str:
        if len(s)==len(truth) and set(s)<=set(tokens):
            strict=s
        z="".join(c for c in s if not c.isspace() and c!="\u200b")
        if len(z)==len(truth):
            clean=z
    return dict(ok=strict is not None,hits=count(strict,truth),positions=count(clean,truth))


def count(a,b):
    if a is None or b is None:
        return 0
    return sum(x==y for x,y in zip(a,b,strict=True))


def reference(t,gen):
    tags=t["names"]
    bank=t["tables"]
    def value(p,s):
        return tags[gen.apply(p,bank,[tags.index(k) for k in s])]
    codes={gen.code(p,t["ops"]):p for p in gen.P}
    assert len(codes)==720
    pool=list(codes)
    work=0
    for d in t["demo"]:
        q,k=d.split("=")
        work+=len(pool)
        pool=[c for c in pool if value(codes[c],q)==k]
    assert work==t["steps"] and pool==[t["truth"]]
    output={c:"".join(value(p,q) for q in t["test"]) for c,p in codes.items()}
    assert output[t["truth"]]==t["key"]
    return output


def score(t,key,one,two):
    a,b=parse(one),parse(two)
    w=b.get("wire")
    y=key.get(w) if type(w)==str else None
    calls=[r.get("cells") if type(r.get("cells"))==int else None for r in (a,b)]
    outs=b.get("outputs")
    items=field(outs,t["key"],t["names"])
    return dict(warm=field(a.get("values"),t["warm_key"],t["names"]),
          check=field(b.get("single"),t["checks_key"],t["names"]),test=items,
          valid_program=y is not None,correct_program=w==t["truth"],
          program_hits=count(y,t["key"]),consistent=(count(y,outs) if items["ok"] else 0),
          calls=calls)


def aggregate(group):
    totals={field:{k:sum(r[field][k] for r in group) for k in ("ok","hits","positions")}
            for field in ("warm","check","test")}
    summaries={k:sum(r[k] for r in group) for k in
               ("valid_program","correct_program","program_hits","consistent")}
    return dict(**totals,**summaries,all_right=sum(r["test"]["hits"]==12 for r in group),
          errors_correct_program=sum(12-r["test"]["hits"] for r in group if r["correct_program"]),
          errors_other=sum(12-r["test"]["hits"] for r in group if not r["correct_program"]),
          reported=[r["calls"] for r in group])


def contrast(a,b,primary,mastery=True):
    steps=[r["test"]["hits"]-s["test"]["hits"] for r,s in zip(a,b,strict=True)]
    result=dict(differences=steps,mean=float(F(sum(steps),120)))
    if primary:
        values=[F(x,12) for x in steps]
        diff=[v-F(3,20) for v in values]
        above=two=0
        for signs in product((-1,1),repeat=10):
            above+=sum(x*v for x,v in zip(signs,diff))>=sum(diff)
            two+=abs(sum(x*v for x,v in zip(signs,values)))>=abs(sum(values))
        result.update(boundary_tail=above,zero_two_sided=two,total=1024,
                     passes=(mastery and sum(steps)>18 and above*40<=1024))
    return result


def analyze(parent):
    sys.path.insert(0,str(parent))
    import three
    raw=Path("problems.json").read_bytes()
    commitment=read(parent/"next.json")
    assert three.meta(raw)==commitment
    bundle=json.loads(raw)
    assert three.canonical(bundle)==raw
    s=read("sessions.json")
    assert len(s)==100 and len(bundle["tasks"])==10
    records={}
    periods=[[],[]]
    durations=[[],[]]
    groups={a:[] for a in three.ARMS}
    work=[]
    deviations=[]
    for block,t in enumerate(bundle["tasks"],1):
        assert set(t["arms"])==set(groups)
        truth=reference(t,three)
        work.append(t["steps"])
        first=[]
        second=[]
        for slot,arm in enumerate(t["arms"],1):
            name=f"D{block}s{slot}"
            prompts=t["prompts"]
            messages=[]
            for j,prompt in enumerate([prompts["first"],prompts["second"][arm]]):
                row=s[f"{name}_{j+1}"]
                assert prompt==row["prompt"]
                start,stop=clock(row["start"]),clock(row["observed"])
                assert start<=stop
                periods[j].append((start,stop))
                durations[j].append(int((stop-start).total_seconds()))
                (first if j==0 else second).append(stop if j==0 else start)
                messages.append(row["answer"])
            r=score(t,truth,*messages)
            if r["calls"][0]!=0 or r["calls"][1] not in ([0,1] if arm[0]=="K" else [0]):
                deviations.append(name)
            records[name]=dict(arm=arm,**r)
            groups[arm].append(r)
        assert max(first)<=min(second)
    stats={a:aggregate(g) for a,g in groups.items()}
    mastery=stats["T2"]["warm"]["hits"]>=114 and stats["T2"]["check"]["hits"]>=57
    findings={"T3-T0":contrast(groups["T3"],groups["T0"],True,mastery),
              "K0-T0":contrast(groups["K0"],groups["T0"],True),
              "K3-K0":contrast(groups["K3"],groups["K0"],False),
              "K3-T3":contrast(groups["K3"],groups["T3"],False)}
    return dict(first=min(a for a,b in periods[0]).isoformat(),
                last=max(b for a,b in periods[1]).isoformat(),
                seconds=[[min(d),max(d)] for d in durations],work=work,
                proxy=[sum(x) for x in zip(*commitment["lengths"])],deviations=deviations,
                mastery=mastery,groups=stats,contrasts=findings,
                interaction=findings["K3-K0"]["mean"]-findings["T3-T0"]["mean"],
                records=records)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("parent",nargs="?",default=Path("../two-call-field-test"),type=Path)
    print(json.dumps(analyze(p.parse_args().parent),indent=1))
