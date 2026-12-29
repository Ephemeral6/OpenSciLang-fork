"""Score the precommitted two-call trial. Python 3.12. No external service."""
import argparse
import hashlib
from collections import Counter
from datetime import datetime,timezone
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
from statistics import mean
import sys


def load(path):
    return json.loads(Path(path).read_bytes())


def time(msg):
    return datetime.strptime(msg,"%Y-%m-%d %H:%M:%S UTC").replace(tzinfo=timezone.utc)


def fields(reply):
    try:
        data=json.loads(reply)
        return data if type(data)==dict else {}
    except ValueError:
        return {}


def string(obj,name,n,alphabet):
    x=obj.get(name)
    if type(x)==str and len(x)==n and set(x)<=set(alphabet):
        return x
    return None


def hits(proposal,truth):
    if proposal is None or truth is None:
        return 0
    return sum(a==b for a,b in zip(proposal,truth,strict=True))


def possible(t,gen):
    symbols=t["tokens"]
    def evaluate(p,q):
        idx=[symbols.index(x) for x in q]
        return symbols[gen.apply(t["tables"],p,idx)]
    demo=[s.split("=") for s in t["demo"]]
    out={}
    match={}
    for p in gen.PROGRAMS:
        wire=gen.code(p,t["operators"])
        out[wire]="".join(evaluate(p,x) for x in t["test"])
        match[wire]=sum(evaluate(p,q)==a for q,a in demo)
    assert len(out)==72 and len(set(t["test"]+[q for q,_ in demo]))==18
    assert [w for w,a in match.items() if a==6]==[t["truth"]]
    assert out[t["truth"]]==t["key"]
    assert match[t["flaw"]]==t["flaw_hits"]==max(v for w,v in match.items() if w!=t["truth"])
    alive=list(gen.PROGRAMS)
    steps=0
    for q,a in demo:
        steps+=len(alive)
        alive=[p for p in alive if evaluate(p,q)==a]
    assert len(alive)==1 and out[gen.code(alive[0],t["operators"])]==t["key"]
    return out,steps


def measure(t,table,answers):
    start,pre,post=map(fields,answers)
    warm=string(start,"values",12,t["tokens"])
    stages=[]
    for turn in (pre,post):
        wire=turn.get("wire")
        singles=string(turn,"single",6,t["tokens"])
        outputs=string(turn,"outputs",12,t["tokens"])
        program=table.get(wire) if type(wire)==str else None
        code=("truth" if wire==t["truth"] else "planted" if wire==t["flaw"]
              else "other" if program is not None else "invalid")
        stages.append(dict(single=hits(singles,t["checks_key"]),
                     outputs=hits(outputs,t["key"]),wire=code,
                     predicted_by_wire=hits(program,t["key"]),consistent=hits(program,outputs),
                     malformed=[k for k,v in (("single",singles),("outputs",outputs),("wire",program))
                                if v is None]))
    return dict(warm=hits(warm,t["warm_key"]),malformed_warm=warm is None,
                calls=[r.get("cells") if type(r.get("cells"))==int else None
                       for r in (start,pre,post)],pre=stages[0],post=stages[1])


def tail(d,d0):
    shifted=[v-d0 for v in d]
    total=sum(shifted)
    vals=[sum(a*v for a,v in zip(assign,shifted)) for assign in product((-1,1),repeat=len(d))]
    ge=sum(v>=total for v in vals)
    both=sum(abs(v)>=abs(total) for v in vals)
    return dict(bound=str(d0),one=ge,two=both,permutations=len(vals))


def grouped(records,arm):
    group=[v for v in records.values() if v["arm"]==arm]
    assert len(group)==10
    r=dict(warm=sum(v["warm"] for v in group),
           warm_errors=sum(v["malformed_warm"] for v in group),
           calls=[[v["calls"][i] for v in group] for i in range(3)])
    for k in ("pre","post"):
        rows=[v[k] for v in group]
        r[k]={name:sum(v[name] for v in rows)
              for name in ("single","outputs","predicted_by_wire","consistent")}
        r[k]["wire"]=dict(Counter(v["wire"] for v in rows))
        r[k]["malformed"]=dict(Counter(field for v in rows for field in v["malformed"]))
        r[k]["all_test_correct"]=sum(v["outputs"]==12 for v in rows)
        r[k]["errors_correct_wire"]=sum(12-v["outputs"] for v in rows if v["wire"]=="truth")
    return r


def analyze(catalog):
    sys.path.insert(0,str(catalog))
    import make_tasks as gen
    meta=load(catalog/"commitment.json")
    raw=Path("sealed.json").read_bytes()
    assert (hashlib.sha256(raw).hexdigest(),len(raw))==(meta["sha256"],meta["length"])
    bundle=json.loads(raw)
    assert raw==gen.pack(bundle)
    assert bundle["proxy"]==meta["tiktoken_version"]
    tasks=bundle["tasks"]
    assert len(tasks)==meta["task_count"]==10 and len(bundle["rejected"])==meta["rejected"]
    logs=load("sessions.json")
    assert len(logs)==150
    records={}
    skill={}
    costs=[]
    wrong=[]
    seconds=[[],[],[]]
    starts=[]
    stops=[]
    later={}
    for j,t in enumerate(tasks,1):
        assert sorted(t["arms"])==sorted(gen.META)
        pred,steps=possible(t,gen)
        costs.append(steps)
        wrong.append(hits(pred[t["flaw"]],t["key"]))
        text=t["prompts"]
        assert text["lengths"]==meta["turn_lengths"][j-1]
        for i,arm in enumerate(t["arms"],1):
            who=f"W{j}s{i}"
            answers=[]
            for h,prompt in enumerate([text["first"],text["second"][arm],text["last"]],1):
                r=logs[f"{who}_{h}"]
                assert r["prompt"]==prompt
                start,stop=map(time,(r["start"],r["observed"]))
                starts.append(start)
                stops.append(stop)
                assert start<=stop
                if h>1:
                    assert start>=max(later[j,h-1])
                later.setdefault((j,h),[]).append(stop)
                seconds[h-1].append(int((stop-start).total_seconds()))
                answers.append(r["answer"])
            info=measure(t,pred,answers)
            records[who]=dict(arm=arm,**info)
            for wave in ("pre","post"):
                skill[j,arm,wave]=F(info[wave]["outputs"],12)
    stats={a:grouped(records,a) for a in gen.META}
    check=stats["T2"]["warm"]>=114 and stats["T2"]["pre"]["single"]>=57
    gaps={w:[skill[j,"T3",w]-skill[j,"T0",w] for j in range(1,11)] for w in ("pre","post")}
    d=gaps["pre"]
    main=tail(d,F(3,20))
    zero=tail(d,F(0))
    verdict=(check and mean(d)>F(3,20) and 20*main["one"]<=main["permutations"])
    calls=[r["calls"] for r in records.values()]
    return dict(first_sent=min(starts).isoformat(),last_collected=max(stops).isoformat(),
        seconds=[[min(x),max(x)] for x in seconds],enumeration_work=costs,
        planted_matches=[t["flaw_hits"] for t in tasks],planted_test_correct=wrong,
        token_proxy_arm=[sum(x) for x in zip(*meta["turn_lengths"])],
        invalid_counts=sum(c[:2]!=[0,0] or c[2] not in (0,1) for c in calls),
        by_arm=stats,eligible=check,gaps={k:[str(x) for x in v] for k,v in gaps.items()},
        before=float(mean(d)),after=float(mean(gaps["post"])),boundary=main,zero=zero,
        flag=verdict,records=records)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("catalog",nargs="?",type=Path,default=Path("../two-call-calibration"))
    print(json.dumps(analyze(p.parse_args().catalog),ensure_ascii=True,indent=1))
