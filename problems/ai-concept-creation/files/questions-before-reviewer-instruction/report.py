"""Summarize delivered witness sets. No replacement or relabeling."""
from pathlib import Path
import json,itertools,hashlib,datetime as dt,sys,re
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from produce import save
PEOPLE=tuple("J"+str(i) for i in range(1,7))
def get(name):return json.loads(Path(name).read_bytes())
def timeline():
    d=get("draw.json")
    messages=get("host-J1-r3.json")
    material=get("materials.json")
    assert hashlib.sha256(Path("host-J1-r2.json").read_bytes()).hexdigest()==d["history"]
    assert len(material["juryT"])==len(material["juryG"])
    assert tuple(d["T"])==list(itertools.combinations(PEOPLE,3))[d["k"]]
    assert d["G"]==[t for t in PEOPLE if t not in d["T"]]
    before=get("host-J1-r2.json")
    def time(v):return dt.datetime.fromisoformat(v[:19]).replace(tzinfo=dt.timezone.utc)
    point=dt.datetime.fromisoformat(d["utc"])
    receipts={}
    for t in PEOPLE:
        data=messages[t]
        assert before[t]==data[:2] and len(data)==3
        receipts[t]=[]
        for i,r in enumerate(data,1):
            assert not r["error"] and r["phase"]==i
            q=r["question"]
            start,stop=time(r["start"]),time(r["stop"])
            due=time(re.findall(r"2026-12-30 [0-9]{2}:[0-9]{2}:[0-9]{2}",q)[-1])-dt.timedelta(hours=8)
            if i<=2:
                assert stop<=point
                assert dt.datetime.fromisoformat(d["receipt"][t][str(i)]["at"])<point
            else:
                assert start+dt.timedelta(seconds=1)>point
            for name in ("T","G"):
                assert (material["jury"+name] in q)==(i==3 and t in d[name])
            receipts[t].append(dict(seconds=int((stop-start).total_seconds()),budget=int((due-start).total_seconds()),late=int((stop-due).total_seconds())))
    return receipts
def contrast(values,assignment):
    return sum(v*(1 if t in assignment else -1) for t,v in values.items())
def statistic(values,T):
    # Values are exact covered counts, before division by 3 people and 5 directions.
    observed=contrast(values,T)
    scores=[contrast(values,choice) for choice in itertools.combinations(PEOPLE,3)]
    return dict(net=observed,scale=15,contrast=observed/15,tail=sum(s>=observed for s in scores),all=scores)
def cohort():
    raw={t:get(t+"-outcomes.json") for t in PEOPLE}
    d=get("draw.json")
    time=timeline()
    info={}
    for t,rows in raw.items():
        detail={}
        for s,r in rows.items():
            detail[s]=dict(status=r["status"],n=r["n"],valid_gain=len(r["gain"]["indices"]),
                        valid_loss=len(r["loss"]["indices"]),covered=r["gain"].get("covered"))
        info[t]=detail
    delta={t:v["Q"]["covered"]-v["2"]["covered"] for t,v in info.items()}
    test=statistic(delta,d["T"])
    complete=all(info[t][s]["status"] in ("ok","empty") for t in PEOPLE for s in ("2","Q"))
    test.update(complete=complete,passed=(test["net"]>=6 and test["tail"]==1) if complete else None)
    test["individual"]=[t for t in d["T"] if info[t]["2"]["covered"]==0 and info[t]["Q"]["covered"]>=4]
    test["individual_pass"]=len(test["individual"])>=2
    out=dict(T=d["T"],G=d["G"],times=time,details=info,primary=test,
          arm_totals={arm:{s:sum(info[t][s]["covered"] for t in d[arm]) for s in ("1","2","Q")} for arm in ("T","G")})
    save("judgment.json",out)
    print(out["primary"],out["arm_totals"])
    for t,v in info.items():
        print(t,[v[k]["covered"] for k in ("1","2","Q")],v["R"])
def control():
    T=PEOPLE[:3]
    a={p:2 if p in T else 0 for p in PEOPLE}
    assert statistic(a,T)["tail"]==1 and statistic(a,T)["net"]==6
    b={k:0 for k in PEOPLE}
    assert statistic(b,T)["tail"]==20 and statistic(b,T)["net"]==0
    assert statistic(a,PEOPLE[3:])["tail"]==20
    print("Contrast controls passed.")
if __name__=="__main__":
    control()
    if sys.argv[1:]==["report"]:cohort()
    else:assert sys.argv[1:]==["test"]
