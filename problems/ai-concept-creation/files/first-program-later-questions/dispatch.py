"""Compare the delivered materials and host times to the protocol and draw.
The numerical feedback comparison reruns the actual scoring program for development only.
Review the collected source and the two measurement banks before execution."""
from datetime import datetime,timedelta,timezone
from pathlib import Path
import json,re,sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from assay import evaluate
from expansion import TAGS, PANELS, build, source

def js(p):return json.loads(Path(p).read_bytes())
def at(s):return datetime.strptime(s,"%Y-%m-%d %H:%M:%S UTC").replace(tzinfo=timezone.utc)

def feedback(x,t,s,lines):
    value=json.loads(next(l for l in lines if l.startswith('{"report":')))
    fresh=evaluate(x[:PANELS[s][1]],t,s,s)
    assert set(value["report"])==set(fresh["report"])
    maxgap=0.
    for k,v in fresh["report"].items():
        if k.endswith("_time"):continue
        if isinstance(v,float):
            error=abs(value["report"][k]-round(v,7))
            assert error<=1.01e-7
            maxgap=max(error,maxgap)
        else:assert v==value["report"][k]
    probes=[r for r in fresh["rows"] if "seen" in r]
    assert len(probes)==len(value["items"])==min(8,len(fresh["rows"]))
    for r,item in zip(probes,value["items"]):
        v=r["seen"]
        assert item["i"]==r["start"]
        assert set(item)==(set(v)-{"seconds","twin"})|{"i"}
        for k in set(v)-{"seconds","twin"}:
            if isinstance(v[k],float):
                assert abs(round(v[k],10)-item[k])<=1.01e-10
            else:assert item[k]==v[k]
    return dict(n=len(fresh["rows"]),pr=len(probes),maxgap=maxgap)

def run():
    m=js("materials.json")
    d=js("draw.json")
    when=datetime.fromisoformat(d["utc"])
    logs=js("exchanges.json")
    assert set(logs)==set(TAGS)==set(d["roles"])
    texts={"T":m["xfTeach"],"G":m["xfGeneric"]}
    assert sorted(d["roles"].values())==["G"]*3+["T"]*3
    x=build()
    for rank in (0,1):
        assert Path("known"+str(rank)+".py").read_text(encoding="utf8")==source(rank,x[:7200])
    out=dict(cards={k:len(v) for k,v in texts.items()},seconds={},late=[],feedback={})
    for t,replies in logs.items():
        assert [e["phase"] for e in replies]==list(range(1,5))
        assert at(replies[2]["stop"])<=when<at(replies[3]["start"])+timedelta(seconds=1)
        durations=[]
        tests=[]
        for s,e in enumerate(replies):
            msg=e["question"]
            assert e["setting"]=="high" and not e["error"]
            opened,received=map(at,(e["start"],e["stop"]))
            assert opened<=received
            due=re.findall(r"北京时间 ([0-9]{4}-[0-9]{2}-[0-9]{2} [0-9]{2}:[0-9]{2}:[0-9]{2})",msg)
            assert len(due)==1
            if received>at(due[0]+" UTC")-timedelta(hours=8):out["late"].append([t,s+1])
            durations.append(int((received-opened).total_seconds()))
            if not s:
                assert msg==m["xfText"].replace("__DUE__",due[0])
            else:
                exact=m["xfRole"+str(s+1)]
                if s==3:exact=exact.replace("__CARD__",texts[d["roles"][t]])
                assert exact in msg
                print(t,s,flush=True)
                tests.append(feedback(x,t,s,msg.splitlines()))
            if s<3:
                assert all(card not in msg for card in texts.values())
            else:assert sum(int(card in msg) for card in texts.values())==1
        out["seconds"][t]=durations
        out["feedback"][t]=tests
    for j in range(3):
        assert max(at(a[j]["stop"]) for a in logs.values())<=min(at(a[j+1]["start"]) for a in logs.values())
    print(out)
    Path("host-audit.json").write_text(json.dumps(out,allow_nan=False,indent=1)+"\n",encoding="ascii")

if __name__=="__main__":run()
