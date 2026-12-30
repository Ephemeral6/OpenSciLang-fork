"""Primary outcome of the six submitted classifiers, no tuning on test data."""
from pathlib import Path
import sys,itertools,datetime as dt
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from trials import MONTHS,TRIALS,load,write,digest,compact
def clocks():
    def stamp(v):
        return dt.datetime.strptime(v,"%Y-%m-%d %H:%M:%S UTC").replace(tzinfo=dt.timezone.utc)
    def due(v):
        # Last Beijing deadline in the supplied message.
        return dt.datetime.strptime(v.split("本轮截止北京时间 ")[-1].split("第一轮截止北京时间 ")[-1][:19],
             "%Y-%m-%d %H:%M:%S").replace(tzinfo=dt.timezone(dt.timedelta(hours=8)))
    out={}
    diary=load("exchanges.json")
    d=load("draw.json")
    before=load("before-teaching.json")
    for file,value in d["before"].items():assert digest(Path(file).read_bytes())==value
    for file,value in before.items():
        assert load("reviewed.json")[file]==value
    point=dt.datetime.fromisoformat(d["utc"])
    for k in TRIALS:
        out[k]=[]
        assert diary[k][:2]==load("host-Y1-r2.json")[k]
        assert len(diary[k])==3
        for s,e in enumerate(diary[k],1):
            assert s==e["phase"] and not e["error"]
            start,stop,limit=stamp(e["start"]),stamp(e["stop"]),due(e["question"])
            assert stop>=start and (stop<=point if s<3 else start+dt.timedelta(seconds=1)>point)
            out[k].append(dict(budget=int((limit-start).total_seconds()),
              elapsed=int((stop-start).total_seconds()),after=int((stop-limit).total_seconds())))
        materials=load("arrow-inputs.json")
        for name in ("T","G"):
            note=materials["arrow"+name]
            assert all(note not in e["question"] for e in diary[k][:2])
            assert (note in diary[k][-1]["question"])==(k in d[name])
    return out
def accuracy(entry):
    r=compact(entry["order"])
    assert r=={k:entry[k] for k in r}
    return r["accuracy"]
def array(data,name):
    v=np.array([[[accuracy(data[k][str(s)][ym][task][name]) for ym in MONTHS] for s in (1,2,3)] for k in data for task in ("R","F")])
    return v.reshape(len(data),2,3,4)
def describe(v,t):
    a=v[t].mean(axis=0)
    b=v[~t].mean(axis=0)
    return dict(T=a.tolist(),G=b.tolist(),diff=(a-b).tolist(),overall=float((a-b).mean()))
def infer(m,t):
    # arrays ordered [participant, historical month].
    observed=describe(m,t)
    scores=[]
    for sel in itertools.combinations(range(len(t)),3):
        u=np.isin(np.arange(len(t)),sel)
        scores.append(describe(m,u)["overall"])
    assert len(scores)==20
    obs=observed["overall"]
    observed.update(null=scores,tail=int(sum(x>=obs-1e-12 for x in scores)),positive=sum(x>0 for x in observed["diff"]))
    return observed
def comparison(v,t):
    out={}
    for j,task in enumerate(("R","F")):
        u=v[:,j]
        out[task]=dict(first=describe(u[:,0],t),second=describe(u[:,1],t),last=describe(u[:,2],t),
                       change=infer(u[:,2]-u[:,1],t),previous=infer(u[:,1]-u[:,0],t))
    return out
def decide(result,enough):
    f=result["F"]["change"];r=result["R"]["change"]
    rules=dict(coverage=bool(enough),delta=f["overall"]>=.05,periods=f["positive"]>=3,tails=f["tail"]<=1,raw=r["overall"]>=-.02)
    return dict(gates=rules,pass_all=all(rules.values()))
def test():
    t=np.arange(6)<3
    v=np.zeros((6,2,3,4))
    v[t,:,2,:]=.125
    yes=comparison(v,t)
    assert decide(yes,True)["pass_all"] and not decide(yes,False)["pass_all"]
    assert yes["F"]["change"]["tail"]==1
    v[t,0,2,:]=-.025
    assert not decide(comparison(v,t),True)["pass_all"]
    v[:]=0.
    u=comparison(v,t)
    assert u["F"]["change"]["tail"]==20 and not decide(u,True)["pass_all"]
    v[t,:,2,:2]=.25
    assert not decide(comparison(v,t),True)["pass_all"]
    print("Synthetic allocation, raw-loss, coverage, tie and period cases passed.")
def main():
    test()
    time=clocks()
    control=load("controls.json")
    ok=all(control["controls"]["groups"][y]["usable"] for y in MONTHS)
    d=load("draw.json")
    assert set(TRIALS)==set(d["T"]+d["G"]) and len(d["T"])==len(d["G"])==3
    assert list(itertools.combinations(TRIALS,3))[d["k"]]==tuple(d["T"])
    t=np.array([k in d["T"] for k in TRIALS])
    data={k:load("results-"+k+".json") for k in TRIALS}
    out=dict(time=time,T=d["T"],G=d["G"],months=MONTHS)
    for val in data.values():
        for s in val.values():
            for ym,q in s.items():
                for task in q.values():
                    for rec in task.values():assert rec["n"]==control["controls"]["groups"][ym]["n"]
    for key in ("main","other"):
        v=array(data,key)
        u=comparison(v,t)
        scores=v.mean(axis=3)
        out[key]=dict(summary=u,average=dict(zip(TRIALS,scores.tolist(),strict=True)))
        if key=="main":
            out["primary"]=decide(u,ok)
            out["eligible_numeric"]=[k for k,a in zip(TRIALS,scores,strict=True) if k in d["T"] and a[1,1]<=.55 and a[1,2]>=.65]
    out["baselines"]={k:array(dict(one=control["scores"]),k)[0].mean(axis=2).tolist() for k in ("old","phase","end")}
    write("comparison.json",out)
    print("Assignment",out["T"],out["G"])
    print(out["primary"],out["eligible_numeric"])
    for key in ("R","F"):print(key,out["main"]["summary"][key]["change"])
if __name__=="__main__":
    if sys.argv[1:]==["test"]:test()
    elif sys.argv[1:]==["report"]:main()
    else:raise ValueError("test or report")
