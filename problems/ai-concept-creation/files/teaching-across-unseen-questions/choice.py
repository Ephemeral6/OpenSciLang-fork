"""Do additional trials beat reusing the last feedback to select an existing method?
Run after all programs have been reviewed and locked. Uses observed curves."""
import math,json,statistics as st,hashlib
from pathlib import Path
import numpy as np
import experiment as E

def gap(a,b):
    return float(np.max(abs(a-b)))

def mse(a,b):
    return st.fmean((float(v)-float(w))**2 for v,w in zip(a.ravel(),b.ravel(),strict=True))

def results(truth,pred,tasks):
    dif=pred-truth
    m=mse(truth,pred)
    shape=st.fmean(st.pvariance(map(float,row)) for row in dif)
    level=st.fmean(st.fmean(row)**2 for row in dif)
    assert abs(m-shape-level)<1.e-10
    return dict(mse=m,shape=shape,peer=st.fmean(mse(E.measure(t,truth),E.measure(t,pred))/s for t,s in tasks.items()))

def compare(data,m):
    scores={a:[st.fmean(r["loss"][s][a][m] for r in data.values()) for s in "AB"]
              for a in ("first","second","cut","choose","last")}
    def wins(u,v):
        return [t for t,r in data.items() if all(z[v][m]>0 and z[u][m]<z[v][m] and z[u][m]<=.9*z[v][m] for z in r["loss"].values())]
    return dict(scores=scores,revision=wins("last","choose"),selection=wins("choose","last"))

def run():
    assert E.read("choice-plan.json")["sha256"]==hashlib.sha256(Path("choice-plan.zh.md").read_bytes()).hexdigest()
    train49=E.training(2)
    train55=E.training(3)
    dev=E.panel("v2")
    groups=E.read("random.json")["groups"]
    assert len(groups)==24
    qscale={t:st.pvariance(map(float,E.measure(t,train49[:43,4:]))) for t in E.ORIGINS}
    assert min(qscale.values())>1.e-12
    z=E.read("outcomes.json")["data"]
    preds=E.read("forecasts.json")
    data={}
    for t,g in groups.items():
        u=E.predict(t,1,train49,dev[:,:4])[0]
        p,a=E.predict(t,2,train49,dev[:,:4])
        pm=mse(p,dev[:,4:])
        am=mse(a,dev[:,4:])
        fb=E.feedback(t,2)
        assert abs(pm-fb["predict"]["mse"])+abs(am-fb["ablate"]["mse"])<1.e-11
        selected="cut" if pm>am else "second"
        diffs={"v2":gap(u,a)}
        loss={}
        tasks={k:v for k,v in qscale.items() if k!=g["mentor"]}
        for s in "AB":
            panel=E.panel(s)
            x,y=panel[:,:4],panel[:,4:]
            first=E.predict(t,1,train55,x)[0]
            second,cut=E.predict(t,2,train55,x)
            last=E.predict(t,3,train55,x)[0]
            diffs[s]=gap(first,cut)
            check=np.array(preds[t+"_3_"+s+"_main"])
            assert gap(check,last)<1.e-10
            res={name:results(y,v,tasks) for name,v in (("first",first),("second",second),("cut",cut),("last",last))}
            for m in ("mse","shape","peer"):
                assert abs(z["3"][s][t]["shape_mse" if m=="shape" else m]-res["last"][m])<1.e-9
            res["choose"]=res[selected]
            loss[s]=res
        data[t]=dict(arm=g["arm"],main=pm,cut=am,pick=selected,first_cut=diffs,same=max(diffs.values())<=1.e-8,loss=loss)
    subsets=dict(all=data,cut={k:v for k,v in data.items() if v["pick"]=="cut"},
                 second={k:v for k,v in data.items() if v["pick"]=="second"},
                 last_wave={k:v for k,v in data.items() if k.startswith("L4")})
    subsets.update({a:{k:v for k,v in data.items() if v["arm"]==a} for a in "FGT"})
    out={"records":data,"comparison":{}}
    for group,section in subsets.items():
        if not section:continue
        r={m:compare(section,m) for m in ("mse","shape","peer")}
        r.update(n=len(section),same=sum(v["same"] for v in section.values()),picked=sum(v["pick"]=="cut" for v in section.values()))
        out["comparison"][group]=r
    f=Path("choice.json")
    b=(json.dumps(out,indent=1,allow_nan=False)+"\n").encode("ascii")
    if not f.exists():
        with f.open("xb") as stream:stream.write(b)
    assert f.read_bytes()==b
    print(out["comparison"]["all"])
if __name__=="__main__":run()
