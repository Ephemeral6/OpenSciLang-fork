"""Replay all registered comparisons on the two public data sources.
Run from this folder after reviewing the programs and their digests.
"""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from audit import score,program,rows,windows,fixed,features,ordinary,avg,load

TAGS=["P1","P2","P3","P4","H1","H2","H3","H4"]
ROOT=Path("../../../qbo-disruptions/files")


def gain(x,y):
    return 1-x/y if y else None


def raw_mse(y,p):
    return float(np.mean((np.array(y)-p)**2))


def ordinary_challenge(train,holds,obs):
    # Same fixed bandwidth and one-row distance as P4's familiar estimator,
    # changing only the supervised target to the one P1 selected.
    ref=train["x"][:,-5:]
    scale=max(.30*float(ref.std()),1e-10)
    py=train["y"]
    out={}
    for key,d in holds.items():
        x=d["x"][:,-5:]
        dist=np.sum((x[:,None,:]-ref[None,:,:])**2,axis=2)
        weight=np.exp((dist.min(axis=1,keepdims=True)-dist)/(10*scale**2))
        yhat=weight@py/weight.sum(1)
        out[key]=dict(mse=raw_mse(d["y"],yhat),predictions=yhat.tolist())
    return out


def matched(traces):
    both=sorted(set(x["i"] for x in traces["A"]) & set(x["i"] for x in traces["B"]))
    data={}
    for arm in ("A","B"):
        x=[r for r in traces[arm] if r["i"] in both]
        data[arm]={k:avg([(v[k]-v["y"])**2 for v in x]) for k in "pab"}
    return dict(n=len(both),mse=data)


def explore(history,fn):
    p=np.array([fn(h) for h in history])
    shifted=[]
    for h in history:
        x=h.copy()
        x[-7:-1,3:]=x[-7:-1,3:][::-1]
        q=h.copy()
        q[-4,3:]=np.min(h[-7:,3:],axis=0)-5
        shifted.append((fn(x),fn(q)))
    return np.array(shifted)-p[:,None]


def probes(hist,models,sd):
    delta={k:explore(hist,v[2]) for k,v in models.items()}
    ref=delta["P1"][:,1]
    take=np.abs(ref)>=.1*sd
    result={}
    for tag,m in delta.items():
        result[tag]=dict(reversals=int((abs(m[:,0])>1.e-7).sum()),
             kicks=int((abs(m[:,1])>1.e-7).sum()),
             same_sign=int((np.sign(m[take,1])==np.sign(ref[take])).sum()),
             comparison_n=int(take.sum()),n=len(hist),mean_absolute=abs(m).mean(axis=0).tolist())
    assert result["P1"]["reversals"]==0
    return result


def compare(results,stage,site):
    r={name:results[name+"_"+stage]["summary"][site] for name in TAGS}
    free=(r["H2"]["mse"]["p"]+r["H4"]["mse"]["p"])/2
    taught=(r["H1"]["mse"]["p"]+r["H3"]["mse"]["p"])/2
    b=r["P1"]["mse"]["b"]
    return dict(free=free,taught=taught,ordinary=b,over_free=gain(taught,free),
        over_base=gain(taught,b),over_untaught_base=gain(free,b),
        pair_gains=[gain(r["H1"]["mse"]["p"],r["H2"]["mse"]["p"]),
                    gain(r["H3"]["mse"]["p"],r["H4"]["mse"]["p"])],
        clears_score=(gain(taught,free)>=.10 and gain(taught,b)>=.05))


def compare_questions(results,sd):
    out={}
    for k in ("A","B"):
        a=results["P1_final"]["trace"][k]
        b=results["P3_final"]["trace"][k]
        assert all(np.isclose(i["y"],j["y"]) for i,j in zip(a,b,strict=True))
        s=[(i["i"],i["y"],i["p"],j["p"]) for i,j in zip(a,b)
           if abs(i["p"]-j["p"])>=.50*sd]
        out[k]=dict(n=len(s),P1_closer=sum(abs(y-a)<abs(y-b) for i,y,a,b in s),
              P3_closer=sum(abs(y-b)<abs(y-a) for i,y,a,b in s),indices=[i for i,y,a,b in s])
    return out


def main(root,destination):
    kit=rows(root,0)
    training=kit[:240]
    assert hashlib.sha256(Path("audit.py").read_bytes()).hexdigest()==load("first_lock.json")["audit.py"]
    results={}
    models={}
    future=np.loadtxt("next_input.csv",delimiter=",")
    assert future.shape==(11,5)
    next_history=np.vstack([future,future[-1]])
    predictions={}
    for name in TAGS:
        for version in ("v1","final"):
            label=name+"_"+version
            f=label+".py"
            if name[0]=="P" and version=="v1":
                assert hashlib.sha256(Path(f).read_bytes()).hexdigest()==load("first_lock.json")[name+"-model.py"]
            result=score(f,root,"all")
            result["matched"]=matched(result["trace"])
            results[label]=result
            print(label,[(s,round(r["mse"]["p"],5),round(r["gain"]["b"],4),round(r["gain"]["a"],4),r["passed"])
                       for s,r in result["summary"].items() if s!="Dev"],flush=True)
            if version=="final":
                models[name]=program(f,training)
                predictions[name]=float(models[name][2](fixed(next_history)))
    for tag in ("H1","H2","H3","H4","P3"):
        for version in ("v1","final"):
            for key in ("Dev","A","B"):
                a=results[tag+"_"+version]["trace"][key]
                b=results["P1_v1"]["trace"][key]
                assert np.allclose([x["y"] for x in a],[x["y"] for x in b],rtol=0,atol=1.e-9)
    checks={site:windows(arr,288,432) for site,arr in (("A",kit),("B",rows(root,1)))}
    design=features(windows(kit,0,240),models["P1"])
    test={k:features(seq,models["P1"]) for k,seq in checks.items()}
    sd=design["y"].std()
    for n in ("P1","P2","P4"):
        tr=features(windows(kit,0,240),models[n])
        q={"x":next_history.reshape(1,-1),"last":np.array([models[n][0](next_history[-6:])])}
        by_name=results[n+"_final"]["summary"]["Dev"]["baseline"]
        predictions[n+"_fixed_baseline"]=float(ordinary(tr,q)[by_name][0])
    out=dict(trials=results,transfer={v:{s:compare(results,v,s) for s in ("A","B")}
                                      for v in ("v1","final")},
         alternative=ordinary_challenge(design,test,models["P1"][0]),
         differences=compare_questions(results,sd),
         probes={k:probes([row[1] for row in v],{n:model for n,model in models.items()
                        if n in ("P1","P3","H1","H2","H3","H4")},sd) for k,v in checks.items()},
         future=predictions)
    print(json.dumps({k:out[k] for k in ("transfer","future")},indent=1))
    with Path(destination).open("x",encoding="utf8") as f:
        json.dump(out,f,separators=(",",":"),allow_nan=False)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--root",type=Path,default=ROOT)
    parser.add_argument("--out",default="replay.json")
    args=parser.parse_args()
    main(args.root,args.out)
