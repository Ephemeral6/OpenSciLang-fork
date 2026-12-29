"""Re-score the frozen numerical, question and teaching conditions.
Run after reviewing the codes and unpacking them. See guide.md.
"""
from pathlib import Path
from itertools import combinations
import argparse
import numpy as np
import json
import trial as T

GROUPS=("numbers","question","card")
ORDER=[("question","numbers"),("card","question"),("card","numbers")]
ORIGINAL="3fa56539572992abcac70634fe8bddd73e8cc785ed1d82b1fa836afc27a73dc1"


def controls(x,y):
    # Ordinary reference fixed by the previous study. Penalty ten was
    # selected there for this target. Do not re-select on held-out data.
    tr=np.stack([h.ravel() for _,h,_ in T.windows(x,0,240)])
    z=(tr-tr.mean(0))/tr.std(0)
    coef=np.linalg.solve(z.T@z+10*np.eye(z.shape[1]),z.T@(y-y.mean()))
    def ridge(h):
        return float(y.mean()+((h.ravel()-tr.mean(0))/tr.std(0))@coef)
    def row(h):
        return T.row_kernel(x,y,h)
    return ridge,row


def common_data(root,source):
    a=T.data(root,0)
    b=T.data(root,1)
    future=np.loadtxt(source/"next_input.csv",delimiter=",")
    assert future.shape==(11,5)
    c=np.concatenate([a,future])
    portions={"Dev":(a,240,288),"A":(a,288,432),"B":(b,288,432),"C":(c,432,443)}
    train=a[:240]
    labels=T.supplied(train)
    prior=source/"results.json"
    assert T.sha(prior.read_bytes())==ORIGINAL
    old=T.load(prior)
    ridge,row=controls(train,labels)
    reference={}
    for k,(x,i,j) in portions.items():
        tr=[dict(i=t,y=T.target(f),ridge=ridge(h),row=row(h)) for t,h,f in T.windows(x,i,j)]
        if k in ("A","B"):
            ref=old["trials"]["P1_final"]["trace"][k]
            assert [q["i"] for q in tr]==[q["i"] for q in ref]
            assert np.allclose([q["ridge"] for q in tr],[q["b"] for q in ref],atol=1e-8,rtol=0)
            assert np.allclose([q["row"] for q in tr],old["alternative"][k]["predictions"],atol=1e-8,rtol=0)
        assert len(tr)==dict(A=139,B=80,C=6,Dev=43)[k]
        reference[k]=dict(trace=tr,ridge=T.loss(tr,"ridge"),row=T.loss(tr,"row"))
    return portions,train,labels,reference


def extra_info(z,y):
    # residual standard deviation from regressing the auxiliary measurement on y
    s=z.std()
    if s==0:return 0.,0.
    a=z-z.mean()
    v=y-y.mean()
    e=a-v*((a@v)/(v@v))
    return float(s),float(e.std()/s)


def side_score(rows,sd,ratio):
    plus=[v["z"] for v in rows if v["g"]==1]
    minus=[v["z"] for v in rows if v["g"]==-1]
    a=sum(plus)/len(plus) if plus else None
    b=sum(minus)/len(minus) if minus else None
    gap=(a-b)/sd if sd and plus and minus else None
    if not sd or ratio<=1.e-6:status="degenerate"
    elif min(len(plus),len(minus))<5:status="unresolved"
    elif gap>=.5:status="passes"
    else:status="fails"
    return dict(plus=len(plus),minus=len(minus),positive_mean=a,negative_mean=b,
          gap_sd=gap,status=status)


def assess(filename,portions,train,labels):
    functions=T.program(filename,train,labels)
    measure,predict,ablate,extra,group=functions
    train_windows=list(T.windows(train,0,len(train)))
    z=np.array([T.scalar(extra,f) for _,_,f in train_windows])
    y=np.array([T.target(f) for _,_,f in train_windows])
    sd,ratio=extra_info(z,y)
    measured=np.array([T.scalar(measure,f) for _,_,f in train_windows])
    result=dict(extra_sd=sd,nonlinear_fraction=ratio,
       training_max_abs=float(abs(measured-labels).max()),sites={})
    for k,(x,start,end) in portions.items():
        log=T.predict(x,start,end,functions,True)
        errors=np.array([v["err"] for v in log])
        out=dict(n=len(log),mse=T.loss(log),ablation=T.loss(log,"a"),
            measurement_max=errors.max(axis=0).tolist(),
            correct=(errors<=1.e-7).sum(axis=0).tolist(),
            auxiliary=side_score(log,sd,ratio),trace=log)
        result["sites"][k]=out
    result["match"]=bool(all(max(result["sites"][k]["measurement_max"])<=1.e-7 for k in ("A","B")))
    return result


def split(arms):
    return {a:[k for k in T.TAGS if arms[k]==a] for a in GROUPS}


def estimate(allruns,reference,arms,site,version,choose=None):
    agents=split(arms)
    ref=reference[site]["trace"]
    take=[i for i,v in enumerate(ref) if choose is None or choose(v["i"])]
    times=[ref[i]["i"] for i in take]
    def mse(seq,key):
        assert len(seq)==len(ref)
        return sum((seq[i][key]-seq[i]["y"])**2 for i in take)/len(take)
    r={k:mse(ref,k) for k in ("ridge","row")}
    best=min(r.values())
    e={}
    for k in T.TAGS:
        one=allruns[k+"_"+version]["sites"][site]["trace"]
        assert all(x["i"]==y["i"] and abs(x["y"]-y["y"])<=1e-12 for x,y in zip(one,ref,strict=True))
        e[k]=mse(one,"p")
    values={k:sum(e[j] for j in ids)/len(ids) for k,ids in agents.items()}
    comparisons={}
    for first,second in ORDER:
        name=first+"_vs_"+second
        pairs=[1-e[u]/e[v] for u,v in zip(agents[first],agents[second],strict=True)]
        gain=1-values[first]/values[second]
        vb=1-values[first]/best
        comparisons[name]=dict(relative=gain,over_best=vb,paired=pairs,
             clears=bool(gain>=.10 and vb>=.05 and min(pairs)>0))
    return dict(n=len(times),ordinary=r,participant=e,groups=values,contrasts=comparisons)


def study(root,source):
    portions,train,labels,reference=common_data(root,source)
    config=T.load("allocation.json")
    arms=config["arms"]
    chosen=split(arms)
    assert all(len(g)==2 and int(g[0][1])<=3<int(g[1][1]) for g in chosen.values())
    runs={}
    for match in T.TAGS:
        for stage in ("first","final"):
            key=match+"_"+stage
            runs[key]=assess(key+".py",portions,train,labels)
            print(key, [round(v["mse"],4) for v in runs[key]["sites"].values()],runs[key]["match"],flush=True)
        for site in portions:
            early=runs[match+"_first"]["sites"][site]["trace"]
            late=runs[match+"_final"]["sites"][site]["trace"]
            for f in ("z","g"):
                assert np.allclose([v[f] for v in early],[v[f] for v in late],rtol=0,atol=1.e-9)
    main={}
    stress={}
    for stage in ("first","final"):
        main[stage]={}
        stress[stage]={}
        shared={v["i"] for v in reference["B"]["trace"]}
        for site in portions:
            def take(f=None):
                return estimate(runs,reference,arms,site,stage,f)
            main[stage][site]=take()
            if site in ("A","B"):
                stress[stage][site]=dict(matched=take(lambda t:t in shared),
                    phases=[take(lambda t:t%6==k) for k in range(6)],
                    excluded=[take(lambda t:t+5<j or t-12>=j+12) for j in range(288,421)])
    flags={v:{k:all(main[v][s]["contrasts"][k]["clears"] for s in ("A","B"))
          for k in main[v]["A"]["contrasts"]} for v in main}
    return dict(arms=arms,trials=runs,reference=reference,comparisons=main,passed=flags,sensitivity=stress)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,default=T.ROOT)
    p.add_argument("--source",type=Path,default=T.SOURCE)
    p.add_argument("--out",type=Path,default=Path("replay.json"))
    cfg=p.parse_args()
    obj=study(cfg.root,cfg.source)
    print(obj["passed"])
    with cfg.out.open("x",encoding="utf8") as f:
        json.dump(obj,f,allow_nan=False,separators=(",",":"))
